#include "process_main/SourceExtractor.hpp"
#include "process_main/POFKStamps.hpp"
#include "process_main/POFKCalibration.hpp"
#include <unistd.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include "process_main/F77NoiseSelection.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/OutputFile.hpp"
#include "process_main/MPIFailure.hpp"
#include "general/OutputLayout.hpp"
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "pathconfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Universalblock.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/Astrometry.hpp"
#include "process_main/ExternalCatalogReader.hpp"
#include "process_main/ImageProcessing.hpp"
#include "process_main/NoiseCovariance.hpp"
#include "process_main/NoisePlaneFit.hpp"
#include "general/NumericalRecipes.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <fstream>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <utility>
#include <system_error>

namespace {
constexpr char stage3SourceColumns[] =
    "ig xp yp sigma peak imax jmax half_light_flux half_light_area flag";
}

namespace SourceExtractor {

    // ==========================================
    // Function: Check external catalog path availability
    // Method: Use non-throwing filesystem existence check before opening optional catalog tiles.
    // ==========================================
    namespace {
        bool catalogFileExists(const std::string& path) {
            std::error_code ec;
            return std::filesystem::exists(path, ec) && !ec;
        }

        // ==========================================
        // Function: Compute a robust sample median for noise-candidate quality control
        // Method: Partition a private value copy around its midpoint and average the two central
        //         order statistics for even-sized samples.
        // ==========================================
        double sampleMedian(std::vector<double> values) {
            const std::size_t count = values.size();
            const std::size_t midpoint = count / 2U;
            std::nth_element(values.begin(), values.begin() + midpoint, values.end());
            const double upper = values[midpoint];
            if (count % 2U != 0U) {
                return upper;
            }
            const double lower = *std::max_element(values.begin(), values.begin() + midpoint);
            return 0.5 * (lower + upper);
        }

        // ==========================================
        // Function: Subtract the Stage-1 background model from one science chip
        // Method: Rebuild the independent normalized coordinate frame used by each Stage-1
        //         amplifier fit, prepare axis powers once for that region, and
        //         evaluate the caller-supplied coefficient block once per pixel.
        // ==========================================
        void subtractBackground(int nx, int ny, std::vector<float>& array,
                                const std::vector<double>& bg_coeffs, int ccd_split,
                                int nbg, int ncx) {
            if (nx <= 0 || ny <= 0 || (ccd_split != 1 && ccd_split != 2)
                || nbg <= 0 || ncx <= 0
                || array.size() < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)
                || bg_coeffs.size() < static_cast<std::size_t>(ccd_split)
                                      * static_cast<std::size_t>(nbg)) {
                MPIFailure::abortWorld(
                    "subtract Stage-1 background", "invalid chip geometry or coefficient contract");
            }

            const int nxc = nx / 2;
            for (int amp = 0; amp < ccd_split; ++amp) {
                const int x_start = ccd_split == 2 && amp == 1 ? nxc : 0;
                const int x_end = ccd_split == 2 && amp == 0 ? nxc : nx;
                if (x_end <= x_start) {
                    MPIFailure::abortWorld(
                        "subtract Stage-1 background", "invalid amplifier geometry");
                }

                const double x_mid = 0.5 * (
                    static_cast<double>(x_start + 1) + static_cast<double>(x_end));
                const double y_mid = 0.5 * (
                    static_cast<double>(1) + static_cast<double>(ny));
                const double x_half_inv = 2.0 / static_cast<double>(
                    std::max(x_end - x_start - 1, 1));
                const double y_half_inv = 2.0 / static_cast<double>(
                    std::max(ny - 1, 1));
                const std::size_t coefficient_start = static_cast<std::size_t>(amp)
                                                     * static_cast<std::size_t>(nbg);
                const std::vector<double> amplifier_coeffs(
                    bg_coeffs.begin() + static_cast<std::ptrdiff_t>(coefficient_start),
                    bg_coeffs.begin() + static_cast<std::ptrdiff_t>(coefficient_start
                                                                     + static_cast<std::size_t>(nbg)));

                std::vector<double> x_coordinates(x_end - x_start);
                std::vector<double> y_coordinates(ny);
                for (int x = x_start; x < x_end; ++x)
                    x_coordinates[x - x_start] = (static_cast<double>(x + 1) - x_mid) * x_half_inv;
                for (int y = 0; y < ny; ++y)
                    y_coordinates[y] = (static_cast<double>(y + 1) - y_mid) * y_half_inv;
                const UniversalUtils::PolynomialGridBasis basis(
                    x_coordinates, y_coordinates, nbg, ncx);
                for (int y = 0; y < ny; ++y) {
                    for (int x = x_start; x < x_end; ++x) {
                        const double background = basis.evaluate(x - x_start, y, amplifier_coeffs);
                        if (!std::isfinite(background)) {
                            MPIFailure::abortWorld(
                                "subtract Stage-1 background", "nonfinite background model");
                        }
                        const std::size_t index = static_cast<std::size_t>(y)
                                                * static_cast<std::size_t>(nx)
                                                + static_cast<std::size_t>(x);
                        array[index] -= static_cast<float>(background);
                    }
                }
            }
        }

    }

    // ==========================================
    // Function: Extract sources and photometry products for one exposure
    // Method: Process each chip and propagate I/O failures to all MPI ranks.
    // ==========================================
    void procSource(int iexpo) {
        if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
            std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
            return;
        }
        std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
        std::vector<std::string> image_files;
        std::string dir_output;
        UniversalUtils::getImageList(expo_file_path, image_files, dir_output);
        
        for (const std::string& image_file : image_files) {
            try {
                chipProcessSource(image_file, dir_output);
            } catch (const std::exception& error) {
                MPIFailure::abortWorld("Stage 3 source extraction", image_file + ": " + error.what());
            }
        }
    }

    // ==========================================
    // Function: Process one chip for source and star catalog generation
    // Method: Apply the shared norm gate before any chip input, then derive persistent
    //         identity from the canonical filename before the configured catalog branch.
    // ==========================================
    void chipProcessSource(const std::string& imageFile, const std::string& dirOutput) {
        const RuntimeConfig& runtime_config = RuntimeConfigStore::get();
        const LensingRuntimeConfig& lensing = runtime_config.lensing;
        const Universalblock::NormStatus normStatus =
            Universalblock::checkNorm(imageFile, dirOutput);
        if (normStatus == Universalblock::NormStatus::Invalid) {
            POFKStamps::writeChip(dirOutput, UniversalUtils::getPrefix(imageFile),
                                  imageFile, 0, 0, {}, {}, true);
            return;
        }
        if (normStatus != Universalblock::NormStatus::Valid) {
            MPIFailure::abortWorld(
                "check Stage 1 norm before source extraction",
                Universalblock::normErrorDetail(
                    normStatus, imageFile, dirOutput));
        }

        int proc_error = 0;
        int nstar = 0;
        int ngal = 0;

        int nx = 0, ny = 0;
        std::vector<float> array;

        if (!FitsIO::readImage(imageFile, nx, ny, array)) {
            MPIFailure::abortWorld("read source-extraction image", imageFile);
        }

        std::string raw_prefix = UniversalUtils::getPrefix(imageFile);
        std::string PREFIX = raw_prefix;
        std::string filename = Universalblock::normFilename(imageFile, dirOutput);

        std::vector<float> normap;
        std::vector<double> bg_coeffs;
        std::vector<double> sig_coeffs;
        int norm_nx = 0, norm_ny = 0;
        if (!FitsIO::readNormHDU(filename, norm_nx, norm_ny, normap,
                                  bg_coeffs, sig_coeffs, lensing.ccd_split,
                                  LensingConfig::nct)) {
            MPIFailure::abortWorld(
                "read normalized map for source extraction", filename);
        }
        const size_t expected_size = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        const size_t expected_sig_count = static_cast<size_t>(lensing.ccd_split) * 3U;
        if (nx <= lensing.ccd_split
            || norm_nx != nx || norm_ny != ny || normap.size() != expected_size
            || sig_coeffs.size() != expected_sig_count) {
            MPIFailure::abortWorld("validate normalized map contract", filename);
        }

        std::vector<float> flat;
        if (lensing.include_flat == 1) {
            const int cid = UniversalUtils::getChipId(imageFile);
            std::ostringstream oss;
            oss << std::setw(2) << std::setfill('0') << cid;
            const std::string flat_file = lensing.flat_path + "/flat_"
                                        + oss.str() + "_weight.fits";
            int fnx = 0;
            int fny = 0;
            if (!FitsIO::readImage(flat_file, fnx, fny, flat)) {
                MPIFailure::abortWorld("read source-extraction flat", flat_file);
            }
            if (fnx != nx || fny != ny) {
                MPIFailure::abortWorld(
                    "validate source-extraction flat dimensions", flat_file);
            }
        }

        std::vector<int> weight(nx * ny, 1);
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                int idx = y * nx + x;
                if (normap[idx] < -900.0f) {
                    weight[idx] = 0;
                }
                if (lensing.include_flat == 1) {
                    if (flat[idx] < 0.5f) {
                        weight[idx] = 0;
                    } else {
                        array[idx] *= flat[idx];
                    }
                }
            }
        }

        const std::vector<float> photometry_pixels = array;
        if (LensingConfig::include_BGsub == 1) {
            subtractBackground(nx, ny, array, bg_coeffs, lensing.ccd_split,
                               LensingConfig::nct, LensingConfig::ncx);
        }

        int nxc = nx / 2;
        double sigabc[2][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        constexpr int nsig = 3;
        for (int amp = 0; amp < lensing.ccd_split; ++amp) {
            for (int coefficient = 0; coefficient < nsig; ++coefficient) {
                sigabc[amp][coefficient] = sig_coeffs[
                    static_cast<size_t>(amp) * static_cast<size_t>(nsig)
                    + static_cast<size_t>(coefficient)];
            }
        }
        std::vector<float> sigmap(nx * ny, 0.0f);
        if (lensing.ccd_split == 2) {
            for (int x = 0; x < nxc; ++x) {
                int ii = x + nxc;
                for (int y = 0; y < ny; ++y) {
                    double val1 = sigabc[0][0] + sigabc[0][1] * (x + 1) + sigabc[0][2] * (y + 1);
                    sigmap[y * nx + x] = std::sqrt(0.5 * val1);

                    double val2 = sigabc[1][0] + sigabc[1][1] * (ii + 1) + sigabc[1][2] * (y + 1);
                    sigmap[y * nx + ii] = std::sqrt(0.5 * val2);
                }
            }
        } else {
            for (int x = 0; x < nx; ++x) {
                for (int y = 0; y < ny; ++y) {
                    double val = sigabc[0][0] + sigabc[0][1] * (x + 1) + sigabc[0][2] * (y + 1);
                    sigmap[y * nx + x] = std::sqrt(0.5 * val);
                }
            }
        }

        getExpoCatalog(dirOutput, PREFIX, nx, ny, sigmap, weight, normap, proc_error);

        if (lensing.ext_cat == 0) {
            genSourceCatalog(
                dirOutput, PREFIX, nx, ny, array, weight, sigmap, ngal, proc_error);
            if (lensing.ext_psf == 0) {
                genStarCandidate(dirOutput, PREFIX, nstar, proc_error);
            }
        } else {
            const std::string PREFIX_head = UniversalUtils::getPrefixExpo(imageFile);
            filename = dirOutput + "/astrometry/Head/" + PREFIX_head + ".head";
            
            double cRPIX[2] = {0.0, 0.0};
            double cD[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
            double cRVAL[2] = {0.0, 0.0};
            double PU[2][LensingConfig::npd] = {0};

            const int ccdnum = UniversalUtils::getChipId(imageFile);
            Astrometry::readAstrometryPara(
                filename, ccdnum, cRPIX, cD, cRVAL, PU, LensingConfig::npd, proc_error);

            std::string catfile = runtime_config.extcat.output_directory;
            std::vector<std::string> sortfile(27);
            int sortnum = 0;

            if (proc_error == 0) {
                generateGalCatFileName(cRVAL, catfile, sortfile, sortnum);
            }

            if (lensing.deblending == 1) {
                deBlending(sortfile, sortnum, nx, ny, weight, cRPIX, cD, cRVAL, PU, proc_error);
            }

            genSourceExtCatalog(dirOutput, sortfile, sortnum, PREFIX, nx, ny, array, weight, sigmap, cRPIX, cD, cRVAL, PU, ngal, proc_error);

            if (lensing.ext_psf == 0) {
                genStarCandidateDirect(
                    dirOutput, PREFIX, nx, ny, array, weight, sigmap,
                    nstar, proc_error);
            }
        }

        if (proc_error != 0) {
            std::cout << "Error / proc_source " << imageFile << " " << proc_error << " " << nstar << " " << ngal << std::endl;
        }
        POFKStamps::writeChip(dirOutput, PREFIX, imageFile, nx, ny, photometry_pixels, weight);
    }

    // ==========================================
    // Function: Deblend external-catalog sources by redshift consistency
    // Method: Read only configured RA, Dec, and ZP fields, mirror F77 missing-file behavior,
    //         and reject malformed or out-of-range photometric-redshift rows.
    // ==========================================
    void deBlending(const std::vector<std::string>& sortFile, int sortNum, int nx, int ny, std::vector<int>& weight,
                    const double cRPIX[2], const double cD[2][2], const double cRVAL[2],
                    const double PU[2][LensingConfig::npd], int& procError) {
        if (procError == 1) return;

        double ra_c = 0.0;
        double dec_bound[2] = {0.0, 0.0};
        double dra = 0.0;
        double astrometry_shift_ratio = 0.2;

        Astrometry::getRaDecRangeFine(nx, ny, ra_c, dec_bound, dra, cRPIX, cD, cRVAL, PU, LensingConfig::npd, astrometry_shift_ratio);

        for (int n = 0; n < sortNum; ++n) {
            if (!catalogFileExists(sortFile[n])) {
                continue;
            }

            std::ifstream fin(sortFile[n]);
            if (!fin.is_open()) {
                continue;
            }

            std::string header;
            std::getline(fin, header); // skip header line

            std::string line;
            while (std::getline(fin, line)) {
                if (line.empty()) continue;

                ExternalCatalogReader::Record record;
                if (!ExternalCatalogReader::parseRecord(line, record)) {
                    continue;
                }

                double ra = record.ra;
                double dec = record.dec;
                const double zp = record.zp;
                if (zp < 0.0 || zp > 5.0) continue;

                double z = zp;
                if (std::abs(Astrometry::diffra(ra, ra_c)) > dra * 0.5) continue;
                if (dec < dec_bound[0] || dec > dec_bound[1]) continue;

                double xx = 0.0, yy = 0.0;
                Astrometry::coordinateTransferPU(ra, dec, xx, yy, -1, cRPIX, cD, cRVAL, PU, LensingConfig::npd);

                int ix = static_cast<int>(xx + 0.5);
                int iy = static_cast<int>(yy + 0.5);

                int ix_0 = ix - 1;
                int iy_0 = iy - 1;

                if (ix_0 < 0 || ix_0 >= nx || iy_0 < 0 || iy_0 >= ny) continue;

                int idx = iy_0 * nx + ix_0;
                int val = weight[idx];

                if (val < 2) {
                    continue;
                } else if (val > 2) {
                    double z1 = 0.001 * (val - 10.0);
                    if (std::abs(z - z1) > LensingConfig::dz_thresh) {
                        int old_w = val;
                        int new_w = 0;
                        fillPatch(nx, ny, weight, ix_0, iy_0, old_w, new_w);
                    }
                } else {
                    int old_w = 2;
                    int new_w = static_cast<int>(z * 1000.0 + 10.0);
                    fillPatch(nx, ny, weight, ix_0, iy_0, old_w, new_w);
                }
            }
            fin.close();
        }

        for (int i = 0; i < nx * ny; ++i) {
            if (weight[i] > 2) {
                weight[i] = 2;
            }
        }
    }

    void fillPatch(int nx, int ny, std::vector<int>& map, int ix, int iy, int old_v, int new_v) {
        if (old_v == new_v) return;

        std::vector<std::pair<int, int>> q;
        q.push_back({ix, iy});
        map[iy * nx + ix] = new_v;

        size_t head = 0;
        while (head < q.size()) {
            auto [cx, cy] = q[head++];
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dx = -1; dx <= 1; ++dx) {
                    if (dx == 0 && dy == 0) continue;
                    int nx_x = cx + dx;
                    int ny_y = cy + dy;
                    if (nx_x >= 0 && nx_x < nx && ny_y >= 0 && ny_y < ny) {
                        int idx = ny_y * nx + nx_x;
                        if (map[idx] == old_v) {
                            map[idx] = new_v;
                            q.push_back({nx_x, ny_y});
                        }
                    }
                }
            }
        }
    }

    // ==========================================
    // Function: Build exposure source catalog
    // Method: Match F77 get_expo_catalog scan and neighbor traversal order.
    // ==========================================
    void getExpoCatalog(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& sigmap,
                        std::vector<int>& weight, const std::vector<float>& normap, int& ierror) {
        if (ierror == 1) return;

        std::vector<int> mark(nx * ny, 0);
        for (int x = 0; x < nx; ++x) {
            for (int y = 0; y < ny; ++y) {
                int idx = y * nx + x;
                if (!normap.empty() && normap[idx] >= LensingConfig::source_thresh && weight[idx] >= 1) {
                    mark[idx] = 1;
                } else {
                    mark[idx] = 0;
                }
            }
        }

        std::string catname = OutputLayout::chipPath(
            dirOutput, "stamps/cat_Orig", prefix, ".cat");
        MainIO::OutputFile fout(catname);

        fout << " xp yp total_area half_light_area sig sig_normed_total_flux sig_normed_half_light_flux sig_normed_peak rmax\n";

        for (int x = 0; x < nx; ++x) {
            for (int y = 0; y < ny; ++y) {
                int start_idx = y * nx + x;
                if (mark[start_idx] == 1) {
                    std::vector<std::pair<int, int>> buffer;
                    buffer.push_back({x, y});
                    mark[start_idx] = -1;
                    
                    bool toobig = false;
                    size_t head = 0;
                    
                    while (head < buffer.size() && !toobig) {
                        auto [cx, cy] = buffer[head++];
                        for (int dx = -1; dx <= 1 && !toobig; ++dx) {
                            for (int dy = -1; dy <= 1 && !toobig; ++dy) {
                                if (dx == 0 && dy == 0) continue;
                                int nx_x = cx + dx;
                                int ny_y = cy + dy;
                                if (nx_x >= 0 && nx_x < nx && ny_y >= 0 && ny_y < ny) {
                                    int n_idx = ny_y * nx + nx_x;
                                    if (mark[n_idx] == 1) {
                                        buffer.push_back({nx_x, ny_y});
                                        mark[n_idx] = -1;
                                        if (buffer.size() == static_cast<size_t>(LensingConfig::area_max)) {
                                            toobig = true;
                                        }
                                    } else if (mark[n_idx] > 1) {
                                        toobig = true;
                                    }
                                }
                            }
                        }
                    }
                    
                    int nb = static_cast<int>(buffer.size());
                    if (toobig) {
                        for (const auto& p : buffer) {
                            int idx = p.second * nx + p.first;
                            mark[idx] = LensingConfig::area_max;
                            weight[idx] = 2;
                        }
                    } else {
                        if (nb >= LensingConfig::area_thresh) {
                            double xc = 0.0;
                            double yc = 0.0;
                            double total_flux = 0.0;
                            double sig = 0.0;
                            double peak = -100000.0;
                            double xp = 0.0;
                            double yp = 0.0;
                            
                            for (const auto& p : buffer) {
                                int idx = p.second * nx + p.first;
                                mark[idx] = nb;
                                weight[idx] = 2;
                                
                                double ix_1 = p.first + 1;
                                double iy_1 = p.second + 1;
                                xc += ix_1 * normap[idx];
                                yc += iy_1 * normap[idx];
                                total_flux += normap[idx];
                                sig += sigmap[idx];
                                
                                if (normap[idx] > peak) {
                                    peak = normap[idx];
                                    xp = ix_1;
                                    yp = iy_1;
                                }
                            }
                            
                            xc /= total_flux;
                            yc /= total_flux;
                            int total_area = nb;
                            sig /= total_area;
                            
                            double thresh = peak * 0.5;
                            double rmax = 0.0;
                            int half_light_area = 0;
                            double half_light_flux = 0.0;
                            
                            for (const auto& p : buffer) {
                                int idx = p.second * nx + p.first;
                                double ix_1 = p.first + 1;
                                double iy_1 = p.second + 1;
                                double r2 = (ix_1 - xc) * (ix_1 - xc) + (iy_1 - yc) * (iy_1 - yc);
                                rmax = std::max(rmax, r2);
                                
                                if (normap[idx] >= thresh) {
                                    half_light_area++;
                                    half_light_flux += normap[idx];
                                }
                            }
                            
                            rmax = std::sqrt(rmax);
                            if (peak >= LensingConfig::core_thresh) {
                                fout << std::fixed << std::setprecision(10)
                                     << xp << " " << yp << " " << total_area << " " << half_light_area << " "
                                     << sig << " " << total_flux << " " << half_light_flux << " " << peak << " " << rmax << "\n";
                            }
                        } else {
                            for (const auto& p : buffer) {
                                int idx = p.second * nx + p.first;
                                mark[idx] = nb;
                            }
                        }
                    }
                }
            }
        }
        fout.close();
    }

    // ==========================================
    // Function: Publish detected source stamps and chip source metadata
    // Method: Consume the temporary detection catalog, use the Stage-1 local-sigma map for noise
    //         candidates, and route all text/FITS products through checked main-process writers.
    // ==========================================
    void genSourceCatalog(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                          std::vector<int>& weight, const std::vector<float>& sigmap,
                          int& ngal, int& procError) {
        ngal = 0;

        std::vector<float> source_collect;
        std::vector<float> noise_collect;
        std::vector<std::vector<float>> source_para;
        source_para.reserve(LensingConfig::ngal_max);

        if (procError != 1) {
            std::string catname = OutputLayout::chipPath(
                dirOutput, "stamps/cat_Orig", prefix, ".cat");
            std::ifstream fin(catname);
            if (!fin.is_open()) {
                MPIFailure::abortWorld("read source catalog", catname);
            }

            std::string header;
            std::getline(fin, header); // skip header line

            double xp, yp, sig, total_flux, half_light_flux, peak, rf;
            int total_area, half_light_area;

            int ig = 0;
            while (fin >> xp >> yp >> total_area >> half_light_area >> sig >> total_flux >> half_light_flux >> peak >> rf) {
                ig++;
                int flag = 0;
                std::vector<float> source(LensingConfig::nsns, 0.0f);
                std::vector<float> noise(LensingConfig::nsns, 0.0f);
                int imax = 0, jmax = 0;
                extractSourceAndNoise(
                    flag, source, noise, nx, ny, array, weight, sigmap, xp, yp, sig,
                    imax, jmax, peak, half_light_flux, half_light_area);
                if (flag < 0) continue;

                source_collect.insert(source_collect.end(), source.begin(), source.end());
                noise_collect.insert(noise_collect.end(), noise.begin(), noise.end());

                std::vector<float> row(LensingConfig::src_npara, 0.0f);
                row[0] = ig;
                row[1] = xp;
                row[2] = yp;
                row[3] = sig;
                row[4] = peak;
                row[5] = imax;
                row[6] = jmax;
                row[7] = half_light_flux;
                row[8] = half_light_area;
                row[9] = flag;
                source_para.push_back(row);
                ngal = static_cast<int>(source_para.size());
            }
            fin.close();
        }

        if (ngal > 0) {
            std::string filename_src = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Src", prefix, "_source.fits");
            FitsIO::writeStampCube(filename_src, LensingConfig::ns,
                                   LensingConfig::ns, ngal, source_collect);

            std::string filename_noise = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Noise", prefix, "_noise.fits");
            FitsIO::writeStampCube(filename_noise, LensingConfig::ns,
                                   LensingConfig::ns, ngal, noise_collect);
        }

        std::string filename_info = OutputLayout::chipPath(
            dirOutput, "stamps/dat_SrcInfo", prefix, "_source_info.dat");
        MainIO::OutputFile fout(filename_info);
        fout << stage3SourceColumns << '\n';
        for (int i = 0; i < ngal; ++i) {
            for (int j = 0; j < LensingConfig::iflag + 1; ++j) {
                fout << source_para[i][j] << (j == LensingConfig::iflag ? "" : " ");
            }
            fout << "\n";
        }
        fout.close();
    }

    // ==========================================
    // Function: Extract source stamps from external catalog positions
    // Method: Read configured RA, Dec, and ZP fields while skipping missing tiles and malformed
    //         rows, then always publish the captured external header with any accepted rows.
    // ==========================================
    void genSourceExtCatalog(const std::string& dirOutput, const std::vector<std::string>& sortFile, int sortNum, const std::string& prefix,
                             int nx, int ny, const std::vector<float>& array, std::vector<int>& weight,
                             const std::vector<float>& sigmap, const double cRPIX[2], const double cD[2][2],
                             const double cRVAL[2], const double PU[2][LensingConfig::npd], int& ngal, int& procError) {
        ngal = 0;

        double ra_c = 0.0;
        double dec_bound[2] = {0.0, 0.0};
        double dra = 0.0;
        double astrometry_shift_ratio = 0.2;

        std::vector<float> source_collect;
        std::vector<float> noise_collect;
        std::vector<std::vector<float>> source_para;
        source_para.reserve(LensingConfig::ngal_max);
        std::vector<std::string> accepted_orig_lines;
        accepted_orig_lines.reserve(LensingConfig::ngal_max);
        std::string orig_header = "";

        int ig = 0;
        bool header_captured = false;

        if (procError != 1) {
            Astrometry::getRaDecRangeFine(nx, ny, ra_c, dec_bound, dra, cRPIX, cD, cRVAL, PU, LensingConfig::npd, astrometry_shift_ratio);
        }

        for (int n = 0; procError != 1 && n < sortNum; ++n) {
            if (!catalogFileExists(sortFile[n])) {
                continue;
            }

            std::ifstream fin(sortFile[n]);
            if (!fin.is_open()) continue;

            std::string line;
            if (std::getline(fin, line)) {
                if (!header_captured) {
                    orig_header = line;
                    header_captured = true;
                }
            }

            while (std::getline(fin, line)) {
                if (line.empty()) continue;
                ExternalCatalogReader::Record record;
                if (!ExternalCatalogReader::parseRecord(line, record)) {
                    continue;
                }

                double ra = record.ra;
                double dec = record.dec;

                ig++;

                if (std::abs(Astrometry::diffra(ra, ra_c)) > dra * 0.5) continue;
                if (dec < dec_bound[0] || dec > dec_bound[1]) continue;

                double xx = 0.0, yy = 0.0;
                Astrometry::coordinateTransferPU(ra, dec, xx, yy, -1, cRPIX, cD, cRVAL, PU, LensingConfig::npd);

                double xp = xx;
                double yp = yy;

                if (xp - LensingConfig::nl_2 < LensingConfig::chip_margin || xp + LensingConfig::nl_2 > nx - LensingConfig::chip_margin ||
                    yp - LensingConfig::nl_2 < LensingConfig::chip_margin || yp + LensingConfig::nl_2 > ny - LensingConfig::chip_margin) {
                    continue;
                }

                int xp_idx = static_cast<int>(xp + 0.5) - 1;
                int yp_idx = static_cast<int>(yp + 0.5) - 1;
                if (xp_idx < 0 || xp_idx >= nx || yp_idx < 0 || yp_idx >= ny) continue;

                double sig = sigmap[yp_idx * nx + xp_idx];

                int flag = 0;
                std::vector<float> source(LensingConfig::nsns, 0.0f);
                std::vector<float> noise(LensingConfig::nsns, 0.0f);
                int imax = 0, jmax = 0;

                double peak = 0.0, half_light_flux = 0.0;
                int half_light_area = 0;
                extractSourceAndNoise(
                    flag, source, noise, nx, ny, array, weight, sigmap, xp, yp, sig,
                    imax, jmax, peak, half_light_flux, half_light_area);
                if (flag < 0) continue;

                source_collect.insert(source_collect.end(), source.begin(), source.end());
                noise_collect.insert(noise_collect.end(), noise.begin(), noise.end());

                std::vector<float> row(LensingConfig::src_npara, 0.0f);
                row[0] = ig;
                row[1] = xp;
                row[2] = yp;
                row[3] = sig;
                row[4] = peak;
                row[5] = imax;
                row[6] = jmax;
                row[7] = half_light_flux;
                row[8] = half_light_area;
                row[9] = flag;
                source_para.push_back(row);
                accepted_orig_lines.push_back(line);
                ngal = static_cast<int>(source_para.size());
            }
            fin.close();
        }

        if (ngal > 0) {
            std::string filename_src = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Src", prefix, "_source.fits");
            FitsIO::writeStampCube(filename_src, LensingConfig::ns,
                                   LensingConfig::ns, ngal, source_collect);

            std::string filename_noise = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Noise", prefix, "_noise.fits");
            FitsIO::writeStampCube(filename_noise, LensingConfig::ns,
                                   LensingConfig::ns, ngal, noise_collect);
        }

        std::string filename_info = OutputLayout::chipPath(
            dirOutput, "stamps/dat_SrcInfo", prefix, "_source_info.dat");
        MainIO::OutputFile fout(filename_info);
        fout << stage3SourceColumns << '\n';
        for (int i = 0; i < ngal; ++i) {
            for (int j = 0; j < LensingConfig::iflag + 1; ++j) {
                fout << source_para[i][j] << (j == LensingConfig::iflag ? "" : " ");
            }
            fout << "\n";
        }
        fout.close();

        std::string filename_orig = OutputLayout::chipPath(
            dirOutput, "stamps/cat_Orig", prefix, "_orig.cat");
        if (!header_captured) {
            const std::string header_source =
                sortNum > 0 ? sortFile.front() : prefix;
            MPIFailure::abortWorld(
                "read external catalog header", header_source);
        }
        MainIO::OutputFile fout_orig(filename_orig);
        fout_orig << orig_header << "\n";
        for (const auto& line : accepted_orig_lines) {
            fout_orig << line << "\n";
        }
        fout_orig.close();
    }

    // ==========================================
    // Function: Extract the deterministic historical F77 blank-noise stamp
    // Method: Select argmin(max(image)) on the 5x5 outer ring, flatten only
    //         that candidate once, and decorate it with the source sigma.
    // ==========================================
    void findNoiseF77(
        int& flag, std::vector<float>& stamps, int nx, int ny,
        const std::vector<float>& array, const std::vector<int>& weight,
        double xp, double yp, double sourceSig, int& imax, int& jmax) {
        flag = 0;
        (void)imax;
        (void)jmax;
        if (!std::isfinite(sourceSig) || sourceSig <= 0.0) {
            flag = -1;
            return;
        }

        const Internal::F77NoiseCandidate selected =
            Internal::selectF77NoiseCandidate(
                nx, ny, array, weight, xp, yp,
                LensingConfig::nl, LensingConfig::nl_2,
                LensingConfig::chip_edge_margin);
        if (!selected.found) {
            flag = -1;
            return;
        }

        std::vector<float> expanded(
            static_cast<std::size_t>(LensingConfig::nl) * LensingConfig::nl,
            0.0f);
        std::vector<int> expanded_weight(
            static_cast<std::size_t>(LensingConfig::nl) * LensingConfig::nl,
            0);
        for (int y = 0; y < LensingConfig::nl; ++y) {
            for (int x = 0; x < LensingConfig::nl; ++x) {
                const std::size_t source_index =
                    static_cast<std::size_t>(selected.y0 + y) * nx
                    + selected.x0 + x;
                const std::size_t destination_index =
                    static_cast<std::size_t>(y) * LensingConfig::nl + x;
                expanded[destination_index] = array[source_index];
                expanded_weight[destination_index] = weight[source_index];
            }
        }

        ImageProcessing::flattenStamp2D(
            LensingConfig::ns, LensingConfig::nl,
            expanded, expanded_weight, flag);
        if (flag < 0) return;

        ImageProcessing::markNoise(
            LensingConfig::nl, expanded, expanded_weight, sourceSig,
            LensingConfig::source_thresh, LensingConfig::core_thresh);
        const int offset = LensingConfig::nl_2 - LensingConfig::ns_2;
        stamps.assign(static_cast<std::size_t>(LensingConfig::nsns), 0.0f);
        std::vector<int> stamp_weight(
            static_cast<std::size_t>(LensingConfig::nsns), 0);
        for (int y = 0; y < LensingConfig::ns; ++y) {
            for (int x = 0; x < LensingConfig::ns; ++x) {
                const int output_index = y * LensingConfig::ns + x;
                const int input_index = (y + offset) * LensingConfig::nl
                                      + x + offset;
                stamps[output_index] = expanded[input_index];
                stamp_weight[output_index] = expanded_weight[input_index];
            }
        }
        ImageProcessing::decorateStamp(
            LensingConfig::ns, sourceSig, stamp_weight, stamps);
    }

    // ==========================================
    // Function: Select an unbiased local-noise stamp for a detected source
    // Method: Apply fixed geometry, runtime amplifier, mask, local-sigma, MAD, and positive-tail
    //         gates; shuffle candidates with the existing rank-local ran1 stream and accept the
    //         first candidate that passes complete post-flatten quality control.
    // ==========================================
    void findNoise(int& flag, std::vector<float>& stamps, int nx, int ny, const std::vector<float>& array,
                   const std::vector<int>& weight, const std::vector<float>& sigmap,
                   double xp, double yp, double sourceSig, int& imax, int& jmax) {
        flag = 0;
        // The legacy interface carries these outputs, but checkSource owns their final values.
        (void)imax;
        (void)jmax;

        const std::size_t expectedSize = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
        if (nx <= 0 || ny <= 0 || sigmap.size() != expectedSize
            || !std::isfinite(sourceSig) || sourceSig <= 0.0) {
            flag = -1;
            return;
        }

        struct NoiseCandidate {
            int x0 = 0;
            int y0 = 0;
            double sigma = 0.0;
        };

        const int cx_0 = static_cast<int>(xp + 0.5) - 1;
        const int cy_0 = static_cast<int>(yp + 0.5) - 1;
        const int x1_0 = cx_0 - LensingConfig::nl_2 - 1;
        const int y1_0 = cy_0 - LensingConfig::nl_2 - 1;
        const int nxc = nx / 2;
        const int ccdSplit = RuntimeConfigStore::get().lensing.ccd_split;
        const int sourceAmp = (cx_0 < nxc) ? 0 : 1;
        const int offset_xy = LensingConfig::nl_2 - LensingConfig::ns_2;

        std::vector<NoiseCandidate> candidates;
        candidates.reserve(16U);

        constexpr int nsteph = 5;
        for (int i = 0; i < nsteph; ++i) {
            for (int j = 0; j < nsteph; ++j) {
                if (i != 0 && i != nsteph - 1 && j != 0 && j != nsteph - 1) {
                    continue;
                }

                const int ix1_0 = x1_0 + LensingConfig::nl * (i - 2);
                const int iy1_0 = y1_0 + LensingConfig::nl * (j - 2);
                const int ix2_0 = ix1_0 + LensingConfig::nl - 1;
                const int iy2_0 = iy1_0 + LensingConfig::nl - 1;

                if (ix1_0 < LensingConfig::chip_edge_margin - 1
                    || ix2_0 > nx - 1 - LensingConfig::chip_edge_margin
                    || iy1_0 < LensingConfig::chip_edge_margin - 1
                    || iy2_0 > ny - 1 - LensingConfig::chip_edge_margin) {
                    continue;
                }

                if (ccdSplit == 2) {
                    int candidateAmp = -1;
                    if (ix1_0 >= 0 && ix2_0 < nxc) {
                        candidateAmp = 0;
                    } else if (ix1_0 >= nxc && ix2_0 < nx) {
                        candidateAmp = 1;
                    }
                    if (candidateAmp < 0 || candidateAmp != sourceAmp) {
                        continue;
                    }
                }

                int nbad = 0;
                for (int y = iy1_0; y <= iy2_0; ++y) {
                    for (int x = ix1_0; x <= ix2_0; ++x) {
                        if (weight[static_cast<std::size_t>(y) * nx + x] == 0) {
                            ++nbad;
                        }
                    }
                }
                if (nbad > LensingConfig::nl) {
                    continue;
                }

                int nsourceCentral = 0;
                for (int y = 0; y < LensingConfig::ns; ++y) {
                    for (int x = 0; x < LensingConfig::ns; ++x) {
                        const int sourceX = ix1_0 + offset_xy + x;
                        const int sourceY = iy1_0 + offset_xy + y;
                        if (weight[static_cast<std::size_t>(sourceY) * nx + sourceX] > 1) {
                            ++nsourceCentral;
                        }
                    }
                }
                if (nsourceCentral > 0) {
                    continue;
                }

                const int candidateCx = (ix1_0 + ix2_0) / 2;
                const int candidateCy = (iy1_0 + iy2_0) / 2;
                const double noiseSig = sigmap[
                    static_cast<std::size_t>(candidateCy) * nx + candidateCx];
                if (!std::isfinite(noiseSig) || noiseSig <= 0.0) {
                    continue;
                }

                const double sigmaRatio = noiseSig / sourceSig;
                if (sigmaRatio <= LensingConfig::noise_sigma_ratio_min
                    || sigmaRatio >= LensingConfig::noise_sigma_ratio_max) {
                    continue;
                }

                candidates.push_back({ix1_0, iy1_0, noiseSig});
            }
        }

        if (candidates.empty()) {
            flag = -1;
            return;
        }

        for (int i = static_cast<int>(candidates.size()) - 1; i > 0; --i) {
            const double u = NumericalRecipes::ran1();
            const int j = static_cast<int>(u * static_cast<double>(i + 1));
            std::swap(candidates[static_cast<std::size_t>(i)],
                      candidates[static_cast<std::size_t>(j)]);
        }

        for (const NoiseCandidate& candidate : candidates) {
            std::vector<float> stampl(LensingConfig::nl * LensingConfig::nl, 0.0f);
            std::vector<int> weightl(LensingConfig::nl * LensingConfig::nl, 0);

            for (int y = 0; y < LensingConfig::nl; ++y) {
                for (int x = 0; x < LensingConfig::nl; ++x) {
                    const std::size_t sourceIndex =
                        static_cast<std::size_t>(candidate.y0 + y) * nx + candidate.x0 + x;
                    const int destinationIndex = y * LensingConfig::nl + x;
                    stampl[destinationIndex] = array[sourceIndex];
                    weightl[destinationIndex] = weight[sourceIndex];
                }
            }

            int candidateFlag = 0;
            ImageProcessing::flattenStamp2D(
                LensingConfig::ns, LensingConfig::nl, stampl, weightl, candidateFlag);
            if (candidateFlag < 0) {
                continue;
            }

            std::vector<double> validPixels;
            validPixels.reserve(static_cast<std::size_t>(LensingConfig::nsns));
            for (int y = 0; y < LensingConfig::ns; ++y) {
                for (int x = 0; x < LensingConfig::ns; ++x) {
                    const int index = (y + offset_xy) * LensingConfig::nl + x + offset_xy;
                    if (weightl[index] == 1) {
                        validPixels.push_back(stampl[index]);
                    }
                }
            }
            if (validPixels.empty()) {
                continue;
            }

            const double median = sampleMedian(validPixels);
            std::vector<double> deviations;
            deviations.reserve(validPixels.size());
            for (const double pixel : validPixels) {
                deviations.push_back(std::abs(pixel - median));
            }
            const double sigmaMad = 1.4826 * sampleMedian(std::move(deviations));
            if (!std::isfinite(sigmaMad) || sigmaMad <= 0.0) {
                continue;
            }

            const double madRatio = sigmaMad / candidate.sigma;
            if (madRatio <= LensingConfig::noise_mad_ratio_min
                || madRatio >= LensingConfig::noise_mad_ratio_max) {
                continue;
            }

            int positiveTailCount = 0;
            const double positiveTailThreshold = LensingConfig::noise_tail_sigma * sigmaMad;
            for (const double pixel : validPixels) {
                if (pixel - median > positiveTailThreshold) {
                    ++positiveTailCount;
                }
            }
            const double tailFraction = static_cast<double>(positiveTailCount)
                                      / static_cast<double>(validPixels.size());
            if (tailFraction >= LensingConfig::noise_max_tail_fraction) {
                continue;
            }

            ImageProcessing::markNoise(
                LensingConfig::nl, stampl, weightl, candidate.sigma,
                LensingConfig::source_thresh, LensingConfig::core_thresh);

            int maskedCentral = 0;
            for (int y = 0; y < LensingConfig::ns; ++y) {
                for (int x = 0; x < LensingConfig::ns; ++x) {
                    const int index = (y + offset_xy) * LensingConfig::nl + x + offset_xy;
                    if (weightl[index] == 0) {
                        ++maskedCentral;
                    }
                }
            }
            const double maskFraction = static_cast<double>(maskedCentral)
                                      / static_cast<double>(LensingConfig::nsns);
            if (maskFraction > LensingConfig::noise_max_mask_fraction) {
                continue;
            }

            std::vector<int> weights(LensingConfig::nsns, 0);
            for (int y = 0; y < LensingConfig::ns; ++y) {
                for (int x = 0; x < LensingConfig::ns; ++x) {
                    const int outputIndex = y * LensingConfig::ns + x;
                    const int inputIndex = (y + offset_xy) * LensingConfig::nl + x + offset_xy;
                    stamps[outputIndex] = stampl[inputIndex];
                    weights[outputIndex] = weightl[inputIndex];
                }
            }

            ImageProcessing::decorateStamp(
                LensingConfig::ns, candidate.sigma, weights, stamps);
            return;
        }

        flag = -1;
    }

    // ==========================================
    // Function: Extract and validate a source stamp
    // Method: Mirror F77 check_source defect counting and stamp decoration.
    // ==========================================
    void checkSource(int& flag, std::vector<float>& stamps, int nx, int ny, const std::vector<float>& array,
                     const std::vector<int>& weight, double xp, double yp, double sig, int& imax, int& jmax,
                     double& peak, double& half_light_flux, int& half_light_area) {
        flag = 0;

        int cx_0 = static_cast<int>(xp + 0.5) - 1;
        int cy_0 = static_cast<int>(yp + 0.5) - 1;

        if (cx_0 - LensingConfig::nl_2 < LensingConfig::chip_edge_margin - 1 ||
            cx_0 + LensingConfig::nl_2 > nx - LensingConfig::chip_edge_margin - 1 ||
            cy_0 - LensingConfig::nl_2 < LensingConfig::chip_edge_margin - 1 ||
            cy_0 + LensingConfig::nl_2 > ny - LensingConfig::chip_edge_margin - 1) {
            flag = -1;
            return;
        }

        int x1_0 = cx_0 - LensingConfig::nl_2;
        int y1_0 = cy_0 - LensingConfig::nl_2;

        std::vector<float> stampl(LensingConfig::nl * LensingConfig::nl, 0.0f);
        std::vector<int> weightl(LensingConfig::nl * LensingConfig::nl, 0);

        for (int v = 0; v < LensingConfig::nl; ++v) {
            for (int u = 0; u < LensingConfig::nl; ++u) {
                int idx_src = (y1_0 + v) * nx + (x1_0 + u);
                int idx_dest = v * LensingConfig::nl + u;
                stampl[idx_dest] = array[idx_src];
                weightl[idx_dest] = weight[idx_src];
            }
        }

        ImageProcessing::flattenStamp2D(LensingConfig::ns, LensingConfig::nl, stampl, weightl, flag);
        if (flag < 0) return;

        int boundx[2] = {0, 0};
        int boundy[2] = {0, 0};
        double total_flux = 0.0;
        int total_area = 0;
        double radius = 0.0;
        int xcenter = 0;
        int ycenter = 0;

        ImageProcessing::markSource(LensingConfig::nl, stampl, weightl, sig, LensingConfig::source_thresh, LensingConfig::core_thresh,
                                    boundx, boundy, total_flux, total_area, peak, half_light_flux, half_light_area, flag,
                                    radius, xcenter, ycenter);

        if (flag < 0) return;

        if (peak > LensingConfig::saturation_thresh / sig) {
            flag = -1;
            return;
        }

        double temp = LensingConfig::ns_2 - LensingConfig::flag_thresh;
        if (radius >= temp) {
            flag = -1;
            return;
        }

        int x1_cut_0 = xcenter - LensingConfig::ns_2;
        int y1_cut_0 = ycenter - LensingConfig::ns_2;

        if (x1_cut_0 < 0 || x1_cut_0 + LensingConfig::ns > LensingConfig::nl ||
            y1_cut_0 < 0 || y1_cut_0 + LensingConfig::ns > LensingConfig::nl) {
            flag = -1;
            return;
        }

        std::vector<int> weights(LensingConfig::ns * LensingConfig::ns, 0);

        for (int y_idx = 0; y_idx < LensingConfig::ns; ++y_idx) {
            for (int x_idx = 0; x_idx < LensingConfig::ns; ++x_idx) {
                int idx_dest = y_idx * LensingConfig::ns + x_idx;
                int idx_src = (y1_cut_0 + y_idx) * LensingConfig::nl + (x1_cut_0 + x_idx);
                stamps[idx_dest] = stampl[idx_src];
                weights[idx_dest] = weightl[idx_src];
            }
        }

        imax = 0;
        for (int x_idx = 0; x_idx < LensingConfig::ns; ++x_idx) {
            int u = 0;
            for (int y_idx = 0; y_idx < LensingConfig::ns; ++y_idx) {
                int idx_dest = y_idx * LensingConfig::ns + x_idx;
                if (weights[idx_dest] == 0) {
                    u++;
                }
            }
            if (u > imax) {
                imax = u;
            }
        }

        jmax = 0;
        for (int y_idx = 0; y_idx < LensingConfig::ns; ++y_idx) {
            int u = 0;
            for (int x_idx = 0; x_idx < LensingConfig::ns; ++x_idx) {
                int idx_dest = y_idx * LensingConfig::ns + x_idx;
                if (weights[idx_dest] == 0) {
                    u++;
                }
            }
            if (u > jmax) {
                jmax = u;
            }
        }

        ImageProcessing::decorateStamp(LensingConfig::ns, sig, weights, stamps);
    }

    // ==========================================
    // Function: Produce the current QC/random blank-noise and source-stamp pair
    // Method: Preserve the modern branch's rejection and RNG order by finding
    //         noise before checking the source.
    // ==========================================
    void BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const std::vector<float>& sigmap,
        double xp, double yp, double sig, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area) {
        flag = 0;
        findNoise(flag, noiseStamp, nx, ny, array, weight, sigmap,
                  xp, yp, sig, imax, jmax);
        if (flag < 0) {
            return;
        }

        checkSource(flag, sourceStamp, nx, ny, array, weight,
                    xp, yp, sig, imax, jmax,
                    peak, half_light_flux, half_light_area);
    }

    // ==========================================
    // Function: Produce the F77 blank-noise and source-stamp pair
    // Method: Preserve the historical noise-before-source order without using
    //         the modern candidate shuffle or blank-stamp quality gates.
    // ==========================================
    void F77BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, double xp, double yp, double sig,
        int& imax, int& jmax, double& peak, double& half_light_flux,
        int& half_light_area) {
        flag = 0;
        findNoiseF77(
            flag, noiseStamp, nx, ny, array, weight,
            xp, yp, sig, imax, jmax);
        if (flag < 0) return;
        checkSource(
            flag, sourceStamp, nx, ny, array, weight,
            xp, yp, sig, imax, jmax,
            peak, half_light_flux, half_light_area);
    }

    // ==========================================
    // Function: Dispatch Stage-3 source and noise-product construction
    // Method: Select F77 blank, QC/random blank, or covariance-power production.
    // ==========================================
    void extractSourceAndNoise(
        int& flag, std::vector<float>& sourceProduct, std::vector<float>& noiseProduct,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const std::vector<float>& sigmap,
        double xp, double yp, double sig, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area) {
        if constexpr (LensingConfig::NstampType == 1) {
            F77BlankSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight,
                xp, yp, sig, imax, jmax, peak, half_light_flux,
                half_light_area);
        } else if constexpr (LensingConfig::NstampType == 2) {
            BlankSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight, sigmap,
                xp, yp, sig, imax, jmax, peak, half_light_flux, half_light_area);
        } else {
            CovarSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight,
                xp, yp, sig, imax, jmax, peak, half_light_flux, half_light_area);
        }
    }

    // ==========================================
    // Function: Jointly validate a source and estimate its local signed noise power
    // Method: Extract one large local region, fit its same-amplifier outer-shell plane once,
    //         recenter and decorate the source stamp, then form a masked covariance and its
    //         normalized ns-by-ns Fourier transform without clipping negative modes.
    // ==========================================
    void CovarSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noisePower,
        int nx, int ny, const std::vector<float>& array, const std::vector<int>& weight,
        double xp, double yp, double sig, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area) {
        flag = 0;
        const std::size_t chipElements = static_cast<std::size_t>(nx)
                                       * static_cast<std::size_t>(ny);
        if (nx <= 0 || ny <= 0 || array.size() != chipElements
            || weight.size() != chipElements || !std::isfinite(sig) || sig <= 0.0) {
            flag = -1;
            return;
        }

        const int initialCenterX = static_cast<int>(xp + 0.5) - 1;
        const int initialCenterY = static_cast<int>(yp + 0.5) - 1;
        const int ccdSplit = RuntimeConfigStore::get().lensing.ccd_split;
        if (initialCenterX - LensingConfig::nl_2 < LensingConfig::chip_edge_margin - 1
            || initialCenterX + LensingConfig::nl_2
                   > nx - LensingConfig::chip_edge_margin - 1
            || initialCenterY - LensingConfig::nl_2 < LensingConfig::chip_edge_margin - 1
            || initialCenterY + LensingConfig::nl_2
                   > ny - LensingConfig::chip_edge_margin - 1) {
            flag = -1;
            return;
        }

        const int regionSize = LensingConfig::noise_region_size;
        const int regionHalf = regionSize / 2;
        const int localStartX = initialCenterX - regionHalf;
        const int localStartY = initialCenterY - regionHalf;
        const int sourceOffset = regionHalf - LensingConfig::nl_2;
        const std::size_t regionElements = static_cast<std::size_t>(regionSize)
                                         * static_cast<std::size_t>(regionSize);
        std::vector<float> localImage(regionElements, 0.0f);
        std::vector<int> localWeight(regionElements, 0);

        for (int localY = 0; localY < regionSize; ++localY) {
            const int chipY = localStartY + localY;
            if (chipY < 0 || chipY >= ny) continue;
            for (int localX = 0; localX < regionSize; ++localX) {
                const int chipX = localStartX + localX;
                if (chipX < 0 || chipX >= nx) continue;
                const std::size_t localIndex = static_cast<std::size_t>(localY)
                                             * static_cast<std::size_t>(regionSize)
                                             + static_cast<std::size_t>(localX);
                const std::size_t chipIndex = static_cast<std::size_t>(chipY)
                                            * static_cast<std::size_t>(nx)
                                            + static_cast<std::size_t>(chipX);
                localImage[localIndex] = array[chipIndex];
                localWeight[localIndex] = weight[chipIndex];
            }
        }

        double planeA = 0.0;
        double planeB = 0.0;
        double planeC = 0.0;
        if (!NoisePlaneFit::fitNoiseRegionPlane(
                localImage, localWeight, regionSize, LensingConfig::noise_inner_size,
                sourceOffset, localStartX, localStartY, nx, ny, ccdSplit, initialCenterX,
                planeA, planeB, planeC)) {
            flag = -1;
            return;
        }

        std::vector<double> residual(regionElements, 0.0);
        std::vector<float> sourceLocal(LensingConfig::nl * LensingConfig::nl, 0.0f);
        std::vector<int> sourceWeight(LensingConfig::nl * LensingConfig::nl, 0);
        for (int localY = 0; localY < regionSize; ++localY) {
            const double planeY = static_cast<double>(localY - sourceOffset + 1);
            for (int localX = 0; localX < regionSize; ++localX) {
                const double planeX = static_cast<double>(localX - sourceOffset + 1);
                const std::size_t localIndex = static_cast<std::size_t>(localY)
                                             * static_cast<std::size_t>(regionSize)
                                             + static_cast<std::size_t>(localX);
                residual[localIndex] = static_cast<double>(localImage[localIndex])
                                     - (planeA + planeB * planeX + planeC * planeY);
            }
        }
        for (int y = 0; y < LensingConfig::nl; ++y) {
            for (int x = 0; x < LensingConfig::nl; ++x) {
                const std::size_t localIndex = static_cast<std::size_t>(sourceOffset + y)
                                             * static_cast<std::size_t>(regionSize)
                                             + static_cast<std::size_t>(sourceOffset + x);
                const std::size_t sourceIndex = static_cast<std::size_t>(y)
                                              * static_cast<std::size_t>(LensingConfig::nl)
                                              + static_cast<std::size_t>(x);
                sourceLocal[sourceIndex] = static_cast<float>(residual[localIndex]);
                sourceWeight[sourceIndex] = localWeight[localIndex];
            }
        }

        int boundx[2] = {0, 0};
        int boundy[2] = {0, 0};
        double total_flux = 0.0;
        int total_area = 0;
        double radius = 0.0;
        int sourceCenterX = 0;
        int sourceCenterY = 0;
        ImageProcessing::markSource(
            LensingConfig::nl, sourceLocal, sourceWeight, sig,
            LensingConfig::source_thresh, LensingConfig::core_thresh,
            boundx, boundy, total_flux, total_area, peak,
            half_light_flux, half_light_area, flag, radius,
            sourceCenterX, sourceCenterY);
        if (flag < 0) {
            return;
        }

        if (peak > LensingConfig::saturation_thresh / sig
            || radius >= LensingConfig::ns_2 - LensingConfig::flag_thresh) {
            flag = -1;
            return;
        }

        const int sourceCutX = sourceCenterX - LensingConfig::ns_2;
        const int sourceCutY = sourceCenterY - LensingConfig::ns_2;
        if (sourceCutX < 0 || sourceCutX + LensingConfig::ns > LensingConfig::nl
            || sourceCutY < 0 || sourceCutY + LensingConfig::ns > LensingConfig::nl) {
            flag = -1;
            return;
        }

        const int finalLocalCenterX = sourceOffset + sourceCenterX;
        const int finalLocalCenterY = sourceOffset + sourceCenterY;
        const int finalChipCenterX = localStartX + finalLocalCenterX;
        const int sourceStampStartX = finalChipCenterX - LensingConfig::ns_2;
        if (NoiseCovariance::sourceStampCrossesAmplifier(
                nx, ccdSplit, sourceStampStartX, LensingConfig::ns)) {
            flag = -1;
            return;
        }

        sourceStamp.assign(LensingConfig::nsns, 0.0f);
        std::vector<int> sourceStampWeight(LensingConfig::nsns, 0);
        for (int y = 0; y < LensingConfig::ns; ++y) {
            for (int x = 0; x < LensingConfig::ns; ++x) {
                const std::size_t outputIndex = static_cast<std::size_t>(y)
                                              * static_cast<std::size_t>(LensingConfig::ns)
                                              + static_cast<std::size_t>(x);
                const std::size_t inputIndex = static_cast<std::size_t>(sourceCutY + y)
                                             * static_cast<std::size_t>(LensingConfig::nl)
                                             + static_cast<std::size_t>(sourceCutX + x);
                sourceStamp[outputIndex] = sourceLocal[inputIndex];
                sourceStampWeight[outputIndex] = sourceWeight[inputIndex];
            }
        }

        imax = 0;
        for (int x = 0; x < LensingConfig::ns; ++x) {
            int invalid = 0;
            for (int y = 0; y < LensingConfig::ns; ++y) {
                const std::size_t index = static_cast<std::size_t>(y)
                                        * static_cast<std::size_t>(LensingConfig::ns)
                                        + static_cast<std::size_t>(x);
                if (sourceStampWeight[index] == 0) ++invalid;
            }
            imax = std::max(imax, invalid);
        }

        jmax = 0;
        for (int y = 0; y < LensingConfig::ns; ++y) {
            int invalid = 0;
            for (int x = 0; x < LensingConfig::ns; ++x) {
                const std::size_t index = static_cast<std::size_t>(y)
                                        * static_cast<std::size_t>(LensingConfig::ns)
                                        + static_cast<std::size_t>(x);
                if (sourceStampWeight[index] == 0) ++invalid;
            }
            jmax = std::max(jmax, invalid);
        }
        const int amplifierBoundary = nx / 2;
        const int sourceAmplifier = finalChipCenterX < amplifierBoundary ? 0 : 1;
        const int innerStartX = finalLocalCenterX - LensingConfig::noise_inner_size / 2;
        const int innerStartY = finalLocalCenterY - LensingConfig::noise_inner_size / 2;
        const int innerEndX = innerStartX + LensingConfig::noise_inner_size;
        const int innerEndY = innerStartY + LensingConfig::noise_inner_size;

        std::vector<unsigned char> covarianceMask(regionElements, 0U);
        int validPixels = 0;
        for (int localY = 0; localY < regionSize; ++localY) {
            const int chipY = localStartY + localY;
            for (int localX = 0; localX < regionSize; ++localX) {
                const int chipX = localStartX + localX;
                const std::size_t localIndex = static_cast<std::size_t>(localY)
                                             * static_cast<std::size_t>(regionSize)
                                             + static_cast<std::size_t>(localX);
                const bool insideExclusion = localX >= innerStartX && localX < innerEndX
                                          && localY >= innerStartY && localY < innerEndY;
                if (insideExclusion || localWeight[localIndex] != 1
                    || chipX < 0 || chipX >= nx || chipY < 0 || chipY >= ny
                    || !std::isfinite(residual[localIndex])) {
                    continue;
                }
                if (ccdSplit == 2) {
                    const int pixelAmplifier = chipX < amplifierBoundary ? 0 : 1;
                    if (pixelAmplifier != sourceAmplifier) {
                        continue;
                    }
                }
                covarianceMask[localIndex] = 1U;
                ++validPixels;
            }
        }
        if (validPixels < LensingConfig::noise_cov_min_valid_pixels) {
            flag = -1;
            return;
        }

        std::vector<double> covariance;
        if (!NoiseCovariance::computeMaskedCovarianceFFT(
                regionSize, LensingConfig::noise_cov_fft_size,
                LensingConfig::noise_cov_max_lag,
                LensingConfig::noise_cov_min_pair_fraction,
                residual, covarianceMask, covariance)) {
            flag = -1;
            return;
        }

        const int lagSide = 2 * LensingConfig::noise_cov_max_lag + 1;
        const std::size_t zeroLagIndex =
            static_cast<std::size_t>(LensingConfig::noise_cov_max_lag)
                * static_cast<std::size_t>(lagSide)
            + static_cast<std::size_t>(LensingConfig::noise_cov_max_lag);
        const double zeroLagCovariance = covariance[zeroLagIndex];
        if (!std::isfinite(zeroLagCovariance) || zeroLagCovariance <= 0.0) {
            flag = -1;
            return;
        }
        const double sigmaRatio = std::sqrt(zeroLagCovariance) / sig;
        if (!std::isfinite(sigmaRatio)
            || sigmaRatio <= LensingConfig::noise_cov_sigma_ratio_min
            || sigmaRatio >= LensingConfig::noise_cov_sigma_ratio_max) {
            flag = -1;
            return;
        }

        double maxImaginary = 0.0;
        double negativeFraction = 0.0;
        if (!NoiseCovariance::covarianceToFiniteStampNoisePower(
                LensingConfig::ns, LensingConfig::noise_cov_max_lag,
                covariance, noisePower, maxImaginary, negativeFraction)) {
            flag = -1;
            return;
        }

        double maxPowerMagnitude = 0.0;
        for (float value : noisePower) {
            maxPowerMagnitude = std::max(maxPowerMagnitude, std::abs(static_cast<double>(value)));
        }
        if (maxImaginary > LensingConfig::noise_cov_imag_tolerance
                               * std::max(1.0e-20, maxPowerMagnitude)
            || negativeFraction > LensingConfig::noise_cov_max_negative_fraction) {
            flag = -1;
            return;
        }
        const bool hasMaskedSourcePixel = std::any_of(
            sourceStampWeight.begin(), sourceStampWeight.end(),
            [](int value) { return value == 0; });
        if (hasMaskedSourcePixel) {
            int synthesisSize = 0;
            std::vector<float> synthesisPower;
            double synthesisMaxImaginary = 0.0;
            if (!NoiseCovariance::covarianceToSynthesisPower(
                    LensingConfig::ns, LensingConfig::noise_cov_max_lag,
                    covariance, synthesisSize, synthesisPower,
                    synthesisMaxImaginary)) {
                flag = -1;
                return;
            }
            double maximumSynthesisMagnitude = 0.0;
            for (float value : synthesisPower) {
                maximumSynthesisMagnitude = std::max(
                    maximumSynthesisMagnitude, std::abs(static_cast<double>(value)));
            }
            if (synthesisMaxImaginary > LensingConfig::noise_cov_imag_tolerance
                                           * std::max(1.0e-20, maximumSynthesisMagnitude)
                || !ImageProcessing::decorateStampCorrelated(
                    LensingConfig::ns, synthesisSize, synthesisPower,
                    zeroLagCovariance, sourceStampWeight, sourceStamp)) {
                flag = -1;
                return;
            }
        }
    }

    // ==========================================
    // Function: Publish star candidates selected from the source catalog
    // Method: Filter Stage-3 sources by SNR and route candidate metadata and
    //         stamp products through checked main-process writers.
    // ==========================================
    void genStarCandidate(const std::string& dirOutput, const std::string& prefix, int& nstar, int& procError) {
        nstar = 0;

        std::vector<std::vector<float>> source_para;
        source_para.reserve(LensingConfig::ngal_max);
        int ngal = 0;

        if (procError != 1) {
            std::string filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_SrcInfo", prefix, "_source_info.dat");
            std::ifstream fin(filename);
            if (!fin.is_open()) {
                MPIFailure::abortWorld("read source info for star candidates",
                                       filename);
            }

            std::string header;
            std::getline(fin, header); // skip header

            constexpr int source_info_fields = LensingConfig::iflag + 1;
            std::vector<float> aa(source_info_fields, 0.0f);
            while (true) {
                bool read_ok = true;
                for (int i = 0; i < source_info_fields; ++i) {
                    if (!(fin >> aa[i])) {
                        read_ok = false;
                        break;
                    }
                }
                if (!read_ok) break;

                std::vector<float> row(LensingConfig::src_npara, 0.0f);
                for (int i = 0; i < source_info_fields; ++i) {
                    row[i] = aa[i];
                }
                double snr = row[LensingConfig::ih_flux] / std::sqrt(row[LensingConfig::ih_area]);
                row[10] = snr;
                source_para.push_back(row);
                ngal = static_cast<int>(source_para.size());
            }
            fin.close();
        }

        std::vector<float> source_collect;
        std::vector<float> noise_collect;
        if (ngal > 0) {
            std::string filename_noise = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Noise", prefix, "_noise.fits");
            FitsIO::StampCubeShape noiseShape;
            if (!FitsIO::readStampCube(filename_noise, noiseShape, noise_collect)
                || !noiseShape.matches(LensingConfig::ns, LensingConfig::ns, ngal)) {
                MPIFailure::abortWorld(
                    "read Stage 3 source-noise cube with expected shape",
                    filename_noise);
            }

            std::string filename_source = OutputLayout::chipPath(
                dirOutput, "stamps/fits_Src", prefix, "_source.fits");
            FitsIO::StampCubeShape sourceShape;
            if (!FitsIO::readStampCube(filename_source, sourceShape, source_collect)
                || !sourceShape.matches(LensingConfig::ns, LensingConfig::ns, ngal)) {
                MPIFailure::abortWorld(
                    "read Stage 3 source cube with expected shape",
                    filename_source);
            }
        }

        std::vector<float> star_source_collect;
        std::vector<float> star_noise_collect;
        std::vector<std::vector<float>> star_para;
        star_para.reserve(LensingConfig::nstar_max);

        for (int i = 0; i < ngal; ++i) {
            if (source_para[i][10] < LensingConfig::SNR_PSF) continue;

            int offset_src = i * LensingConfig::ns * LensingConfig::ns;
            const int stampSize = LensingConfig::ns * LensingConfig::ns;
            star_source_collect.insert(
                star_source_collect.end(), source_collect.begin() + offset_src,
                source_collect.begin() + offset_src + stampSize);
            star_noise_collect.insert(
                star_noise_collect.end(), noise_collect.begin() + offset_src,
                noise_collect.begin() + offset_src + stampSize);

            std::vector<float> row(4, 0.0f);
            row[0] = source_para[i][0];
            row[1] = source_para[i][1];
            row[2] = source_para[i][2];
            row[3] = source_para[i][10];
            star_para.push_back(row);
            nstar = static_cast<int>(star_para.size());
        }

        std::string filename_star_info = OutputLayout::chipPath(
            dirOutput, "stamps/dat_StarCanInfo", prefix, "_star_can_info.dat");
        MainIO::OutputFile fout(filename_star_info);
        fout << "ig xp yp SNR\n";
        for (int i = 0; i < nstar; ++i) {
            fout << star_para[i][0] << " " << star_para[i][1] << " " << star_para[i][2] << " " << star_para[i][3] << "\n";
        }
        fout.close();

        if (nstar > 0) {
            std::string filename_star_src = OutputLayout::chipPath(
                dirOutput, "stamps/fits_StarCan", prefix, "_star_can.fits");
            FitsIO::writeStampCube(filename_star_src, LensingConfig::ns,
                                   LensingConfig::ns, nstar,
                                   star_source_collect);

            std::string filename_star_noise = OutputLayout::chipPath(
                dirOutput, "stamps/fits_StarCanN", prefix, "_star_can_noise.fits");
            FitsIO::writeStampCube(filename_star_noise, LensingConfig::ns,
                                   LensingConfig::ns, nstar,
                                   star_noise_collect);
        }
    }

    // ==========================================
    // Function: Publish star candidates selected directly from detections
    // Method: Re-extract qualifying detections through the selected source/noise path and route
    //         candidate text/FITS products through checked writers.
    // ==========================================
    void genStarCandidateDirect(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                                const std::vector<int>& weight,
                                const std::vector<float>& sigmap,
                                int& nstar, int& procError) {
        nstar = 0;

        std::vector<float> star_source_collect;
        std::vector<float> star_noise_collect;
        std::vector<std::vector<float>> star_para;
        star_para.reserve(LensingConfig::nstar_max);

        if (procError != 1) {
            std::string catname = OutputLayout::chipPath(
                dirOutput, "stamps/cat_Orig", prefix, ".cat");
            std::ifstream fin(catname);
            if (!fin.is_open()) {
                MPIFailure::abortWorld(
                    "read source catalog for direct star candidates", catname);
            }

            std::string header;
            std::getline(fin, header); // skip header

            double xp, yp, sig, total_flux, half_light_flux, peak, rf;
            int total_area, half_light_area;

            while (fin >> xp >> yp >> total_area >> half_light_area >> sig >> total_flux >> half_light_flux >> peak >> rf) {
                double temp = half_light_area;
                double snr = half_light_flux / std::sqrt(temp);
                if (snr < LensingConfig::SNR_PSF * 0.5) continue;

                int flag = 0;
                std::vector<float> source(LensingConfig::nsns, 0.0f);
                std::vector<float> noise(LensingConfig::nsns, 0.0f);
                int imax = 0, jmax = 0;
                extractSourceAndNoise(
                    flag, source, noise, nx, ny, array, weight, sigmap, xp, yp, sig,
                    imax, jmax, peak, half_light_flux, half_light_area);
                if (flag < 0) continue;

                temp = half_light_area;
                snr = half_light_flux / std::sqrt(temp);

                if (snr < LensingConfig::SNR_PSF) continue;

                star_source_collect.insert(
                    star_source_collect.end(), source.begin(), source.end());
                star_noise_collect.insert(
                    star_noise_collect.end(), noise.begin(), noise.end());

                std::vector<float> row(4, 0.0f);
                row[0] = static_cast<float>(star_para.size() + 1);
                row[1] = xp;
                row[2] = yp;
                row[3] = snr;
                star_para.push_back(row);
                nstar = static_cast<int>(star_para.size());
            }
            fin.close();
        }

        std::string filename_star_info = OutputLayout::chipPath(
            dirOutput, "stamps/dat_StarCanInfo", prefix, "_star_can_info.dat");
        MainIO::OutputFile fout(filename_star_info);
        fout << "ig xp yp SNR\n";
        for (int i = 0; i < nstar; ++i) {
            fout << star_para[i][0] << " " << star_para[i][1] << " " << star_para[i][2] << " " << star_para[i][3] << "\n";
        }
        fout.close();

        if (nstar > 0) {
            std::string filename_star_src = OutputLayout::chipPath(
                dirOutput, "stamps/fits_StarCan", prefix, "_star_can.fits");
            FitsIO::writeStampCube(filename_star_src, LensingConfig::ns,
                                   LensingConfig::ns, nstar,
                                   star_source_collect);

            std::string filename_star_noise = OutputLayout::chipPath(
                dirOutput, "stamps/fits_StarCanN", prefix, "_star_can_noise.fits");
            FitsIO::writeStampCube(filename_star_noise, LensingConfig::ns,
                                   LensingConfig::ns, nstar,
                                   star_noise_collect);
        }
    }

    void generateGalCatFileName(const double cRVAL[2], std::string& filename, std::vector<std::string>& sortfile, int& sortnum) {
        std::vector<std::string> filenames = UniversalUtils::generateGalCatFileNames(
            filename, cRVAL, ExtCatConfig::SOURCE_CAT_TILE_PREFIX);
        sortnum = static_cast<int>(filenames.size());
        sortfile.resize(filenames.size());
        for (size_t i = 0; i < filenames.size(); ++i) {
            sortfile[i] = filenames[i];
        }
    }
}

namespace POFKStamps {

// ==========================================
// Function: Read the accepted Stage 3 targets in publication order
// Method: Skip the column labels and read ig, xp, yp and sigma from each row.
// ==========================================
static std::vector<Target> readTargets(const std::string& filename) {
    std::ifstream stream(filename);
    if (!stream) throw std::runtime_error("open Stage 3 source_info: " + filename);
    std::string line;
    std::getline(stream, line);
    std::vector<Target> targets;
    while (std::getline(stream, line)) {
        Target target;
        double id;
        if (std::sscanf(line.c_str(), "%lf %lf %lf %lf", &id, &target.x, &target.y, &target.sigma) != 4)
            throw std::runtime_error("read Stage 3 target: " + filename);
        target.id = static_cast<long long>(id);
        targets.push_back(target);
    }
    if (stream.bad()) throw std::runtime_error("read Stage 3 source_info: " + filename);
    return targets;
}

// ==========================================
// Function: Construct a fixed-center POFK stamp and its sky-plane covariance
// Method: Fit one plane to usable native pixels in the 112-minus-96 square
//         ring. Inspect the original 80-pixel Stage 3 footprint for defects
//         on that flattened image and produce only its central 64 pixels.
// ==========================================
bool makeStamp(int nx, int ny, const std::vector<float>& image, const std::vector<int>& weight,
               const Target& target, std::mt19937& rng, std::vector<float>& stamp,
               ImageProcessing::StampPlane& plane, int& nfill) {
    constexpr int ns = LensingConfig::ns, nl = LensingConfig::nl;
    constexpr int innerOrigin = (outerSide - nl) / 2;
    constexpr int offset = (nl - ns) / 2;
    static_assert(ns <= nl && nl <= innerSide && innerSide < outerSide);
    if (!(target.sigma > 0) || !std::isfinite(target.sigma) || !std::isfinite(target.x)
        || !std::isfinite(target.y) || target.x < 1 || target.x > nx
        || target.y < 1 || target.y > ny) return false;
    const int left = static_cast<int>(std::floor(target.x + 0.5)) - 1 - outerSide / 2;
    const int top = static_cast<int>(std::floor(target.y + 0.5)) - 1 - outerSide / 2;
    if (left + innerOrigin < 0 || top + innerOrigin < 0
        || left + innerOrigin + nl > nx || top + innerOrigin + nl > ny) return false;

    // Off-chip outer pixels have zero weight, including when just one side
    // of the ring is clipped. The plane uses the full cutout's one-based coordinates.
    std::vector<float> skyPixels(outerSide * outerSide, 0.0f);
    std::vector<int> skyWeight(outerSide * outerSide, 0);
    const int xmin = std::max(0, -left), xmax = std::min(outerSide, nx - left);
    const int ymin = std::max(0, -top), ymax = std::min(outerSide, ny - top);
    for (int y = ymin; y < ymax; ++y) {
        for (int x = xmin; x < xmax; ++x) {
            const int local = y * outerSide + x, chip = (top + y) * nx + left + x;
            if (std::isfinite(image[chip])) {
                skyPixels[local] = image[chip];
                skyWeight[local] = weight[chip];
            }
        }
    }
    int flag = 0;
    ImageProcessing::flattenStamp2D(innerSide, outerSide, skyPixels, skyWeight, flag, &plane);
    if (flag < 0) return false;

    std::vector<float> pixels(nl * nl);
    std::vector<int> local_weight(nl * nl);
    for (int y = 0; y < nl; ++y) {
        const int start = (y + innerOrigin) * outerSide + innerOrigin;
        std::copy_n(skyPixels.begin() + start, nl, pixels.begin() + y * nl);
        std::copy_n(skyWeight.begin() + start, nl, local_weight.begin() + y * nl);
    }
    int bx[2]{}, by[2]{}, area{}, half_area{}, peak_x{}, peak_y{};
    double flux{}, peak{}, half{}, radius{};
    ImageProcessing::markSource(nl, pixels, local_weight, target.sigma,
                                LensingConfig::source_thresh, LensingConfig::core_thresh,
                                bx, by, flux, area, peak, half, half_area, flag, radius, peak_x, peak_y);
    if (flag < 0 || peak > LensingConfig::saturation_thresh / target.sigma
        || radius >= LensingConfig::ns_2 - LensingConfig::flag_thresh) return false;
    std::normal_distribution<double> noise(0.0, target.sigma);
    for (int y = 0; y < ns; ++y) {
        for (int x = 0; x < ns; ++x) {
            const int local = (y + offset) * nl + x + offset;
            if (local_weight[local] == 0) {
                stamp[y * ns + x] = static_cast<float>(noise(rng));
                ++nfill;
            } else {
                stamp[y * ns + x] = pixels[local];
            }
        }
    }
    return true;
}

// ==========================================
// Function: Check a CFITSIO output operation
// Method: Include the CFITSIO message and destination in the pipeline failure.
// ==========================================
static void checkFits(int status, const std::string& path) {
    if (!status) return;
    char message[FLEN_STATUS];
    fits_get_errstatus(status, message);
    throw std::runtime_error("Stage 3 photometry FITS " + path + ": " + message);
}

// ==========================================
// Function: Write the single-CCD photometry MEF
// Method: Publish atomically, in source_info order, with a primary calibration
//         header and one plane-subtracted image extension per target (including failures).
// ==========================================
void writeChip(const std::string& root, const std::string& prefix,
                      const std::string& science, int nx, int ny,
                      const std::vector<float>& image, const std::vector<int>& weight,
                      bool invalid) {
    const auto info = OutputLayout::chipPath(root, "stamps/dat_SrcInfo", prefix, "_source_info.dat");
    const auto path = OutputLayout::chipPath(
        root, OutputLayout::PHOTOMETRY_STAMP_DIRECTORY, prefix, "_photometry.fits");
    if (invalid) {
        MainIO::OutputFile empty(info);
        empty << stage3SourceColumns << '\n';
        empty.close();
    }
    const auto targets = readTargets(info);
    std::string temp = path + ".XXXXXX";
    const int descriptor = mkstemp(temp.data());
    if (descriptor < 0) throw std::runtime_error("create temporary photometry file in " + path);
    close(descriptor);
    fitsfile* output = nullptr;
    int status = 0;
    try {
        fits_create_file(&output, ("!" + temp).c_str(), &status);
        fits_create_img(output, BYTE_IMG, 0, nullptr, &status);
        if (!invalid) POFKCalibration::writePrimary(output, science, status);
        checkFits(status, path);

        // FNV-1a over the CCD identity, then seed independently for each target.
        std::uint32_t chip_seed = 2166136261u;
        for (unsigned char ch : prefix) chip_seed = (chip_seed ^ ch) * 16777619u;
        for (std::size_t i = 0; i < targets.size(); ++i) {
            const auto& target = targets[i];
            const auto id = static_cast<std::uint64_t>(target.id);
            std::seed_seq seed{chip_seed, static_cast<std::uint32_t>(id),
                               static_cast<std::uint32_t>(id >> 32), static_cast<std::uint32_t>(i)};
            std::mt19937 rng(seed);
            std::vector<float> stamp(LensingConfig::nsns, std::numeric_limits<float>::quiet_NaN());
            ImageProcessing::StampPlane plane;
            int nfill = 0;
            int valid = makeStamp(nx, ny, image, weight, target, rng, stamp, plane, nfill);
            long axes[2]{LensingConfig::ns, LensingConfig::ns};
            fits_create_img(output, FLOAT_IMG, 2, axes, &status);
            fits_write_img(output, TFLOAT, 1, stamp.size(), stamp.data(), &status);
            fits_write_key(output, TINT, "PFKVALID", &valid, "1 = valid photometry stamp", &status);
            fits_write_key(output, TINT, "NFILL", &nfill, "noise-filled pixels in the 64x64 crop", &status);
            if (valid) {
                const char* coeff_keys[] = {"BGA", "BGB", "BGC"};
                const char* cov_keys[] = {"BGCAA", "BGCAB", "BGCAC", "BGCBB", "BGCBC", "BGCCC"};
                for (std::size_t k = 0; k < plane.coefficients.size(); ++k)
                    fits_write_key(output, TDOUBLE, coeff_keys[k], &plane.coefficients[k],
                                   "removed plane: 1,x,y in one-based cutout coordinates", &status);
                for (std::size_t k = 0; k < plane.covariance.size(); ++k)
                    fits_write_key(output, TDOUBLE, cov_keys[k], &plane.covariance[k],
                                   "covariance of the removed sky plane", &status);
            }
            checkFits(status, path);
        }
        fits_close_file(output, &status);
        output = nullptr;
        checkFits(status, path);
        std::filesystem::rename(temp, path);
    } catch (...) {
        int close_status = 0;
        if (output) fits_close_file(output, &close_status);
        unlink(temp.c_str());
        throw;
    }
}
}
