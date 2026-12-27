#include "process_main/SourceExtractor.hpp"
#include "process_main/POFKStamps.hpp"
#include "process_main/POFKCalibration.hpp"
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include "process_main/F77NoiseSelection.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/OutputFile.hpp"
#include "process_main/MPIFailure.hpp"
#include "general/OutputLayout.hpp"
#include "general/NumericRow.hpp"
#include <sstream>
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
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <utility>

namespace {
constexpr char stage3SourceColumns[] =
    "ig xp yp sigma peak imax jmax half_light_flux half_light_area flag";
}

namespace SourceExtractor {

    namespace {
        // ==========================================
        // Function: Compute a robust sample median for noise-candidate quality control
        // Method: Partition the caller's scratch samples in place and average
        //         the two central order statistics for even-sized samples.
        // ==========================================
        double sampleMedian(std::vector<double>& values) {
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
    // Function: Reconstruct Stage 1 noise in science-pixel units
    // Method: Evaluate each plane over its own half-open amplifier span.
    //         The right amplifier owns the last column of an odd-width CCD.
    // ==========================================
    bool buildSigmaMap(int nx, int ny, int ccdSplit, const std::vector<double>& coefficients,
                       std::vector<float>& sigmap) {
        if ((ccdSplit != 1 && ccdSplit != 2) || nx < ccdSplit || ny < 1
            || coefficients.size() != static_cast<std::size_t>(3 * ccdSplit)) return false;
        sigmap.resize(static_cast<std::size_t>(nx) * ny);
        for (int amp = 0; amp < ccdSplit; ++amp) {
            const int begin = amp == 0 ? 0 : nx / 2;
            const int end = amp + 1 == ccdSplit ? nx : nx / 2;
            const auto* plane = coefficients.data() + 3 * amp;
            for (int y = 0; y < ny; ++y) {
                const double row = plane[2] * (y + 1);
                for (int x = begin; x < end; ++x) {
                    const double variance = 0.5 * (plane[0] + plane[1] * (x + 1) + row);
                    const float sigma = static_cast<float>(std::sqrt(variance));
                    if (!(sigma > 0.0f) || !std::isfinite(sigma)) return false;
                    sigmap[static_cast<std::size_t>(y) * nx + x] = sigma;
                }
            }
        }
        return true;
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

        int science_ccd = 0;
        if (!FitsIO::readImage(imageFile, nx, ny, array,
                               lensing.include_flat == 1 ? &science_ccd : nullptr)) {
            MPIFailure::abortWorld("read source-extraction image", imageFile);
        }

        std::string raw_prefix = UniversalUtils::getPrefix(imageFile);
        std::string PREFIX = raw_prefix;
        std::string filename = Universalblock::normFilename(imageFile, dirOutput);

        std::vector<float> normap;
        std::vector<double> bg_coeffs;
        std::vector<double> sig_coeffs;
        SkyProfiles sky;
        int norm_nx = 0, norm_ny = 0;
        if (!FitsIO::readNormHDU(filename, norm_nx, norm_ny, normap,
                                  bg_coeffs, sig_coeffs, lensing.ccd_split,
                                  LensingConfig::nct, &sky)) {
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
            int fnx = 0;
            int fny = 0;
            if (!FitsIO::readFlatField(lensing.flat_path, UniversalUtils::getChipId(imageFile),
                                       science_ccd, fnx, fny, flat)) {
                MPIFailure::abortWorld("read source-extraction flat", imageFile);
            }
            if (fnx != nx || fny != ny) {
                MPIFailure::abortWorld(
                    "validate source-extraction flat dimensions", imageFile);
            }
        }

        std::vector<int> weight(nx * ny, 1);
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                int idx = y * nx + x;
                if (!std::isfinite(normap[idx]) || normap[idx] < -900.0f) {
                    weight[idx] = 0;
                }
                if (lensing.include_flat == 1) {
                    if (!std::isfinite(flat[idx]) || flat[idx] < 0.5f) {
                        weight[idx] = 0;
                    } else {
                        array[idx] *= flat[idx];
                    }
                }
                if (!std::isfinite(array[idx])) {
                    weight[idx] = 0;
                    array[idx] = 0.0f;
                }
            }
        }
        std::vector<float>().swap(flat);
        // Element zero is a status code in the normalized FITS, never a sky sample.
        weight[0] = 0;

        StampNoise sigmap;
        if (!buildSigmaMap(nx, ny, lensing.ccd_split, sig_coeffs, sigmap.plane)) {
            MPIFailure::abortWorld("validate Stage 1 noise model", filename);
        }

        getExpoCatalog(dirOutput, PREFIX, nx, ny, lensing.ccd_split, lensing.detection_sigma_type,
                       sigmap, weight, normap, proc_error);
        if (proc_error != 0) MPIFailure::abortWorld("prepare source detection", PREFIX);
        // Detection consumes only the normalized image and sigma model.
        // Reuse that CCD buffer for calibrated photometry before subtraction.
        std::vector<float> photometry_pixels = std::move(normap);
        if constexpr (LensingConfig::include_BGsub == 1) {
            std::copy(array.begin(), array.end(), photometry_pixels.begin());
            subtractBackground(nx, ny, array, bg_coeffs, lensing.ccd_split,
                               LensingConfig::nct, LensingConfig::ncx);
            if (!sky.subtract(nx, ny, lensing.ccd_split, array)) {
                MPIFailure::abortWorld("apply Stage 1 residual sky", filename);
            }
        } else {
            std::vector<float>().swap(photometry_pixels);
        }

        if (lensing.ext_cat == 0) {
            genSourceCatalog(
                dirOutput, PREFIX, nx, ny, array, weight, sigmap, ngal, proc_error);
            if constexpr (LensingConfig::include_BGsub == 1) std::vector<float>().swap(array);
            std::vector<float>().swap(sigmap.plane);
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
            const auto wcs = Astrometry::readAstrometryPara(
                filename, ccdnum, cRPIX, cD, cRVAL, PU, LensingConfig::npd);
            if (wcs == Astrometry::HeaderStatus::Unavailable) {
                MPIFailure::abortWorld("read Stage 2 solution for projection", filename + " chip=" + PREFIX);
            }
            if (wcs == Astrometry::HeaderStatus::Rejected) {
                std::cerr << "Stage 3 skipped projection for " << PREFIX
                          << " (Stage 2 rejected CCD " << ccdnum << ")\n";
                proc_error = 1;
            }

            std::string catfile = runtime_config.extcat.output_directory;
            std::vector<std::string> sortfile(27);
            int sortnum = 0;

            if (proc_error == 0) {
                generateGalCatFileName(cRVAL, catfile, sortfile, sortnum);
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
        POFKStamps::writeChip(dirOutput, PREFIX, imageFile, nx, ny,
                              LensingConfig::include_BGsub == 1 ? photometry_pixels : array, weight);
    }

    namespace {
        constexpr int firstLabel = 3;

        // ==========================================
        // Function: Accumulate one island's full-precision redshift range
        // Method: Label each connected island once. A row near the CCD edge
        //         can affect deblending even if its own stamp will not fit.
        // ==========================================
        void addRedshift(int nx, int ny, std::vector<int>& weight, int x, int y,
                         double zp, std::vector<std::pair<double, double>>& ranges) {
            if (zp < 0.0 || zp > 5.0) return;
            const int label = weight[y * nx + x];
            if (label < 2) return;
            if (label == 2) {
                const int next = firstLabel + static_cast<int>(ranges.size());
                ranges.emplace_back(zp, zp);
                fillPatch(nx, ny, weight, x, y, 2, next);
            } else {
                auto& range = ranges.at(label - firstLabel);
                range.first = std::min(range.first, zp);
                range.second = std::max(range.second, zp);
            }
        }

        // ==========================================
        // Function: Read and project each external tile in catalogue order
        // Method: Number all parseable rows before sky cuts. With deblending,
        //         delay extraction until all redshift ranges are known. Cache
        //         only on-chip candidates and rescan for unusually large tiles.
        // ==========================================
        template<class Visit>
        void visitProjectedCatalog(const std::vector<std::string>& files, int count,
                                   const std::string& prefix, int nx, int ny,
                                   std::vector<int>& weight, const double crpix[2],
                                   const double cd[2][2], const double crval[2],
                                   const double pu[2][LensingConfig::npd], bool deblend,
                                   std::ostream& originals, Visit&& visit) {
            // ==========================================
            // Structure: Preserve a projected row until deblending is complete
            // Method: Retain the input index, position and original line for ordered replay.
            // ==========================================
            struct Candidate {
                std::size_t index;
                double x, y;
                std::string line;
            };
            constexpr std::size_t cacheBudget = 8U * 1024 * 1024;
            std::size_t remaining = cacheBudget;
            bool replay = false;
            std::vector<Candidate> pending;
            if (deblend) {
                pending.reserve(std::min<std::size_t>(LensingConfig::ngal_max, cacheBudget / sizeof(Candidate)));
            }
            std::vector<std::pair<double, double>> ranges;

            double ra_c = 0.0, dra = 0.0, dec_bound[2]{};
            Astrometry::getRaDecRangeFine(nx, ny, ra_c, dec_bound, dra, crpix, cd,
                                          crval, pu, LensingConfig::npd, 0.2);
            bool haveHeader = false;
            const auto scan = [&](bool label) {
                std::size_t index = 0;
                std::string line;
                for (int i = 0; i < count; ++i) {
                    std::ifstream input(files[i]);
                    if (!std::getline(input, line)) continue;
                    if (!haveHeader) {
                        originals << line << '\n';
                        haveHeader = true;
                    }
                    while (std::getline(input, line)) {
                        ExternalCatalogReader::Record record;
                        if (!ExternalCatalogReader::parseRecord(line, record)) continue;
                        ++index;
                        if (std::abs(Astrometry::diffra(record.ra, ra_c)) > dra * 0.5
                            || record.dec < dec_bound[0] || record.dec > dec_bound[1]) continue;

                        double x = 0.0, y = 0.0;
                        Astrometry::coordinateTransferPU(record.ra, record.dec, x, y, -1,
                                                         crpix, cd, crval, pu, LensingConfig::npd);
                        if (!(x >= 0.5 && x < nx + 0.5 && y >= 0.5 && y < ny + 0.5)) continue;
                        if (label) {
                            addRedshift(nx, ny, weight, static_cast<int>(x + 0.5) - 1,
                                        static_cast<int>(y + 0.5) - 1, record.zp, ranges);
                        }
                        if (x - LensingConfig::nl_2 < LensingConfig::chip_margin
                            || x + LensingConfig::nl_2 > nx - LensingConfig::chip_margin
                            || y - LensingConfig::nl_2 < LensingConfig::chip_margin
                            || y + LensingConfig::nl_2 > ny - LensingConfig::chip_margin) continue;

                        if (!label) {
                            visit(index, x, y, line);
                        } else if (!replay) {
                            if (remaining < sizeof(Candidate) || line.size() > remaining - sizeof(Candidate)) {
                                replay = true;
                                std::vector<Candidate>().swap(pending);
                            } else {
                                remaining -= sizeof(Candidate) + line.size();
                                pending.push_back({index, x, y, line});
                            }
                        }
                    }
                    if (input.bad()) MPIFailure::abortWorld("read external catalog", files[i]);
                }
            };

            scan(deblend);
            if (!haveHeader) {
                MPIFailure::abortWorld("read external catalog header", count > 0 ? files.front() : prefix);
            }
            if (!deblend) return;
            for (int& label : weight) {
                if (label < firstLabel) continue;
                const auto& range = ranges.at(label - firstLabel);
                label = range.second > range.first + LensingConfig::dz_thresh ? 0 : 2;
            }
            if (replay) {
                scan(false);
            } else {
                for (const auto& row : pending) visit(row.index, row.x, row.y, row.line);
            }
        }
    }

    // ==========================================
    // Function: Label an eight-connected patch for deblending
    // Method: Traverse each pixel once using a queue of pixel locations.
    // ==========================================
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
    // Function: Locate the first occupied position of a nonempty candidate word
    // Method: Use the compiler's trailing-zero count with a portable fallback.
    // ==========================================
    static int firstCandidate(std::uint64_t word) {
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_ctzll(word);
#else
        int first = 0;
        while (!(word & 1U)) {
            ++first;
            word >>= 1;
        }
        return first;
#endif
    }

    // ==========================================
    // Function: Label eight-connected islands eligible for sky exclusion
    // Method: Store 64 consecutive positions of each scan line per word, with
    //         adjacent lines contiguous. Consume seeds in the original row-first
    //         pilot or column-first detection order, retaining BFS neighbor order.
    // ==========================================
    template<bool pilot, class Visit>
    static void labelIslands(int nx, int ny, const std::vector<float>& normap,
                             std::vector<int>& weight, Visit visit,
                             const LocalBlankNoise* local = nullptr) {
        const int lines = pilot ? ny : nx;
        const int length = pilot ? nx : ny;
        const int blocks = (length - 1) / 64 + 1;
        std::vector<std::uint64_t> pending(static_cast<std::size_t>(blocks) * lines);
        const auto index = [lines](int x, int y) {
            const int pos = pilot ? x : y;
            return static_cast<std::size_t>(pos / 64) * lines + (pilot ? y : x);
        };
        const auto bit = [](int x, int y) {
            return std::uint64_t{1} << ((pilot ? x : y) % 64);
        };
        constexpr double threshold = LensingConfig::source_thresh;
        // Allow one float ULP around the full range of local thresholds.
        const double delta = LocalBlankNoise::maximum_residual * std::abs(threshold);
        constexpr float inf = std::numeric_limits<float>::infinity();
        const float low = std::nextafter(static_cast<float>(threshold - delta), -inf);
        const float high = std::nextafter(static_cast<float>(threshold + delta), inf);
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                const int i = y * nx + x;
                const float v = normap[i];
                if (local) {
                    if (!weight[i]) continue;
                    weight[i] = 1;
                    if (v < low || !std::isfinite(v)) continue;
                    if (!(v >= high || v / local->detectionFactor(x, y) >= threshold)) continue;
                } else if (v < threshold || weight[i] < 1 || !std::isfinite(v)) {
                    continue;
                }
                pending[index(x, y)] |= bit(x, y);
            }
        }
        std::vector<int> pixels;
        for (int line = 0; line < lines; ++line) {
            for (int block = 0; block < blocks; ++block) {
                auto& word = pending[static_cast<std::size_t>(block) * lines + line];
                while (word) {
                    const int pos = 64 * block + firstCandidate(word);
                    word &= word - 1;
                    pixels.clear();
                    pixels.push_back(pilot ? line * nx + pos : pos * nx + line);
                    for (std::size_t head = 0; head < pixels.size(); ++head) {
                        const int cx = pixels[head] % nx, cy = pixels[head] / nx;
                        for (int xx = std::max(0, cx - 1); xx <= std::min(nx - 1, cx + 1); ++xx) {
                            for (int yy = std::max(0, cy - 1); yy <= std::min(ny - 1, cy + 1); ++yy) {
                                auto& neighbors = pending[index(xx, yy)];
                                const auto mask = bit(xx, yy);
                                if (!(neighbors & mask)) continue;
                                neighbors &= ~mask;
                                pixels.push_back(yy * nx + xx);
                            }
                        }
                    }
                    if (pixels.size() < LensingConfig::area_thresh) continue;
                    for (const int i : pixels) weight[i] = 2;
                    if (pixels.size() < LensingConfig::area_max) visit(pixels);
                }
            }
        }
    }

    // ==========================================
    // Function: Build the detection catalogue and final source exclusion map
    // Method: Calibrate on a temporary sky mask when requested. Restore the
    //         Stage 1 mask for the corrected search. Evaluate the corrected
    //         significance on demand and keep the input pixels untouched.
    // ==========================================
    void getExpoCatalog(const std::string& dirOutput, const std::string& prefix,
                        int nx, int ny, int ccdSplit, int detectionSigmaType, StampNoise& sigmap,
                        std::vector<int>& weight, const std::vector<float>& normap, int& ierror) {
        if (ierror != 0) return;
        const auto size = static_cast<std::size_t>(nx) * ny;
        if ((ccdSplit != 1 && ccdSplit != 2) || nx < ccdSplit || ny <= 0
            || (detectionSigmaType != 1 && detectionSigmaType != 2)
            || weight.size() != size || normap.size() != size || sigmap.plane.size() != size) {
            ierror = 1;
            return;
        }

        sigmap.local = {};
        if (detectionSigmaType == 2) {
            // On entry the only labels are 0 (bad) and 1 (usable).
            labelIslands<true>(nx, ny, normap, weight, [](const std::vector<int>&) {});
            sigmap.local.build(nx, ny, ccdSplit, normap, weight, true);
        }

        const auto* local = detectionSigmaType == 2 ? &sigmap.local : nullptr;
        // ==========================================
        // Function: Read the significance of a pixel on a detected island
        // Method: Apply the same interpolated scale as in the threshold test.
        // ==========================================
        const auto significance = [&](int i) {
            return local ? normap[i] / local->detectionFactor(i % nx, i / nx) : normap[i];
        };
        MainIO::OutputFile fout(OutputLayout::chipPath(dirOutput, "stamps/cat_Orig", prefix, ".cat"));
        fout << " xp yp total_area half_light_area sig sig_normed_total_flux sig_normed_half_light_flux sig_normed_peak rmax\n";
        // ==========================================
        // Function: Record one accepted island in detection-sigma units
        // Method: Break peak ties near the flux centroid. Apply the peak's
        //         residual correction to the island-averaged Stage 1 plane.
        // ==========================================
        labelIslands<false>(nx, ny, normap, weight, [&](const std::vector<int>& pixels) {
            double xc = 0.0, yc = 0.0, total_flux = 0.0, sig = 0.0;
            float peak = 0.0f;
            for (const int i : pixels) {
                const float flux = significance(i);
                xc += (i % nx + 1.) * flux;
                yc += (i / nx + 1.) * flux;
                total_flux += flux;
                sig += sigmap.plane[i];
                peak = std::max(peak, flux);
            }
            if (peak < LensingConfig::core_thresh) return;
            xc /= total_flux;
            yc /= total_flux;
            sig /= pixels.size();
            double xp = 0.0, yp = 0.0, rmax = 0.0, half_light_flux = 0.0;
            double best = std::numeric_limits<double>::infinity();
            int half_light_area = 0;
            for (const int i : pixels) {
                const double xx = i % nx + 1, yy = i / nx + 1;
                const double r2 = (xx - xc) * (xx - xc) + (yy - yc) * (yy - yc);
                rmax = std::max(rmax, r2);
                const float flux = significance(i);
                if (flux == peak && r2 < best) {
                    best = r2;
                    xp = xx;
                    yp = yy;
                }
                if (flux >= peak * 0.5) {
                    ++half_light_area;
                    half_light_flux += flux;
                }
            }
            sig *= sigmap.local.detectionFactor(static_cast<int>(xp) - 1, static_cast<int>(yp) - 1);
            fout << std::fixed << std::setprecision(10)
                 << xp << " " << yp << " " << pixels.size() << " " << half_light_area << " "
                 << sig << " " << total_flux << " " << half_light_flux << " " << peak << " "
                 << std::sqrt(rmax) << "\n";
        }, local);
        fout.close();
        if constexpr (LensingConfig::NstampType == 2) {
            if (detectionSigmaType == 1) sigmap.local.build(nx, ny, ccdSplit, normap, weight);
        }
    }

    namespace {
        // ==========================================
        // Class: Publish paired stamps and metadata for either detection mode
        // Method: Retain only the current source and noise planes plus the writer batches.
        // ==========================================
        class SourceProducts {
            FitsIO::StampCubeWriter sources, noises;
            MainIO::OutputFile info;
            std::vector<float> source, noise;
            int count = 0;
        public:
            // ==========================================
            // Function: Start the aligned source and noise products for one chip
            // Method: Create the two incremental FITS writers and emit the
            //         normal metadata header even when no source passes.
            // ==========================================
            SourceProducts(const std::string& dir, const std::string& prefix)
                : sources(OutputLayout::chipPath(dir, "stamps/fits_Src", prefix, "_source.fits"),
                          LensingConfig::ns, LensingConfig::ns),
                  noises(OutputLayout::chipPath(dir, "stamps/fits_Noise", prefix, "_noise.fits"),
                         LensingConfig::ns, LensingConfig::ns),
                  info(OutputLayout::chipPath(dir, "stamps/dat_SrcInfo", prefix, "_source_info.dat")) {
                info << stage3SourceColumns << '\n';
            }

            // ==========================================
            // Function: Emit one accepted source and its matching noise sample
            // Method: Reuse the zeroed buffers and retain the original float
            //         conversion before writing each ten-column row.
            // ==========================================
            bool extract(std::size_t index, int nx, int ny, const std::vector<float>& image,
                         const std::vector<int>& weight, const StampNoise& sigmap,
                         double x, double y, double sigma, double peak, double flux, int area,
                         ImageProcessing::SourceAnchor anchor) {
                source.assign(LensingConfig::nsns, 0.0f);
                noise.assign(LensingConfig::nsns, 0.0f);
                int flag = 0, imax = 0, jmax = 0;
                extractSourceAndNoise(flag, source, noise, nx, ny, image, weight, sigmap,
                                      x, y, sigma, imax, jmax, peak, flux, area, anchor);
                if (flag < 0) return false;
                sources.append(source);
                noises.append(noise);
                info << static_cast<float>(index) << ' ' << static_cast<float>(x) << ' '
                     << static_cast<float>(y) << ' ' << static_cast<float>(sigma) << ' '
                     << static_cast<float>(peak) << ' ' << static_cast<float>(imax) << ' '
                     << static_cast<float>(jmax) << ' ' << static_cast<float>(flux) << ' '
                     << static_cast<float>(area) << ' ' << static_cast<float>(flag) << '\n';
                ++count;
                return true;
            }

            // ==========================================
            // Function: Complete one chip and return its accepted row count
            // Method: Check both FITS depths and flush the matching text file.
            // ==========================================
            int finish() {
                sources.finish(count);
                noises.finish(count);
                info.close();
                return count;
            }
        };
    }

    // ==========================================
    // Function: Publish detected source stamps and chip source metadata
    // Method: Consume the temporary detection catalog, use the chip noise model for blank
    //         candidates, and route all text/FITS products through checked main-process writers.
    // ==========================================
    void genSourceCatalog(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                          std::vector<int>& weight, const StampNoise& sigmap,
                          int& ngal, int& procError) {
        SourceProducts products(dirOutput, prefix);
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

            std::size_t ig = 0;
            while (fin >> xp >> yp >> total_area >> half_light_area >> sig >> total_flux >> half_light_flux >> peak >> rf) {
                products.extract(++ig, nx, ny, array, weight, sigmap, xp, yp, sig,
                                 peak, half_light_flux, half_light_area,
                                 {ImageProcessing::SourceAnchor::BlindPeak});
            }
        }
        ngal = products.finish();
    }

    // ==========================================
    // Function: Shrink the fractional sky correction for projected stamp checks
    // Method: Weight d = factor - 1 by d^2 / (d^2 + tau^2). Using hypot
    //         keeps the ratio bounded even for very large finite tau.
    // ==========================================
    double projectedCheckSigma(double plane, double factor, double tau) {
        if (tau == 0. || factor == 1.) return plane * factor;
        const double d = factor - 1.;
        const double ratio = d / std::hypot(d, tau);
        return plane * (1. + d * ratio * ratio);
    }

    // ==========================================
    // Function: Extract source stamps from external catalog positions
    // Method: Read configured RA, Dec, and ZP fields while skipping missing tiles and malformed
    //         rows, then always publish the captured external header with any accepted rows.
    // ==========================================
    void genSourceExtCatalog(const std::string& dirOutput, const std::vector<std::string>& sortFile, int sortNum, const std::string& prefix,
                             int nx, int ny, const std::vector<float>& array, std::vector<int>& weight,
                             const StampNoise& sigmap, const double cRPIX[2], const double cD[2][2],
                             const double cRVAL[2], const double PU[2][LensingConfig::npd], int& ngal, int& procError) {
        SourceProducts products(dirOutput, prefix);
        MainIO::OutputFile originals(OutputLayout::chipPath(
            dirOutput, "stamps/cat_Orig", prefix, "_orig.cat"));
        if (procError == 1) {
            originals << "# invalid astrometry\n";
        } else {
            const auto& lensing = RuntimeConfigStore::get().lensing;
            const bool useLocalCheck = lensing.ext_cat == 1 && lensing.detection_sigma_type == 2
                                       && LensingConfig::NstampType != 1;
            const double tau = useLocalCheck ? lensing.projected_sigma_tau : 0.;
            visitProjectedCatalog(sortFile, sortNum, prefix, nx, ny, weight, cRPIX, cD,
                                  cRVAL, PU, lensing.deblending == 1, originals,
                                  [&](std::size_t index, double x, double y, const std::string& line) {
                const int ix = static_cast<int>(x + 0.5) - 1;
                const int iy = static_cast<int>(y + 0.5) - 1;
                const double plane = sigmap.plane[iy * nx + ix];
                const double factor = sigmap.local.detectionFactor(ix, iy);
                const ImageProcessing::SourceAnchor anchor{
                    ImageProcessing::SourceAnchor::Projected, x - (ix + 1), y - (iy + 1),
                    LensingConfig::ext_source_tolerance,
                    tau > 0. ? projectedCheckSigma(plane, factor, tau) : 0.};
                if (products.extract(index, nx, ny, array, weight, sigmap, x, y,
                                     plane * factor, 0., 0., 0, anchor)) {
                    originals << line << '\n';
                }
            });
        }
        ngal = products.finish();
        originals.close();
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
    // Function: Draw a physical blank at the target's local noise amplitude
    // Method: Randomize the same-amplifier candidates. Use sky outside
    //         both cutouts for amplitude matching. The empirical blank MAD
    //         remains a quality check and never sets the transfer factor.
    // ==========================================
    double findNoise(std::vector<float>& stamps, int nx, int ny, const std::vector<float>& array,
                     const std::vector<int>& weight, const StampNoise& sigmap,
                     double xp, double yp, double sourceSig) {
        const std::size_t expectedSize = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
        if (nx <= 0 || ny <= 0 || sigmap.plane.size() != expectedSize || array.size() != expectedSize
            || weight.size() != expectedSize || stamps.size() < LensingConfig::nsns
            || !std::isfinite(sourceSig) || sourceSig <= 0.0
            || !(xp >= 1 && xp <= nx && yp >= 1 && yp <= ny)) {
            return 0.;
        }

        struct NoiseCandidate {
            int x0, y0;
            double sigma;
        };

        const int cx = static_cast<int>(xp + 0.5) - 1;
        const int cy = static_cast<int>(yp + 0.5) - 1;
        const bool split = RuntimeConfigStore::get().lensing.ccd_split == 2;
        const int left = split && cx >= nx / 2 ? nx / 2 : 0;
        const int right = split && cx < nx / 2 ? nx / 2 : nx;
        const double targetSigma = sigmap.local.adjust(cx, cy, cy, sourceSig);
        constexpr int side = LensingConfig::nl;
        constexpr int offset_xy = LensingConfig::nl_2 - LensingConfig::ns_2;
        constexpr int margin = LensingConfig::chip_edge_margin;

        // ==========================================
        // Function: Screen a blank without ranking its observed fluctuations
        // Method: Stop at the first central source pixel or excessive masked area.
        // ==========================================
        const auto usable = [&](const NoiseCandidate& candidate) {
            int bad = 0;
            for (int y = 0; y < side; ++y) {
                const int* row = weight.data() + (candidate.y0 + y) * nx + candidate.x0;
                if (y >= offset_xy && y < side - offset_xy
                    && std::any_of(row + offset_xy, row + side - offset_xy,
                                   [](int value) { return value > 1; })) return false;
                bad += static_cast<int>(std::count(row, row + side, 0));
                if (bad > side) return false;
            }
            return true;
        };

        // ==========================================
        // Function: Check and extract a candidate that passed geometry cuts
        // Method: Apply the same plane, MAD, tail and mask gates on both rings.
        // ==========================================
        const auto extract = [&](const NoiseCandidate& candidate) {
            if (!usable(candidate)) return false;
            std::vector<float> stampl(side * side);
            std::vector<int> weightl(side * side);
            for (int y = 0; y < side; ++y) {
                const auto from = static_cast<std::size_t>(candidate.y0 + y) * nx + candidate.x0;
                std::copy_n(array.data() + from, side, stampl.data() + y * side);
                std::copy_n(weight.data() + from, side, weightl.data() + y * side);
            }

            int candidateFlag = 0;
            ImageProcessing::flattenStamp2D(
                LensingConfig::ns, LensingConfig::nl, stampl, weightl, candidateFlag);
            if (candidateFlag < 0) {
                return false;
            }

            std::vector<double> validPixels;
            validPixels.reserve(static_cast<std::size_t>(LensingConfig::nsns));
            for (int y = 0; y < LensingConfig::ns; ++y) {
                for (int x = 0; x < LensingConfig::ns; ++x) {
                    const int index = (y + offset_xy) * LensingConfig::nl + x + offset_xy;
                    if (weightl[index] == 1) {
                        if (!std::isfinite(stampl[index])) return false;
                        validPixels.push_back(stampl[index]);
                    }
                }
            }
            if (validPixels.empty()) {
                return false;
            }

            const double median = sampleMedian(validPixels);
            std::vector<double> deviations(validPixels.size());
            std::transform(validPixels.begin(), validPixels.end(), deviations.begin(),
                           [median](double pixel) { return std::abs(pixel - median); });
            const double sigmaMad = 1.4826 * sampleMedian(deviations);
            if (!std::isfinite(sigmaMad) || sigmaMad <= 0.0) {
                return false;
            }

            const double madRatio = sigmaMad / candidate.sigma;
            if (madRatio <= LensingConfig::noise_mad_ratio_min
                || madRatio >= LensingConfig::noise_mad_ratio_max) {
                return false;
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
                return false;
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
                return false;
            }

            const double amplitude = targetSigma / candidate.sigma;
            std::vector<int> weights(LensingConfig::nsns, 0);
            for (int y = 0; y < LensingConfig::ns; ++y) {
                for (int x = 0; x < LensingConfig::ns; ++x) {
                    const int outputIndex = y * LensingConfig::ns + x;
                    const int inputIndex = (y + offset_xy) * LensingConfig::nl + x + offset_xy;
                    stamps[outputIndex] = static_cast<float>(stampl[inputIndex] * amplitude);
                    weights[outputIndex] = weightl[inputIndex];
                }
            }

            ImageProcessing::decorateStamp(
                LensingConfig::ns, targetSigma, weights, stamps);
            return true;
        };

        // The second ring is a fallback for crowded or partly masked fields.
        // A candidate is never shared with the target's own expanded stamp.
        constexpr int last_ring = LocalBlankNoise::last_ring;
        std::array<NoiseCandidate, 8 * last_ring> candidates;
        for (int ring = LocalBlankNoise::first_ring; ring <= last_ring; ++ring) {
            int count = 0;
            for (int i = -ring; i <= ring; ++i) {
                for (int j = -ring; j <= ring; ++j) {
                    if (std::max(std::abs(i), std::abs(j)) != ring) continue;
                    const int x = cx + i * side, y = cy + j * side;
                    const int x0 = x - side / 2, y0 = y - side / 2;
                    if (x0 < std::max(left, margin) || x0 + side > std::min(right, nx - margin)
                        || y0 < margin || y0 + side > ny - margin) continue;
                    const double model = sigmap.plane[static_cast<std::size_t>(y) * nx + x];
                    const double sigma = sigmap.local.adjust(x, y, cy, model);
                    const double ratio = sigma / targetSigma;
                    if (!(ratio > LensingConfig::noise_sigma_ratio_min
                          && ratio < LensingConfig::noise_sigma_ratio_max)) continue;
                    candidates[count++] = {x0, y0, sigma};
                }
            }
            while (count > 0) {
                const int selected = static_cast<int>(NumericalRecipes::ran1() * count);
                if (extract(candidates[selected])) return targetSigma;
                candidates[selected] = candidates[--count];
            }
        }

        return 0.;
    }

    // ==========================================
    // Function: Extract and validate a source stamp
    // Method: Revalidate blind peaks on their original island. Keep
    //         forced positions independent of the blind detection catalog.
    // ==========================================
    void checkSource(int& flag, std::vector<float>& stamps, int nx, int ny, const std::vector<float>& array,
                     const std::vector<int>& weight, double xp, double yp, double sig, int& imax, int& jmax,
                     double& peak, double& half_light_flux, int& half_light_area,
                     ImageProcessing::SourceAnchor anchor, double fillSigma) {
        flag = 0;

        int cx_0 = static_cast<int>(xp + 0.5) - 1;
        int cy_0 = static_cast<int>(yp + 0.5) - 1;

        if (cx_0 - LensingConfig::nl_2 < LensingConfig::chip_edge_margin ||
            cx_0 + LensingConfig::nl_2 > nx - LensingConfig::chip_edge_margin ||
            cy_0 - LensingConfig::nl_2 < LensingConfig::chip_edge_margin ||
            cy_0 + LensingConfig::nl_2 > ny - LensingConfig::chip_edge_margin) {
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
                                    radius, xcenter, ycenter, anchor);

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

        // Only projected thresholds can differ from catalogue S/N. Repairs use the blank model.
        ImageProcessing::decorateStamp(
            LensingConfig::ns, fillSigma > 0. ? fillSigma : sig, weights, stamps);
    }

    // ==========================================
    // Function: Produce the current QC/random blank-noise and source-stamp pair
    // Method: Use the same local amplitude to fill missing pixels in both
    //         cutouts. Start blank transfer from the uncorrected plane.
    // ==========================================
    void BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const StampNoise& sigmap,
        double xp, double yp, SourceSigma sigma, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor) {
        const double fillSigma = findNoise(noiseStamp, nx, ny, array, weight, sigmap, xp, yp, sigma.plane);
        if (!(fillSigma > 0.)) {
            flag = -1;
            return;
        }

        checkSource(flag, sourceStamp, nx, ny, array, weight,
                    xp, yp, sigma.detection, imax, jmax,
                    peak, half_light_flux, half_light_area, anchor, fillSigma);
    }

    // ==========================================
    // Function: Produce the F77 blank-noise and source-stamp pair
    // Method: Preserve the historical noise-before-source order without using
    //         the modern candidate shuffle or blank-stamp quality gates.
    // ==========================================
    void F77BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, double xp, double yp, SourceSigma sigma,
        int& imax, int& jmax, double& peak, double& half_light_flux,
        int& half_light_area) {
        flag = 0;
        findNoiseF77(
            flag, noiseStamp, nx, ny, array, weight,
            xp, yp, sigma.plane, imax, jmax);
        if (flag < 0) return;
        checkSource(
            flag, sourceStamp, nx, ny, array, weight,
            xp, yp, sigma.detection, imax, jmax,
            peak, half_light_flux, half_light_area, {}, sigma.plane);
    }

    // ==========================================
    // Function: Dispatch Stage-3 source and noise-product construction
    // Method: The catalogue supplies the detection width for both projected
    //         and blind targets. Undo only its interpolated factor to recover
    //         the original plane (island mean for blind targets) for noise QC.
    // ==========================================
    void extractSourceAndNoise(
        int& flag, std::vector<float>& sourceProduct, std::vector<float>& noiseProduct,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const StampNoise& sigmap,
        double xp, double yp, double sig, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor) {
        if (!(xp >= 1. && xp <= nx && yp >= 1. && yp <= ny && sig > 0.) || !std::isfinite(sig)) {
            flag = -1;
            return;
        }
        const int x = static_cast<int>(xp + .5) - 1;
        const int y = static_cast<int>(yp + .5) - 1;
        const SourceSigma sigma{sig, sig / sigmap.local.detectionFactor(x, y)};
        if constexpr (LensingConfig::NstampType == 1) {
            F77BlankSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight,
                xp, yp, sigma, imax, jmax, peak, half_light_flux,
                half_light_area);
        } else if constexpr (LensingConfig::NstampType == 2) {
            BlankSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight, sigmap,
                xp, yp, sigma, imax, jmax, peak, half_light_flux, half_light_area, anchor);
        } else {
            CovarSrcStamp(
                flag, sourceProduct, noiseProduct, nx, ny, array, weight,
                xp, yp, sigma, imax, jmax, peak, half_light_flux, half_light_area, anchor);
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
        double xp, double yp, SourceSigma sigma, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor) {
        flag = 0;
        const double sig = sigma.detection;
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
            sourceCenterX, sourceCenterY, anchor);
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
        const double sigmaRatio = std::sqrt(zeroLagCovariance) / sigma.plane;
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

    namespace {
        using StarRow = std::array<float, 4>;

        // ==========================================
        // Function: Publish the common metadata for either candidate path
        // Method: Preserve input order and the single-precision representation.
        // ==========================================
        void writeStarRows(const std::string& dir, const std::string& prefix,
                           const std::vector<StarRow>& rows) {
            MainIO::OutputFile out(OutputLayout::chipPath(
                dir, "stamps/dat_StarCanInfo", prefix, "_star_can_info.dat"));
            out << "ig xp yp SNR\n";
            for (const auto& row : rows) {
                out << row[0] << ' ' << row[1] << ' ' << row[2] << ' ' << row[3] << '\n';
            }
        }

        // ==========================================
        // Function: Copy only the selected planes of one Stage 3 cube
        // Method: Verify its full input depth. Read adjacent candidates in
        //         runs into one bounded buffer and write at the known depth.
        // ==========================================
        void copyStarPlanes(const std::string& input, const std::string& output, int total,
                            const std::vector<int>& selected) {
            constexpr int ns = LensingConfig::ns;
            const int count = static_cast<int>(selected.size());
            FitsIO::StampCubeReader reader;
            FitsIO::StampCubeShape shape;
            if (total > 0 && (!reader.open(input, shape) || !shape.matches(ns, ns, total))) {
                MPIFailure::abortWorld("read Stage 3 cube with expected shape", input);
            }
            FitsIO::StampCubeWriter writer(output, ns, ns, count);
            std::vector<float> planes;
            std::vector<int> batch;
            for (int first = 0; first < count;) {
                const int end = first + std::min(64, count - first);
                batch.assign(selected.begin() + first, selected.begin() + end);
                if (!reader.readSelected(batch, planes)) MPIFailure::abortWorld("read candidate planes", input);
                writer.append(planes);
                first = end;
            }
            if (!reader.close()) MPIFailure::abortWorld("close Stage 3 cube", input);
            writer.finish(count);
        }
    }

    // ==========================================
    // Function: Select blind star candidates using the published Stage 3 SNR
    // Method: Keep only selected indices and four metadata columns. Compute
    //         the ratio from the serialized floats before applying the cut.
    // ==========================================
    void genStarCandidate(const std::string& dirOutput, const std::string& prefix, int& nstar, int& procError) {
        std::vector<int> selected;
        std::vector<StarRow> rows;
        int total = 0;
        if (procError != 1) {
            const auto filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_SrcInfo", prefix, "_source_info.dat");
            std::ifstream input(filename);
            std::string line;
            if (!std::getline(input, line)) MPIFailure::abortWorld("read source info for star candidates", filename);
            constexpr int fields = LensingConfig::iflag + 1;
            std::vector<float> values(fields);
            while (std::getline(input, line)) {
                if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
                if (!NumericRow::tryDecimal(line, fields, values)) {
                    std::istringstream row(line);
                    for (float& value : values) {
                        if (!(row >> value)) MPIFailure::abortWorld("parse source info for star candidates", filename);
                    }
                }
                if (total == std::numeric_limits<int>::max()) MPIFailure::abortWorld("count source rows", filename);
                const int index = total++;
                if (!(values[LensingConfig::ih_area] > 0)) continue;
                const float snr = values[LensingConfig::ih_flux] / std::sqrt(values[LensingConfig::ih_area]);
                if (!std::isfinite(snr) || snr < LensingConfig::SNR_PSF) continue;
                selected.push_back(index);
                rows.push_back({values[0], values[1], values[2], snr});
            }
            if (input.bad()) MPIFailure::abortWorld("read source info for star candidates", filename);
        }
        copyStarPlanes(OutputLayout::chipPath(dirOutput, "stamps/fits_Src", prefix, "_source.fits"),
                       OutputLayout::chipPath(dirOutput, "stamps/fits_StarCan", prefix, "_star_can.fits"),
                       total, selected);
        copyStarPlanes(OutputLayout::chipPath(dirOutput, "stamps/fits_Noise", prefix, "_noise.fits"),
                       OutputLayout::chipPath(dirOutput, "stamps/fits_StarCanN", prefix, "_star_can_noise.fits"),
                       total, selected);
        writeStarRows(dirOutput, prefix, rows);
        nstar = static_cast<int>(rows.size());
    }

    // ==========================================
    // Function: Publish star candidates selected directly from detections
    // Method: Re-extract qualifying detections through the selected source/noise path and route
    //         candidate text/FITS products through checked writers.
    // ==========================================
    void genStarCandidateDirect(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                                const std::vector<int>& weight,
                                const StampNoise& sigmap,
                                int& nstar, int& procError) {
        nstar = 0;

        FitsIO::StampCubeWriter stars(OutputLayout::chipPath(
            dirOutput, "stamps/fits_StarCan", prefix, "_star_can.fits"), LensingConfig::ns, LensingConfig::ns);
        FitsIO::StampCubeWriter starNoise(OutputLayout::chipPath(
            dirOutput, "stamps/fits_StarCanN", prefix, "_star_can_noise.fits"), LensingConfig::ns, LensingConfig::ns);
        std::vector<StarRow> star_para;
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

            std::vector<float> source, noise;
            while (fin >> xp >> yp >> total_area >> half_light_area >> sig >> total_flux >> half_light_flux >> peak >> rf) {
                if (half_light_area <= 0) continue;
                double snr = half_light_flux / std::sqrt(static_cast<double>(half_light_area));
                if (!std::isfinite(snr) || snr < LensingConfig::SNR_PSF * 0.5) continue;

                int flag = 0;
                source.assign(LensingConfig::nsns, 0.0f);
                noise.assign(LensingConfig::nsns, 0.0f);
                int imax = 0, jmax = 0;
                extractSourceAndNoise(
                    flag, source, noise, nx, ny, array, weight, sigmap, xp, yp, sig,
                    imax, jmax, peak, half_light_flux, half_light_area,
                    {ImageProcessing::SourceAnchor::BlindPeak});
                if (flag < 0) continue;

                if (half_light_area <= 0) continue;
                snr = half_light_flux / std::sqrt(static_cast<double>(half_light_area));
                if (!std::isfinite(snr) || snr < LensingConfig::SNR_PSF) continue;

                stars.append(source);
                starNoise.append(noise);
                star_para.push_back({static_cast<float>(star_para.size() + 1), static_cast<float>(xp),
                                     static_cast<float>(yp), static_cast<float>(snr)});
            }
        }

        nstar = static_cast<int>(star_para.size());
        writeStarRows(dirOutput, prefix, star_para);
        stars.finish(nstar);
        starNoise.finish(nstar);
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
//         on that flattened image and preserve masks as sentinels in its central 64 pixels.
// ==========================================
bool makeStamp(int nx, int ny, const std::vector<float>& image, const std::vector<int>& weight,
               const Target& target, std::vector<float>& stamp,
               ImageProcessing::StampPlane& plane, int& nfill) {
    constexpr int ns = LensingConfig::ns, nl = LensingConfig::nl;
    constexpr int innerOrigin = (outerSide - nl) / 2;
    constexpr int offset = (nl - ns) / 2;
    static_assert(ns <= nl && nl <= innerSide && innerSide < outerSide);
    nfill = 0;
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
    for (int y = 0; y < ns; ++y) {
        for (int x = 0; x < ns; ++x) {
            const int local = (y + offset) * nl + x + offset;
            if (local_weight[local] == 0) {
                stamp[y * ns + x] = maskedPixelValue;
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

        for (std::size_t i = 0; i < targets.size(); ++i) {
            const auto& target = targets[i];
            std::vector<float> stamp(LensingConfig::nsns, std::numeric_limits<float>::quiet_NaN());
            ImageProcessing::StampPlane plane;
            int nfill = 0;
            int valid = makeStamp(nx, ny, image, weight, target, stamp, plane, nfill);
            long axes[2]{LensingConfig::ns, LensingConfig::ns};
            fits_create_img(output, FLOAT_IMG, 2, axes, &status);
            fits_write_img(output, TFLOAT, 1, stamp.size(), stamp.data(), &status);
            fits_write_key(output, TINT, "PFKVALID", &valid, "1 = valid photometry stamp", &status);
            fits_write_key(output, TINT, "NFILL", &nfill, "masked pixels in the 64x64 crop", &status);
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
