#include "process_main/ShearMeasurement.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/MPIFailure.hpp"
#include "process_main/OutputFile.hpp"
#include "general/OutputLayout.hpp"
#include "general/NumericRow.hpp"
#include <array>
#include <limits>
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Universalblock.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/Astrometry.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/PSFRecons.hpp"
#include "process_main/ExStar.hpp"
#include "process_main/ImageProcessing.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <iomanip>


namespace ShearMeasurement {

// ==========================================
// Function: Locate the first power sample at or below the Fourier cutoff
// Method: Cache the grid in increasing squared radius. The first qualifying
//         pixel gives the same minimum, including the no-crossing sentinel.
// ==========================================
static float windowRadius(int ns, const float* psf, float threshold) {
    struct GridPoint {
        float radius2;
        int index;
    };
    thread_local std::vector<GridPoint> grid;
    const auto pixels = static_cast<std::size_t>(ns) * ns;
    if (grid.size() != pixels) {
        grid.resize(pixels);
        for (int i = 0; i < ns; ++i) {
            const float kx = static_cast<float>(i - ns / 2);
            for (int j = 0; j < ns; ++j) {
                const float ky = static_cast<float>(j - ns / 2);
                grid[i * ns + j] = {kx * kx + ky * ky, i * ns + j};
            }
        }
        std::sort(grid.begin(), grid.end(), [](const GridPoint& a, const GridPoint& b) {
            return a.radius2 < b.radius2;
        });
    }
    for (const auto& point : grid) {
        if (!(psf[point.index] > threshold)) return std::sqrt(point.radius2);
    }
    return std::sqrt(1.0e10f);
}

// ==========================================
// Function: Return the window cutoff for a stored power map
// Method: Share the same grid search as the raw shear kernel.
// ==========================================
void getWindowMinK(int ns, const std::vector<float>& psf_model, float thresh, float& k_win) {
    k_win = windowRadius(ns, psf_model.data(), thresh);
}

// ==========================================
// Function: Compute the five Fourier_Quad shear estimators
// Method: Derive the PSF window from configured pi, deconvolve in Fourier
//         space below the low-k cutoff, and accumulate spin-2/spin-4 moments.
// ==========================================
void getShear(int n, const float* gal, const float* psf, float& g1, float& g2, float& de, float& h1, float& h2) {
    float peak = psf[0];
    for (int i = 0; i < n * n; ++i) {
        if (psf[i] > peak) {
            peak = psf[i];
        }
    }

    float thresh = std::exp(-1.0f) * peak;

    float area = 0.0f;
    for (int i = 0; i < n * n; ++i) {
        if (psf[i] >= thresh) {
            area += 1.0f;
        }
    }

    float ks = static_cast<float>(std::sqrt(area / LensingConfig::pi));
    float PSFr_ratio = 0.75f;
    float ks_2 = std::pow(ks * PSFr_ratio, -2.0f);

    thresh = peak * 1e-4f;
    const float r_win = windowRadius(n, psf, thresh);
    const int cc = n / 2;
    const int extent = static_cast<int>(r_win);
    const int first = std::max(0, cc - extent);
    const int last = std::min(n, cc + extent + 1);

    g1 = 0.0f;
    g2 = 0.0f;
    de = 0.0f;
    h1 = 0.0f;
    h2 = 0.0f;

    // Skip the exterior square while retaining the circular test, row order
    // and float operations for every contributing Fourier pixel.
    for (int r = first; r < last; ++r) {
        for (int c = first; c < last; ++c) {
            float kx = static_cast<float>(c - cc);
            float kx2 = kx * kx;
            float ky = static_cast<float>(r - cc);
            float ky2 = ky * ky;
            float k2 = kx2 + ky2;
            float k = std::sqrt(k2);
            if (k < r_win) {
                int idx = r * n + c;
                float ff = k2 * ks_2;
                float temp = std::exp(-ff) / psf[idx];
                float temp1 = temp * gal[idx];

                g1 -= temp1 * (kx2 - ky2);
                g2 -= temp1 * 2.0f * kx * ky;
                de += temp1 * k2 * (2.0f - ff);
                h1 += temp1 * ks_2 * (k2 * k2 - 8.0f * kx2 * ky2);
                h2 += temp1 * ks_2 * 4.0f * kx * ky * (kx2 - ky2);
            }
        }
    }
}

// ==========================================
// Function: Convert the PSF Fourier-power area to FWHM
// Method: Measure the one-over-e area and use the configured pixel scale for
//         the final arcsecond conversion.
// ==========================================
void getPSFArea(const float* model, float& FWHM) {
    int ns = LensingConfig::ns;
    float model_center = model[(ns / 2) * ns + (ns / 2)];
    float thresh = std::exp(-1.0f) * model_center;

    float area = -1e-5f;
    for (int i = 0; i < ns * ns; ++i) {
        if (model[i] >= thresh) {
            area += 1.0f;
        }
    }
    if (area <= 0.0f) {
        FWHM = -1.0f;
        return;
    }
    float r = std::sqrt(area / LensingConfig::pi);
    float beta = ns / (2.0f * LensingConfig::pi) / r;
    FWHM = beta * 2.0f * std::sqrt(2.0f * std::log(2.0f))
         * static_cast<float>(RuntimeConfigStore::get().lensing.pixel_size);
}

// ==========================================
// Function: Read the fitted polynomial with a complete quality calibration
// Method: Parse its header separately so a missing mean or deviation cannot
//         consume the first two coefficients as metadata.
// ==========================================
static bool readPolynomialFit(const std::string& file, int& stars,
                              float& mean, float& deviation, std::vector<double>& coefficients) {
    constexpr int ns = LensingConfig::ns;
    constexpr int npl = LensingConfig::npl;
    std::ifstream input(file);
    std::string line;
    if (!std::getline(input, line)) MPIFailure::abortWorld("read PSF coefficient header", file);
    int status = 0;
    std::istringstream header(line);
    if (!(header >> stars >> status)) MPIFailure::abortWorld("parse PSF fit status", file);
    if (status == -1) return false;
    if (status != 1 || stars <= 0 || !(header >> mean >> deviation)
        || !std::isfinite(mean) || !std::isfinite(deviation) || mean < 0 || deviation < 0) {
        MPIFailure::abortWorld("read polynomial quality calibration (rerun Stage 5)", file);
    }
    coefficients.resize(ns * ns * (npl + 1));
    std::vector<double> row;
    for (int i = 0; i < ns; ++i) {
        for (int j = 0; j < ns; ++j) {
            if (!std::getline(input, line)) MPIFailure::abortWorld("read PSF coefficients", file);
            if (!NumericRow::tryDecimal(line, npl + 1, row)) {
                std::istringstream fallback(line);
                row.resize(npl + 1);
                for (double& value : row) {
                    if (!(fallback >> value) || !std::isfinite(value)) {
                        MPIFailure::abortWorld("parse PSF coefficients", file);
                    }
                }
            }
            std::copy(row.begin(), row.end(), coefficients.begin() + (j * ns + i) * (npl + 1));
        }
    }
    return true;
}

// ==========================================
// Function: Measure the polynomial departure in fitted-star standard deviations
// Method: Use the Stage 5 constant reference. A degenerate distribution
//         supports only its exact common value. All other rows fail validation.
// ==========================================
static float polynomialScore(const std::vector<float>& model, const std::vector<float>& reference,
                              float mean, float deviation) {
    float distance = 0.0f;
    ExStar::anaChi2Simple(LensingConfig::ns, model.data(), reference.data(), distance);
    if (deviation > 0.0f) return (distance - mean) / deviation;
    return distance == mean ? 0.0f : std::numeric_limits<float>::quiet_NaN();
}

// ==========================================
// Function: Measure shear for every source in one exposure.
// Method: Apply the shared norm gate, evaluate the PSF and Fourier_Quad
//         estimators, and write the 24 source fields through WCS parity.
// ==========================================
void expoShear(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int chipnx, int chipny) {
    int ns = LensingConfig::ns;
    int npl = LensingConfig::npl;
    const LensingRuntimeConfig& lensing =
        RuntimeConfigStore::get().lensing;

    int proc_error = 0;
    int nstar = 0;
    float poly_ave = 0.0f;
    float poly_std = 0.0f;

    std::string prefix_expo = UniversalUtils::getPrefixExpo(imageFiles[0]);
    std::string headname = dirOutput + "/astrometry/Head/" + prefix_expo + ".head";

    std::vector<double> local_coe;
    std::vector<float> psf_model, reference;

    if (lensing.ext_psf == 1) {
        std::string filename = lensing.psf_path + "/PSF.fits";
        int nx = 0, ny = 0;
        std::vector<float> ePSF;
        if (!FitsIO::readImage(filename, nx, ny, ePSF)) {
            MPIFailure::abortWorld("read external PSF", filename);
        }
        if (nx != ns || ny != ns) {
            MPIFailure::abortWorld("validate external PSF shape",
                filename + " expected=" + std::to_string(ns) + "x" + std::to_string(ns)
                    + " actual=" + std::to_string(nx) + "x" + std::to_string(ny));
        }
        double center_power = 0.0;
        ImageProcessing::getPower(ns, ns, ePSF, psf_model, 0, center_power);
        if (!(center_power > 0) || !std::all_of(psf_model.begin(), psf_model.end(),
                [](float value) { return std::isfinite(value); })) {
            MPIFailure::abortWorld("validate finite external PSF with nonzero flux", filename);
        }
    }

    float res_factor = 1.0f;
    if (lensing.psf_ms == 1 && lensing.psf_type == 1 && lensing.ext_psf == 0) {
        std::string filename = dirOutput + "/stamps/dat_Rescale/" + prefix_expo + "_factor.dat";
        std::ifstream fin(filename);
        if (!(fin >> res_factor) || !std::isfinite(res_factor) || res_factor < 0.0f) {
            MPIFailure::abortWorld("read PSF rescale factor", filename);
        }
    }

    for (int ichip = 0; ichip < nchip; ++ichip) {
        const Universalblock::NormStatus normStatus =
            Universalblock::checkNorm(imageFiles[ichip], dirOutput);
        if (normStatus == Universalblock::NormStatus::Invalid) {
            continue;
        }
        if (normStatus != Universalblock::NormStatus::Valid) {
            MPIFailure::abortWorld(
                "check Stage 1 norm before shear measurement",
                Universalblock::normErrorDetail(
                    normStatus, imageFiles[ichip], dirOutput));
        }

        proc_error = 0;
        const std::string PREFIX = UniversalUtils::getPrefix(imageFiles[ichip]);
        const int ccdnum = UniversalUtils::getChipId(imageFiles[ichip]);
        int nx = 0, ny = 0;
        std::vector<float> psfmap;

        if (lensing.ext_psf == 0) {
            const std::string filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_PsfFit", PREFIX, "_PSF_coe_local.dat");
            proc_error = !readPolynomialFit(filename, nstar, poly_ave, poly_std, local_coe);
        }

        if (lensing.ext_psf == 0 && lensing.psf_type == 2 && !proc_error) {
            std::string filename = OutputLayout::chipPath(
                dirOutput, "stamps/fits_PsfLocal", PREFIX, "_PSF_local.fits");
            if (FitsIO::readImage(filename, nx, ny, psfmap)) {
                const int step_psf = LensingConfig::step_psf;
                if (nx < step_psf || ny < step_psf) {
                    proc_error = 1;
                } else {
                    const float map_stars = psfmap[(step_psf - 2) * nx + (step_psf - 2)];
                    const float validity_marker =
                        psfmap[(step_psf - 1) * nx + (step_psf - 1)];
                    if (validity_marker != 1.0f || map_stars != static_cast<float>(nstar)) {
                        MPIFailure::abortWorld("match hybrid PSF map to fitted star count", filename);
                    } else if (nx != chipnx || ny != chipny) {
                        std::cerr << "Error / successful local PSF geometry "
                                  << nx << "x" << ny << " does not match runtime CCD "
                                  << chipnx << "x" << chipny << ": " << filename
                                  << std::endl;
                        proc_error = 1;
                    }
                }
            } else {
                MPIFailure::abortWorld("read local PSF image", filename);
            }
        }

        std::string out_filename = OutputLayout::chipPath(
            dirOutput, "stamps/dat_Shear", PREFIX, "_shear.dat");
        MainIO::OutputFile fout10;

        auto write_empty_output = [&]() {
            fout10.open(out_filename);
            fout10 << std::setprecision(10);
            fout10 << "poly_chi2 xc yc sigma nstar imax jmax "
                   << "half_light_flux half_light_area flag psf_FWHM SNR_F "
                   << "ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity\n";
            fout10.close();
        };

        if (proc_error == 1) {
            write_empty_output();
            continue;
        }

        double cRPIX[2] = {0.0, 0.0};
        double cD[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
        double cRVAL[2] = {0.0, 0.0};
        double PU[2][LensingConfig::npd] = {{0.0}, {0.0}};

        const auto wcs = Astrometry::readAstrometryPara(
            headname, ccdnum, cRPIX, cD, cRVAL, PU, LensingConfig::npd);
        if (wcs == Astrometry::HeaderStatus::Unavailable) {
            MPIFailure::abortWorld("read Stage 2 solution for shear", headname + " chip=" + PREFIX);
        }
        if (wcs == Astrometry::HeaderStatus::Rejected) {
            write_empty_output();
            continue;
        }

        int ngal = 0;
        std::string info_filename = OutputLayout::chipPath(
            dirOutput, "stamps/dat_SrcInfo", PREFIX, "_source_info.dat");
        std::ifstream fin(info_filename);
        if (!fin.is_open()) {
            MPIFailure::abortWorld("read Stage 6 source info", info_filename);
        }

        std::string header;
        if (!std::getline(fin, header)) {
            MPIFailure::abortWorld("read Stage 6 source header", info_filename);
        }

        using ShearRow = std::array<float, LensingConfig::shear_cat_ncols>;
        std::vector<ShearRow> gal_para;
        std::vector<float> row;
        std::string line;
        constexpr int columns = LensingConfig::iSNR_F + 1;
        while (std::getline(fin, line)) {
            if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
            if (!NumericRow::tryDecimal(line, columns, row)) {
                std::istringstream fallback(line);
                row.resize(columns);
                for (float& value : row) {
                    if (!(fallback >> value)) {
                        MPIFailure::abortWorld("parse Stage 6 source row",
                            info_filename + " row=" + std::to_string(gal_para.size() + 1));
                    }
                }
            }
            gal_para.emplace_back();
            std::copy(row.begin(), row.end(), gal_para.back().begin());
        }
        if (fin.bad() || gal_para.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            MPIFailure::abortWorld("read Stage 6 source table", info_filename);
        }
        fin.close();

        ngal = static_cast<int>(gal_para.size());
        if (ngal == 0) {
            write_empty_output();
            continue;
        }

        FitsIO::StampCubeReader powers;
        std::string power_fits = OutputLayout::chipPath(
            dirOutput, "stamps/fits_SrcP", PREFIX, "_source_p.fits");
        FitsIO::StampCubeShape powerShape;
        if (!powers.open(power_fits, powerShape)
            || !powerShape.matches(ns, ns, ngal)) {
            MPIFailure::abortWorld(
                "read Stage 6 source-power cube with expected shape",
                power_fits);
        }

        fout10.open(out_filename);
        fout10 << std::setprecision(10);
        fout10 << "poly_chi2 xc yc sigma nstar imax jmax "
               << "half_light_flux half_light_area flag psf_FWHM SNR_F "
               << "ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity\n";

        std::vector<float> gal_p(ns * ns);
        for (int i = 0; i < ngal; ++i) {
            bool bad_source = gal_para[i][0] < -99990.0f;

            if (!bad_source) {
                if (!powers.read(i, 1, gal_p)) {
                    MPIFailure::abortWorld("read source-power stamp", power_fits);
                }

                double x = gal_para[i][1];
                double y = gal_para[i][2];

                // A fixed external PSF has no fitted-star distribution. Keep
                // nstar=0 and report a neutral polynomial diagnostic.
                gal_para[i][0] = 0.0f;
                if (lensing.ext_psf == 0) {
                    const bool hybrid = lensing.psf_type == 2;
                    const double xx = hybrid ? x : 2.0 * (x / static_cast<double>(chipnx)) - 1.0;
                    const double yy = hybrid ? y : 2.0 * (y / static_cast<double>(chipny)) - 1.0;
                    PSFModel::getPSFModel(ns, npl, local_coe, xx, yy, psf_model, reference);
                    gal_para[i][0] = polynomialScore(psf_model, reference, poly_ave, poly_std);
                    if (hybrid) {
                        double dstar = 0.0;
                        PSFModel::getPSFModelVeryLocal(psfmap, x, y, psf_model, dstar, chipnx);
                    } else if (lensing.psf_ms == 1) {
                        PSFRecons::addPcaResidual(ccdnum, x, y, res_factor, psf_model, reference);
                    }
                }
                bad_source = !std::isfinite(psf_model[0]) || !std::isfinite(gal_para[i][0]);
                if (!bad_source) {
                    float psf_FWHM = 0.0f;
                    getPSFArea(psf_model.data(), psf_FWHM);

                    gal_para[i][LensingConfig::iPSF] = psf_FWHM;
                    gal_para[i][LensingConfig::istar] = static_cast<float>(nstar);

                    double ra = 0.0, dec = 0.0;
                    Astrometry::coordinateTransferPU(
                        ra, dec, x, y, 1, cRPIX, cD, cRVAL, PU,
                        LensingConfig::npd);
                    gal_para[i][LensingConfig::ira] = static_cast<float>(ra);
                    gal_para[i][LensingConfig::idec] = static_cast<float>(dec);

                    double gf1 = 0.0, gf2 = 0.0, cos2 = 0.0, sin2 = 0.0;
                    int parity = 0;
                    Astrometry::fieldDistortionPU(
                        x, y, LensingConfig::npd, PU, cD, cRPIX,
                        gf1, gf2, cos2, sin2, parity);

                    gal_para[i][LensingConfig::igf1] = static_cast<float>(gf1);
                    gal_para[i][LensingConfig::igf2] = static_cast<float>(gf2);

                    float g1 = 0.0f, g2 = 0.0f, de = 0.0f;
                    float h1 = 0.0f, h2 = 0.0f;
                    getShear(
                        ns, gal_p.data(), psf_model.data(),
                        g1, g2, de, h1, h2);

                    gal_para[i][LensingConfig::ig1] =
                        static_cast<float>(g1 * cos2 + g2 * sin2);
                    gal_para[i][LensingConfig::ig2] =
                        static_cast<float>(g2 * cos2 - g1 * sin2);
                    gal_para[i][LensingConfig::ide] = de;

                    double cos4 = cos2 * cos2 - sin2 * sin2;
                    double sin4 = 2.0 * sin2 * cos2;
                    gal_para[i][LensingConfig::ih1] =
                        static_cast<float>(h1 * cos4 + h2 * sin4);
                    gal_para[i][LensingConfig::ih2] =
                        static_cast<float>(h2 * cos4 - h1 * sin4);

                    if (parity == -1) {
                        gal_para[i][LensingConfig::ig2] =
                            -gal_para[i][LensingConfig::ig2];
                        gal_para[i][LensingConfig::ih2] =
                            -gal_para[i][LensingConfig::ih2];
                    }
                    gal_para[i][LensingConfig::icos2] = static_cast<float>(cos2);
                    gal_para[i][LensingConfig::isin2] = static_cast<float>(sin2);
                    gal_para[i][LensingConfig::iparity] = static_cast<float>(parity);

                    for (int j = 0; j < LensingConfig::shear_cat_ncols; ++j) {
                        if (!std::isfinite(gal_para[i][j])) {
                            bad_source = true;
                            break;
                        }
                    }
                }
            }

            for (int j = 0; j < LensingConfig::shear_cat_ncols; ++j) {
                if (bad_source) {
                    fout10 << -99999.0f;
                } else {
                    fout10 << gal_para[i][j];
                }
                fout10 << (j + 1 == LensingConfig::shear_cat_ncols ? "" : " ");
            }
            fout10 << "\n";
        }
        if (!powers.close()) MPIFailure::abortWorld("close source-power cube", power_fits);
        fout10.close();
    }
}

void procShear(int iexpo) {
    if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
        std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
        return;
    }
    std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
    std::vector<std::string> image_files;
    std::string dir_output;
    UniversalUtils::getImageList(expo_file_path, image_files, dir_output);

    const LensingRuntimeConfig& lensing =
        RuntimeConfigStore::get().lensing;
    expoShear(
        static_cast<int>(image_files.size()), image_files, dir_output,
        lensing.chipnx, lensing.chipny);
}

} // namespace ShearMeasurement
