#include "process_main/ShearMeasurement.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/MPIFailure.hpp"
#include "process_main/OutputFile.hpp"
#include "general/OutputLayout.hpp"
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Universalblock.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/Astrometry.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/PSFRecons.hpp"
#include "process_main/PointSourceStatistics.hpp"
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

void getWindowMinK(int ns, const std::vector<float>& psf_model, float thresh, float& k_win) {
    int c_pix = ns / 2;
    float k_min = 1e10f;
    for (int i = 0; i < ns; ++i) {
        float kx = static_cast<float>(i - c_pix);
        for (int j = 0; j < ns; ++j) {
            float ky = static_cast<float>(j - c_pix);
            if (psf_model[i * ns + j] > thresh) continue;
            float temp = kx * kx + ky * ky;
            if (temp < k_min) {
                k_min = temp;
            }
        }
    }
    if (k_min > 0.0f) {
        k_win = std::sqrt(k_min);
    } else {
        k_win = 0.0f;
    }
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
    float r_win = 0.0f;

    std::vector<float> psf_vec(psf, psf + n * n);
    getWindowMinK(n, psf_vec, thresh, r_win);

    int cc = n / 2;

    g1 = 0.0f;
    g2 = 0.0f;
    de = 0.0f;
    h1 = 0.0f;
    h2 = 0.0f;

    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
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
// Function: Measure shear for every source in one exposure.
// Method: Apply the shared norm gate before chip products, then mirror the F77 PSF evaluation,
//         Fourier_Quad estimator, and catalog write for valid chips.
// ==========================================
void expoShear(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int chipnx, int chipny) {
    int ns = LensingConfig::ns;
    int npl = LensingConfig::npl;
    const LensingRuntimeConfig& lensing =
        RuntimeConfigStore::get().lensing;

    int proc_error = 0;
    int nstar = 0;
    int status = 0;
    float poly_ave = 0.0f;
    float poly_std = 0.0f;

    std::string prefix_expo = UniversalUtils::getPrefixExpo(imageFiles[0]);
    std::string headname = dirOutput + "/astrometry/Head/" + prefix_expo + ".head";

    std::vector<double> local_coe(ns * ns * (npl + 1), 0.0);

    if (lensing.ext_psf == 1) {
        std::string filename = lensing.psf_path + "/PSF.fits";
        int nx = 0, ny = 0;
        std::vector<float> ePSF;
        if (!FitsIO::readImage(filename, nx, ny, ePSF)) {
            MPIFailure::abortWorld("read external PSF", filename);
        }
        std::vector<float> ePSF_p(ns * ns);
        double dummy_pc = 0.0;
        ImageProcessing::getPower(ns, ns, ePSF, ePSF_p, 0, dummy_pc);
        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) {
                local_coe[(j * ns + i) * (npl + 1) + 0] = ePSF_p[j * ns + i];
            }
        }
    }

    float res_factor = 1.0f;
    if (lensing.psf_ms == 1) {
        std::string filename = dirOutput + "/stamps/dat_Rescale/" + prefix_expo + "_factor.dat";
        std::ifstream fin(filename);
        if (!fin.is_open()) {
            MPIFailure::abortWorld("read PSF rescale factor", filename);
        }
        fin >> res_factor;
        fin.close();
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

        if (lensing.ext_psf != 1 && lensing.psf_type == 1) {
            std::string filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_PsfFit", PREFIX, "_PSF_coe_local.dat");
            std::ifstream fin(filename);
            if (!fin.is_open()) {
                proc_error = 1;
            } else {
                if (fin >> nstar >> status >> poly_ave >> poly_std) {
                    if (status == -1) {
                        proc_error = 1;
                    } else {
                        for (int i = 0; i < ns; ++i) {
                            for (int j = 0; j < ns; ++j) {
                                for (int k = 0; k < npl + 1; ++k) {
                                    if (!(fin >> local_coe[(j * ns + i) * (npl + 1) + k])) {
                                        proc_error = 1;
                                        break;
                                    }
                                }
                                if (proc_error) break;
                            }
                            if (proc_error) break;
                        }
                    }
                } else {
                    proc_error = 1;
                }
                fin.close();
            }

        } else if (lensing.ext_psf != 1 && lensing.psf_type == 2) {
            std::string filename = OutputLayout::chipPath(
                dirOutput, "stamps/fits_PsfLocal", PREFIX, "_PSF_local.fits");
            if (FitsIO::readImage(filename, nx, ny, psfmap)) {
                const int step_psf = LensingConfig::step_psf;
                if (nx < step_psf || ny < step_psf) {
                    proc_error = 1;
                } else {
                    nstar = static_cast<int>(
                        psfmap[(step_psf - 2) * nx + (step_psf - 2)] + 0.5f);
                    const float validity_marker =
                        psfmap[(step_psf - 1) * nx + (step_psf - 1)];
                    if (validity_marker < -1.0f) {
                        proc_error = 1;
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
                   << "ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity "
                   << "gal_size_T psf_size_T delta_chi2 orth_ext\n";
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

        int astrometry_error = 0;
        Astrometry::readAstrometryPara(
            headname, ccdnum, cRPIX, cD, cRVAL, PU, LensingConfig::npd,
            astrometry_error);
        if (astrometry_error == 1) {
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
        std::getline(fin, header); // skip header line

        std::vector<std::vector<float>> gal_para;
        std::string line;
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            std::stringstream ss(line);
            std::vector<float> row(LensingConfig::shear_cat_ncols, 0.0f);
            bool success = true;
            for (int i = 0; i <= LensingConfig::iSNR_F; ++i) {
                if (!(ss >> row[i])) {
                    success = false;
                    break;
                }
            }
            if (success) {
                gal_para.push_back(row);
            }
        }
        fin.close();

        ngal = gal_para.size();
        if (ngal == 0) {
            write_empty_output();
            continue;
        }

        std::vector<float> gal_p_coll;
        std::string power_fits = OutputLayout::chipPath(
            dirOutput, "stamps/fits_SrcP", PREFIX, "_source_p.fits");
        FitsIO::StampCubeShape powerShape;
        if (!FitsIO::readStampCube(power_fits, powerShape, gal_p_coll)
            || !powerShape.matches(ns, ns, ngal)) {
            MPIFailure::abortWorld(
                "read Stage 6 source-power cube with expected shape",
                power_fits);
        }

        fout10.open(out_filename);
        fout10 << std::setprecision(10);
        fout10 << "poly_chi2 xc yc sigma nstar imax jmax "
               << "half_light_flux half_light_area flag psf_FWHM SNR_F "
               << "ra dec gf1 gf2 g1 g2 de h1 h2 cos2 sin2 parity "
               << "gal_size_T psf_size_T delta_chi2 orth_ext\n";

        std::vector<float> gal_p(ns * ns);
        std::vector<float> psf_model(ns * ns);
        std::vector<float> psf_model0(ns * ns);
        for (int i = 0; i < ngal; ++i) {
            bool bad_source = gal_para[i][0] < -99990.0f;

            if (!bad_source) {
                std::copy(
                    gal_p_coll.begin() + i * ns * ns,
                    gal_p_coll.begin() + (i + 1) * ns * ns,
                    gal_p.begin());

                double x = gal_para[i][1];
                double y = gal_para[i][2];

                std::fill(psf_model.begin(), psf_model.end(), 0.0f);
                std::fill(psf_model0.begin(), psf_model0.end(), 0.0f);
                if (lensing.ext_psf == 1) {
                    PSFModel::getPSFModel(
                        ns, npl, local_coe, x, y, psf_model, psf_model0);
                } else {
                    if (lensing.psf_type == 1) {
                        if (lensing.psf_ms == 1) {
                            PSFRecons::getPSFModelHierarchical(
                                ccdnum, x, y, res_factor, local_coe, psf_model);
                        } else if (lensing.psf_ms == 0) {
                            double xx = 2.0 * (x / static_cast<double>(chipnx)) - 1.0;
                            double yy = 2.0 * (y / static_cast<double>(chipny)) - 1.0;
                            PSFModel::getPSFModel(
                                ns, npl, local_coe, xx, yy, psf_model, psf_model0);
                        }
                    } else if (lensing.psf_type == 2) {
                        double dstar = 0.0;
                        PSFModel::getPSFModelVeryLocal(
                            psfmap, x, y, psf_model, dstar, chipnx);
                    }
                }

                if (std::isnan(psf_model[0])) {
                    bad_source = true;
                    std::cerr << "Error / proc_shear PSF model layer1 for chip "
                              << imageFiles[ichip] << std::endl;
                }

                if (!bad_source) {
                    gal_para[i][LensingConfig::igalsizeT] =
                        measurePowerCurvatureSize(
                            ns, gal_p, LensingConfig::size_fit_rmax);
                    gal_para[i][LensingConfig::ipsfsizeT] =
                        measurePowerCurvatureSize(
                            ns, psf_model, LensingConfig::size_fit_rmax);

                    const PointSourceStatisticsResult point_stats =
                        PointSourceStatistics::measure(ns, gal_p, psf_model);
                    gal_para[i][LensingConfig::idelta_chi2] =
                        point_stats.delta_chi2;
                    gal_para[i][LensingConfig::iorth_ext] = point_stats.orth_ext;

                    float poly_chi2 = 0.0f;
                    ExStar::anaChi2Simple(
                        ns, psf_model.data(), psf_model0.data(), poly_chi2);
                    // poly_chi2 = MINVAL(psf_model); // alternative

                    gal_para[i][0] = (poly_chi2 - poly_ave) / poly_std;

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
