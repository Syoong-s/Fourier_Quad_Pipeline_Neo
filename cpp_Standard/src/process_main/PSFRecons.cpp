#include "process_main/PSFRecons.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/PCAImageLayout.hpp"
#include "process_main/OutputFile.hpp"
#include "process_main/MPIFailure.hpp"
#include "general/OutputLayout.hpp"
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/UniversalUtils.hpp"
#include "general/MPIScheduler.hpp"
#include "general/NumericalRecipes.hpp"
#include "process_main/LinearSolve.hpp"
#include <Eigen/Dense>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <limits>


// Extern exposures defined in main

namespace PSFRecons {

    // ==========================================
    // Function: Validate one residual stamp
    // Method: Require a complete finite ns*ns sample before adding it to PCA statistics or projections.
    // ==========================================
    static bool isFiniteResidualSample(const std::vector<float>& residual,
                                       std::size_t offset, int pixel_count) {
        if (offset + static_cast<std::size_t>(pixel_count) > residual.size()) {
            return false;
        }
        for (int idx = 0; idx < pixel_count; ++idx) {
            if (!std::isfinite(residual[offset + idx])) {
                return false;
            }
        }
        return true;
    }

    // ==========================================
    // Function: Fit all PCA-mode coefficient surfaces for one CCD block
    // Method: Check the shared design rank once, invert the F77 single-precision normal matrix once, and reuse it for every active mode.
    // ==========================================
    static LinearSolve::SolveStatus fitPcaBlockCoefficients(
        const std::vector<float>& x, const std::vector<float>& y,
        const std::vector<int>& sample_indices, const std::vector<double>& projected_coefficients,
        int effective_pcs, int nc, std::vector<float>& fitted_coefficients,
        LinearSolve::SolveDiagnostics& diagnostics) {
        const int nsam = static_cast<int>(x.size());
        fitted_coefficients.assign(
            static_cast<size_t>(LensingConfig::n_pcs) * nc, 0.0f);
        diagnostics = {};
        diagnostics.rows = nsam;
        diagnostics.cols = nc;
        diagnostics.required_rank = nc;

        if (nsam < nc || nc <= 0 || y.size() != x.size() ||
            sample_indices.size() != x.size() || effective_pcs < 0 ||
            effective_pcs > LensingConfig::n_pcs) {
            diagnostics.rank = std::min(nsam, nc);
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        Eigen::MatrixXd design(nsam, nc);
        std::vector<float> basis(static_cast<size_t>(nsam) * nc, 0.0f);
        for (int sample = 0; sample < nsam; ++sample) {
            if (!std::isfinite(x[sample]) || !std::isfinite(y[sample])) {
                return LinearSolve::SolveStatus::FailedSolver;
            }
            for (int term = 0; term < nc; ++term) {
                double value = UniversalUtils::fitFunc2(x[sample], y[sample], term);
                if (!std::isfinite(value)) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                design(sample, term) = value;
                basis[static_cast<size_t>(sample) * nc + term] = static_cast<float>(value);
            }
        }

        LinearSolve::LeastSquaresQR rank_solver;
        LinearSolve::SolveStatus status = rank_solver.factorize(design, diagnostics);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        std::vector<float> normal(static_cast<size_t>(nc) * nc, 0.0f);
        for (int sample = 0; sample < nsam; ++sample) {
            const float* sample_basis = basis.data() + static_cast<size_t>(sample) * nc;
            for (int u = 0; u < nc; ++u) {
                for (int v = 0; v < nc; ++v) {
                    normal[static_cast<size_t>(u) * nc + v] += sample_basis[u] * sample_basis[v];
                }
            }
        }
        for (float value : normal) {
            if (!std::isfinite(value)) {
                return LinearSolve::SolveStatus::FailedSolver;
            }
        }

        std::vector<float> inverse;
        if (!UniversalUtils::invertMatrixF77(normal, nc, inverse, false)) {
            return LinearSolve::SolveStatus::FailedSolver;
        }
        for (float value : inverse) {
            if (!std::isfinite(value)) {
                return LinearSolve::SolveStatus::FailedSolver;
            }
        }

        for (int mode = 0; mode < effective_pcs; ++mode) {
            std::vector<float> rhs(nc, 0.0f);
            for (int sample = 0; sample < nsam; ++sample) {
                int source_index = sample_indices[sample];
                if (source_index < 0 ||
                    static_cast<size_t>(source_index) * LensingConfig::n_pcs + mode >=
                        projected_coefficients.size()) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                double coefficient = projected_coefficients[
                    static_cast<size_t>(source_index) * LensingConfig::n_pcs + mode];
                if (!std::isfinite(coefficient)) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                float coefficient_f = static_cast<float>(coefficient);
                if (!std::isfinite(coefficient_f)) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                const float* sample_basis = basis.data() + static_cast<size_t>(sample) * nc;
                for (int term = 0; term < nc; ++term) {
                    rhs[term] += coefficient_f * sample_basis[term];
                }
            }

            for (int output_term = 0; output_term < nc; ++output_term) {
                float value = 0.0f;
                for (int input_term = 0; input_term < nc; ++input_term) {
                    value += inverse[static_cast<size_t>(output_term) * nc + input_term] *
                             rhs[input_term];
                }
                if (!std::isfinite(value)) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                fitted_coefficients[static_cast<size_t>(mode) * nc + output_term] = value;
            }
        }
        return LinearSolve::SolveStatus::Normal;
    }

    // ==========================================
    // Structure: Locate residuals for one exposure across multiple detectors
    // Method: Keep the common directory and exposure prefix together.
    // ==========================================
    struct ResidualExposure {
        std::string root;
        std::string prefix;
    };

    // ==========================================
    // Function: Resolve exposure locations for one PCA worker
    // Method: Keep only the root and basename shared by all requested physical detectors.
    // ==========================================
    static std::vector<ResidualExposure> residualExposures(int count) {
        const auto& files = ProcessMain::state.exposure_files;
        if (count <= 0 || static_cast<std::size_t>(count) > files.size()) {
            MPIFailure::abortWorld("resolve PCA exposure list", "count=" + std::to_string(count));
        }
        std::vector<ResidualExposure> exposures(count);
        std::vector<std::string> images;
        for (int i = 0; i < count; ++i) {
            UniversalUtils::getImageList(files[i], images, exposures[i].root);
            exposures[i].prefix = UniversalUtils::getPrefixExpo(images.front());
        }
        return exposures;
    }

    // ==========================================
    // Function: Apply the identical residual selection to covariance and projection
    // Method: Stream the paired coordinate table and FITS cube in exposure order.
    //         A missing detector is normal. A published valid table needs every plane.
    // ==========================================
    template<class Visit>
    static std::size_t visitResiduals(int ccdnum, const std::vector<ResidualExposure>& exposures,
                                      Visit visit) {
        constexpr int side = LensingConfig::ns;
        constexpr int pixels = LensingConfig::nsns;
        std::size_t rejected = 0;
        std::vector<float> batch;
        for (const auto& exposure : exposures) {
            const auto prefix = exposure.prefix + "_" + std::to_string(ccdnum);
            const auto xy = OutputLayout::chipPath(
                exposure.root, "stamps/dat_StarXY", prefix, "_star_xy.dat");
            std::ifstream positions(xy);
            if (!positions.is_open()) continue;
            int count = 0, valid = 0;
            if (!(positions >> count >> valid) || count < 0) {
                MPIFailure::abortWorld("read PCA positions header", xy);
            }
            if (!count || valid < 0) continue;
            const auto filename = OutputLayout::chipPath(
                exposure.root, "stamps/fits_PsfResi", prefix, "_psf_p_resi.fits");
            FitsIO::StampCubeReader cube;
            FitsIO::StampCubeShape shape;
            if (!cube.open(filename, shape) || !shape.matches(side, side, count)) {
                MPIFailure::abortWorld("read PCA residual cube with expected shape", filename);
            }
            for (int first = 0; first < count;) {
                const int size = std::min(64, count - first);
                if (!cube.read(first, size, batch)) {
                    MPIFailure::abortWorld("read PCA residuals", filename);
                }
                for (int i = 0; i < size; ++i) {
                    double x = 0.0, y = 0.0;
                    if (!(positions >> x >> y)) {
                        MPIFailure::abortWorld("read PCA positions", xy + " row=" +
                                               std::to_string(first + i + 1));
                    }
                    const std::size_t offset = static_cast<std::size_t>(i) * pixels;
                    if (!std::isfinite(x) || !std::isfinite(y)
                        || !isFiniteResidualSample(batch, offset, pixels)) {
                        ++rejected;
                        continue;
                    }
                    if (x >= 0.0 && y >= 0.0) visit(x, y, batch.data() + offset);
                }
                first += size;
            }
            if (!cube.close()) MPIFailure::abortWorld("close PCA residuals", filename);
            positions >> std::ws;
            if (!positions.eof() || positions.bad()) {
                MPIFailure::abortWorld("verify PCA position count", xy);
            }
        }
        return rejected;
    }

    static void fitDetectorResiduals(int ccdnum, const std::vector<ResidualExposure>& exposures);

    // ==========================================
    // Function: Load the shared multi-scale model on every rank
    // Method: Resolve the same first-exposure output directory for Stage 5 and Stage 7 replay.
    // ==========================================
    void loadPcaModel() {
        std::vector<std::string> image_files;
        std::string dir_output;
        UniversalUtils::getImageList(ProcessMain::state.exposure_files.front(), image_files, dir_output);
        PSFModel::initAndLoadAllPSF(dir_output);
    }

    // ==========================================
    // Function: Run Stage-5 hierarchical PSF reconstruction
    // Method: Schedule physical CCDNUM values directly, load the shared PCA buffers,
    //         then distribute residual mapping over exposures.
    // ==========================================
    void chipPSFRecons(int nexpo) {
        const int max_chip_id = RuntimeConfigStore::get().lensing.nmax_chip;

        // Resolve paths once on each active worker. Idle ranks read no exposure lists here.
        std::vector<ResidualExposure> exposures;
        MPIScheduler::forcecov(
            LensingConfig::procs_pn,
            LensingConfig::work_pn,
            max_chip_id,
            [&exposures](int ccdnum, int nexpo_inner) {
                if (PSFModel::skipPcaDetector(ccdnum)) return;
                if (exposures.empty()) exposures = residualExposures(nexpo_inner);
                fitDetectorResiduals(ccdnum, exposures);
            },
            "fitting residual...",
            nexpo
        );

        exposures.clear();
        if (MPIScheduler::state.rank == 0) {
            std::cout << "PSF PCA fitting completed for all chips." << std::endl;
        }

        loadPcaModel();

        // Map modified residuals distributed across exposures
        MPIScheduler::distribute(
            nexpo,
            [](int iexpo) {
                plotResidualsV2(iexpo);
            },
            "Mapping Modified Residuals..."
        );
    }

    // ==========================================
    // Function: Fit residual PCA and its spatial coefficient surfaces for one CCD
    // Method: Construct canonical chip-local paths from physical CCDNUM, filter non-finite
    //         stars, and retain only positive PCA modes without Science-list lookups.
    // ==========================================
    void chipResPCAFit(int ccdnum, int nexpo) {
        if (!PSFModel::skipPcaDetector(ccdnum)) {
            fitDetectorResiduals(ccdnum, residualExposures(nexpo));
        }
    }

    // ==========================================
    // Function: Compute the multi-scale model for one detector
    // Method: Form the covariance in fixed blocks, release its inputs, then
    //         project each finite sample and fit the spatial surfaces.
    // ==========================================
    static void fitDetectorResiduals(int ccdnum, const std::vector<ResidualExposure>& exposures) {
        constexpr int nsns = LensingConfig::nsns;
        constexpr int block_size = 2000;
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;

        std::vector<double> block_dble, cov_arr;
        std::vector<double> mean_arr(nsns, 0.0);
        int buf_cnt = 0;
        int ntot = 0;

        // Unrepresented detectors also run this task. Allocate the covariance
        // only when there are enough samples to use it.
        const auto flushBlock = [&] {
            if (cov_arr.empty()) cov_arr.resize(static_cast<std::size_t>(nsns) * nsns);
            PCAImageLayout::accumulateBlock(buf_cnt, nsns, block_dble.data(),
                                            mean_arr.data(), cov_arr.data());
            buf_cnt = 0;
        };

        const auto removed_non_finite = visitResiduals(
            ccdnum, exposures, [&](double, double, const float* pixels) {
                if (ntot == std::numeric_limits<int>::max()) {
                    MPIFailure::abortWorld("count PCA residuals", "CCD=" + std::to_string(ccdnum));
                }
                ++ntot;
                if (block_dble.empty()) {
                    block_dble.reserve(static_cast<std::size_t>(block_size) * nsns);
                }
                const std::size_t offset = static_cast<std::size_t>(buf_cnt) * nsns;
                if (block_dble.size() < offset + nsns) block_dble.resize(offset + nsns);
                PCAImageLayout::copySampleRowMajor(pixels, nsns, block_dble.data() + offset);
                if (++buf_cnt == block_size) flushBlock();
            });

        if (ntot == 1) {
            // The fallback PCS file still records the single sample as its mean.
            for (int j = 0; j < nsns; ++j) mean_arr[j] += block_dble[j];
        } else if (buf_cnt > 0) {
            flushBlock();
        }
        std::vector<double>().swap(block_dble);

        std::cout << "CCDNUM " << ccdnum << " total stars: " << ntot << std::endl;

        std::ostringstream ss_ccd;
        ss_ccd << std::setfill('0') << std::setw(2) << ccdnum;
        std::string c_chip_2digit = ss_ccd.str();

        const auto& dirOutput = exposures.front().root;

        std::vector<double> components(static_cast<size_t>(nsns) * LensingConfig::n_pcs, 0.0);
        bool pca_failed = false;
        int effective_pcs = 0;

        if (ntot < 2) {
            pca_failed = true;
            components[0] = -1.0e30;
            LinearSolve::reportFailure(
                "PSFRecons::chipResPCAFit", LinearSolve::SolveStatus::FailedRankDeficient,
                "ccdnum=" + std::to_string(ccdnum) + " valid_samples=" + std::to_string(ntot) +
                    " required=2 removed_samples=" + std::to_string(removed_non_finite) +
                    " action=POLYNOMIAL_ONLY");
        } else {
            for (int j = 0; j < nsns; ++j) {
                mean_arr[j] /= static_cast<double>(ntot);
            }
            for (int j = 0; j < nsns; ++j) {
                for (int k = 0; k < nsns; ++k) {
                    cov_arr[static_cast<size_t>(j) * nsns + k] =
                        (cov_arr[static_cast<size_t>(j) * nsns + k]
                         - static_cast<double>(ntot) * mean_arr[j] * mean_arr[k])
                        / static_cast<double>(ntot - 1);
                }
            }

            for (int j = 0; j < nsns; ++j) {
                for (int k = j + 1; k < nsns; ++k) {
                    double symmetric_value = 0.5 * (
                        cov_arr[static_cast<size_t>(j) * nsns + k] +
                        cov_arr[static_cast<size_t>(k) * nsns + j]);
                    cov_arr[static_cast<size_t>(j) * nsns + k] = symmetric_value;
                    cov_arr[static_cast<size_t>(k) * nsns + j] = symmetric_value;
                }
            }

            using RowMajorMatrixXd = Eigen::Matrix<double, Eigen::Dynamic,
                                                   Eigen::Dynamic, Eigen::RowMajor>;
            const Eigen::Map<const RowMajorMatrixXd> cov_mat(
                cov_arr.data(), nsns, nsns);

            if (!cov_mat.allFinite()) {
                pca_failed = true;
                components[0] = -1.0e30;
                LinearSolve::reportFailure(
                    "PSFRecons::chipResPCAFit", LinearSolve::SolveStatus::FailedSolver,
                    "ccdnum=" + std::to_string(ccdnum) + " action=POLYNOMIAL_ONLY");
            } else {
                Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig_solver;
                eig_solver.compute(cov_mat, Eigen::ComputeEigenvectors);

                if (eig_solver.info() != Eigen::Success) {
                    pca_failed = true;
                    components[0] = -1.0e30;
                    LinearSolve::reportFailure(
                        "PSFRecons::chipResPCAFit", LinearSolve::SolveStatus::FailedSolver,
                        "ccdnum=" + std::to_string(ccdnum) + " action=POLYNOMIAL_ONLY");
                } else if (!eig_solver.eigenvalues().allFinite() ||
                           !eig_solver.eigenvectors().allFinite()) {
                    pca_failed = true;
                    components[0] = -1.0e30;
                    LinearSolve::reportFailure(
                        "PSFRecons::chipResPCAFit", LinearSolve::SolveStatus::FailedSolver,
                        "ccdnum=" + std::to_string(ccdnum) + " action=POLYNOMIAL_ONLY");
                } else {
                    const Eigen::VectorXd& eigenvalues = eig_solver.eigenvalues();
                    LinearSolve::EigenSpectrumDiagnostics spectrum_diagnostics;
                    LinearSolve::SolveStatus spectrum_status =
                        LinearSolve::analyzeCovarianceSpectrum(
                            eigenvalues, ntot, LensingConfig::n_pcs,
                            LensingConfig::pca_negative_eigenvalue_threshold,
                            spectrum_diagnostics);
                    if (spectrum_status != LinearSolve::SolveStatus::Normal) {
                        pca_failed = true;
                        components[0] = -1.0e30;
                        std::ostringstream context;
                        context << std::scientific << std::setprecision(17)
                                << "ccdnum=" << ccdnum
                                << " lambda_min=" << spectrum_diagnostics.lambda_min
                                << " threshold=" << LensingConfig::pca_negative_eigenvalue_threshold
                                << " action=POLYNOMIAL_ONLY";
                        LinearSolve::reportFailure(
                            "PSFRecons::chipResPCAFit",
                            spectrum_status,
                            context.str());
                    } else {
                        effective_pcs = spectrum_diagnostics.effective_modes;

                        // Eigen returns ascending eigenpairs. Retain only the numerically positive top subspace.
                        const Eigen::MatrixXd& eigvec = eig_solver.eigenvectors();
                        for (int j = 0; j < effective_pcs; ++j) {
                            const int eig_col = nsns - 1 - j;
                            for (int k = 0; k < nsns; ++k) {
                                components[static_cast<size_t>(k) * LensingConfig::n_pcs + j] =
                                    eigvec(k, eig_col);
                            }
                        }
                    }
                }
            }
        }

        std::vector<double>().swap(cov_arr);

        // Write PCA results to disk
        std::string filename_pcs = dirOutput + "/stamps/dat_Pcs/pcs_ccd" + c_chip_2digit + ".dat";
        MainIO::OutputFile pcs_file(filename_pcs);
        pcs_file << std::scientific << std::setprecision(17);
        // With no samples, every row after the failure marker is identical.
        std::string emptyRow;
        if (ntot == 0) {
            std::ostringstream row;
            row << std::scientific << std::setprecision(17);
            for (int j = 0; j < LensingConfig::n_pcs; ++j) row << 0.0 << ' ';
            row << 0.0 << '\n';
            emptyRow = row.str();
        }
        for (int k = 0; k < nsns; ++k) {
            if (ntot == 0 && k > 0) {
                pcs_file << emptyRow;
                continue;
            }
            for (int j = 0; j < LensingConfig::n_pcs; ++j) {
                pcs_file << components[static_cast<size_t>(k) * LensingConfig::n_pcs + j] << ' ';
            }
            pcs_file << mean_arr[k] << '\n';
        }
        pcs_file.close();
        std::cout << "PCA finished CCDNUM " << ccdnum << std::endl;

        // 2. Project PCA coefficients
        std::vector<double> coeff(static_cast<size_t>(ntot) * LensingConfig::n_pcs, 0.0);
        std::vector<double> xc(ntot, 0.0);
        std::vector<double> yc(ntot, 0.0);

        if (!pca_failed) {
            int current = 0;
            std::vector<double> centered(nsns);
            visitResiduals(ccdnum, exposures, [&](double x, double y, const float* pixels) {
                if (current >= ntot) {
                    MPIFailure::abortWorld("verify PCA sample count", "CCD=" + std::to_string(ccdnum));
                }
                xc[current] = x;
                yc[current] = y;
                PCAImageLayout::centerSampleRowMajor(pixels, mean_arr.data(), nsns, centered.data());
                double* output = coeff.data() + static_cast<std::size_t>(current) * LensingConfig::n_pcs;
                for (int idx = 0; idx < nsns; ++idx) {
                    const double* modes = components.data() +
                        static_cast<std::size_t>(idx) * LensingConfig::n_pcs;
                    for (int j = 0; j < effective_pcs; ++j) output[j] += centered[idx] * modes[j];
                }
                ++current;
            });
            if (current != ntot) {
                MPIFailure::abortWorld("verify PCA sample count", "CCD=" + std::to_string(ccdnum));
            }
        }

        // 3. Fit PCA coefficients as functions of position
        double nxc = static_cast<double>(lensing.chipnx) / LensingConfig::nblocks;
        double nyc = static_cast<double>(lensing.chipny) / LensingConfig::nblocks;

        for (int j = 1; j <= LensingConfig::nblocks; ++j) {
            double lxd = (j - 1.0) * nxc;
            double uxd = j * nxc;
            for (int k = 1; k <= LensingConfig::nblocks; ++k) {
                double lyd = (k - 1.0) * nyc;
                double uyd = k * nyc;

                int fit_num = 0;
                std::vector<int> idx_list;
                std::vector<float> xfit, yfit;

                if (!pca_failed) {
                    for (int ibstar = 0; ibstar < ntot; ++ibstar) {
                        if (xc[ibstar] < lxd || xc[ibstar] > uxd) continue;
                        if (yc[ibstar] < lyd || yc[ibstar] > uyd) continue;
                        fit_num++;
                        idx_list.push_back(ibstar);
                        xfit.push_back(static_cast<float>(2.0 * (xc[ibstar] - lxd) / (uxd - lxd) - 1.0));
                        yfit.push_back(static_cast<float>(2.0 * (yc[ibstar] - lyd) / (uyd - lyd) - 1.0));
                    }
                }

                std::string filename_coeff = dirOutput + "/stamps/dat_Pcs/coeff_ccd" + c_chip_2digit + "_" + PSFModel::pcaBlockSuffix(j, k) + ".dat";
                MainIO::OutputFile coeff_file(filename_coeff);

                if (pca_failed || fit_num <= (LensingConfig::npp6th + 10)) {
                    if (!pca_failed) {
                        LinearSolve::reportFailure(
                            "PSFRecons::interpolate_6th",
                            LinearSolve::SolveStatus::FailedRankDeficient,
                            "ccdnum=" + std::to_string(ccdnum) +
                                " block=" + std::to_string(j) + std::to_string(k) +
                                " valid_samples=" + std::to_string(fit_num) +
                                " required=" + std::to_string(LensingConfig::npp6th + 11) +
                                " action=POLYNOMIAL_ONLY");
                    }
                    for (int i = 0; i < LensingConfig::npp6th; ++i) {
                        coeff_file << std::scientific << std::setprecision(10)
                                   << -1.0e30f << (i == LensingConfig::npp6th - 1 ? "" : " ");
                    }
                    coeff_file << "\n";
                    coeff_file.close();
                    continue;
                }

                std::vector<float> block_coefficients;
                LinearSolve::SolveDiagnostics fit_diagnostics;
                LinearSolve::SolveStatus fit_status = fitPcaBlockCoefficients(
                    xfit, yfit, idx_list, coeff, effective_pcs,
                    LensingConfig::npp6th, block_coefficients, fit_diagnostics);
                if (fit_status != LinearSolve::SolveStatus::Normal) {
                    LinearSolve::reportFailure(
                        "PSFRecons::interpolate_6th", fit_status,
                        "ccdnum=" + std::to_string(ccdnum) +
                            " block=" + std::to_string(j) + std::to_string(k) +
                            " " + LinearSolve::diagnosticsContext(fit_diagnostics) +
                            " action=POLYNOMIAL_ONLY");
                    for (int i = 0; i < LensingConfig::npp6th; ++i) {
                        coeff_file << std::scientific << std::setprecision(10)
                                   << -1.0e30f
                                   << (i == LensingConfig::npp6th - 1 ? "" : " ");
                    }
                    coeff_file << "\n";
                    coeff_file.close();
                    continue;
                }

                for (int u = 0; u < LensingConfig::n_pcs; ++u) {
                    for (int i = 0; i < LensingConfig::npp6th; ++i) {
                        coeff_file << std::scientific << std::setprecision(10)
                                   << block_coefficients[
                                          static_cast<size_t>(u) * LensingConfig::npp6th + i]
                                   << (i == LensingConfig::npp6th - 1 ? "" : " ");
                    }
                    coeff_file << "\n";
                }
                coeff_file.close();
            }
        }
    }

    // ==========================================
    // Function: Fit one sixth-order PCA coefficient surface
    // Method: Reuse the checked block fitter while preserving the F77 single-precision normal-equation solution.
    // ==========================================
    LinearSolve::SolveStatus interpolate_6th(
        int nsam, const std::vector<float>& x, const std::vector<float>& y,
        const std::vector<float>& z, int nc, std::vector<float>& coef,
        LinearSolve::SolveDiagnostics* diagnostics) {
        coef.assign(nc, 0.0f);
        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        if (nsam < 0 || static_cast<int>(x.size()) < nsam ||
            static_cast<int>(y.size()) < nsam || static_cast<int>(z.size()) < nsam) {
            diag = {};
            diag.rows = nsam;
            diag.cols = nc;
            diag.rank = std::min(nsam, nc);
            diag.required_rank = nc;
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        std::vector<float> x_used(x.begin(), x.begin() + nsam);
        std::vector<float> y_used(y.begin(), y.begin() + nsam);
        std::vector<int> sample_indices(nsam, 0);
        std::vector<double> projected_coefficients(
            static_cast<size_t>(nsam) * LensingConfig::n_pcs, 0.0);
        for (int sample = 0; sample < nsam; ++sample) {
            sample_indices[sample] = sample;
            projected_coefficients[
                static_cast<size_t>(sample) * LensingConfig::n_pcs] = z[sample];
        }

        std::vector<float> all_coefficients;
        LinearSolve::SolveStatus status = fitPcaBlockCoefficients(
            x_used, y_used, sample_indices, projected_coefficients,
            1, nc, all_coefficients, diag);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }
        std::copy_n(all_coefficients.begin(), nc, coef.begin());
        return LinearSolve::SolveStatus::Normal;
    }

    // ==========================================
    // Function: Reconstruct and write exposure-wide PSF residual diagnostics
    // Method: Treat StarComp's first column as physical CCDNUM, resolve canonical chip-local
    //         model paths directly, and preserve invalid-chip fallback rows.
    // ==========================================
    void plotResidualsV2(int iexpo) {
        std::vector<std::string> image_files;
        std::string dir_output;
        UniversalUtils::getImageList(ProcessMain::state.exposure_files[iexpo - 1], image_files, dir_output);
        std::string prefix_e = UniversalUtils::getPrefixExpo(image_files[0]);

        float res_factor = 1.0f;
        std::string rescale_filename = dir_output + "/stamps/dat_Rescale/" + prefix_e + "_factor.dat";
        std::ifstream rescale_file(rescale_filename);
        if (rescale_file.is_open() && (rescale_file >> res_factor)) {
            rescale_file.close();
        } else {
            MPIFailure::abortWorld("read PSF rescale factor", rescale_filename);
        }

        std::string out_filename = dir_output + "/stamps/dat_StarCompV2/" + prefix_e + "_star_comp_expo_v2.dat";
        MainIO::OutputFile file11(out_filename);

        std::string in_filename = dir_output + "/stamps/dat_StarComp/" + prefix_e + "_star_comp_expo.dat";
        std::ifstream file10(in_filename);
        if (!file10.is_open()) {
            std::cerr << in_filename << " does not exist!!" << std::endl;
            return;
        }

        auto writeInvalidChip = [&](int ccdnum, int nstar, int valid) {
            file11 << ccdnum << " " << nstar << " " << valid << "\n";
            for (int chip_circle = 0; chip_circle < nstar; ++chip_circle) {
                double dummy = 0.0;
                for (int u = 0; u < 8; ++u) {
                    file10 >> dummy;
                }
                for (int u = 0; u < 8; ++u) {
                    file11 << -999.0 << (u == 7 ? "" : " ");
                }
                file11 << "\n";
            }
        };

        const int max_ccdnum = RuntimeConfigStore::get().lensing.nmax_chip;
        int ccdnum = 0, nstar = 0, valid = 0;
        while (file10 >> ccdnum >> nstar >> valid) {
            int proc_error = 0;

            if (ccdnum < 1 || ccdnum > max_ccdnum || nstar < 0) {
                MPIFailure::abortWorld(
                    "validate PSF residual CCDNUM",
                    in_filename + " ccdnum=" + std::to_string(ccdnum));
            }
            
            if (valid < 0) {
                writeInvalidChip(ccdnum, nstar, valid);
                continue;
            }

            const std::string prefix_c = prefix_e + "_" + std::to_string(ccdnum);
            std::string coe_filename = OutputLayout::chipPath(
                dir_output, "stamps/dat_PsfFit", prefix_c, "_PSF_coe_local.dat");
            std::ifstream file13(coe_filename);
            int nstar_coe = 0, status = 0;
            double poly_ave = 0.0;
            double poly_std = 0.0;
            int ns = LensingConfig::ns;
            int npl = LensingConfig::npl;
            std::vector<double> local_coe(static_cast<size_t>(ns) * ns * (npl + 1), 0.0);

            if (file13.is_open()) {
                if (file13 >> nstar_coe >> status >> poly_ave >> poly_std) {
                    if (status == -1 || nstar_coe != nstar
                        || !std::isfinite(poly_ave) || !std::isfinite(poly_std)) {
                        proc_error = 1;
                    } else {
                        for (int i = 0; i < ns; ++i) {
                            for (int j = 0; j < ns; ++j) {
                                for (int k = 0; k < npl + 1; ++k) {
                                    if (!(file13 >> local_coe[(j * ns + i) * (npl + 1) + k])) {
                                        proc_error = 1;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    proc_error = 1;
                }
                file13.close();
            } else {
                proc_error = 1;
            }

            if (proc_error == 1) {
                valid = -1;
                writeInvalidChip(ccdnum, nstar, valid);
                continue;
            }

            file11 << ccdnum << " " << nstar << " " << valid << "\n";

            for (int chip_circle = 0; chip_circle < nstar; ++chip_circle) {
                std::vector<double> psf_para(8);
                for (int u = 0; u < 8; ++u) {
                    if (!(file10 >> psf_para[u])) {
                        std::cerr << "Error in reading file: " << in_filename << std::endl;
                        return;
                    }
                }

                bool undefined_flag = false;
                for (int u = 0; u < 8; ++u) {
                    if (std::isnan(psf_para[u]) || std::isinf(psf_para[u])) {
                        undefined_flag = true;
                        break;
                    }
                }

                if (undefined_flag) {
                    for (int u = 0; u < 8; ++u) {
                        file11 << std::scientific << std::setprecision(17) << psf_para[u] << (u == 7 ? "" : " ");
                    }
                    file11 << "\n";
                } else {
                    double px = psf_para[0];
                    double py = psf_para[1];
                    std::vector<float> psf_model(ns * ns, 0.0f);
                    getPSFModelHierarchical(
                        ccdnum, px, py, res_factor, local_coe, psf_model);

                    if (std::isnan(psf_model[0])) {
                        file11 << -999.0 << " " << -999.0;
                        for (int u = 0; u < 6; ++u) {
                            file11 << " " << std::numeric_limits<float>::quiet_NaN();
                        }
                        file11 << "\n";
                    } else {
                        std::array<double, 2> ee = {0.0, 0.0};
                        double size = 0.0;
                        PSFModel::getPowerAll(ns, ns, psf_model, ee, size, 0.02f);
                        for (int u = 0; u < 5; ++u) {
                            file11 << std::scientific << std::setprecision(17) << psf_para[u] << " ";
                        }
                        file11 << std::scientific << std::setprecision(17) << size << " " << ee[0] << " " << ee[1] << "\n";
                    }
                }
            }
        }
        file10.close();
        file11.close();
    }

    // ==========================================
    // Function: Reconstruct the full model for the Stage 5 diagnostics
    // Method: Evaluate the base model and share the residual update with Stage 7.
    // ==========================================
    void getPSFModelHierarchical(int i_ccd, double x, double y, float refactor,
                                 const std::vector<double>& local_coe, std::vector<float>& psf_model) {
        const auto& lensing = RuntimeConfigStore::get().lensing;
        const double xx = 2.0 * (x / static_cast<double>(lensing.chipnx)) - 1.0;
        const double yy = 2.0 * (y / static_cast<double>(lensing.chipny)) - 1.0;
        std::vector<float> scratch;
        PSFModel::getPSFModel(LensingConfig::ns, LensingConfig::npl, local_coe,
                              xx, yy, psf_model, scratch);
        addPcaResidual(i_ccd, x, y, refactor, psf_model, scratch);
    }

    // ==========================================
    // Function: Apply a valid residual block to an evaluated polynomial
    // Method: Reuse the constant reference buffer after the quality check.
    //         An unsupported block leaves the polynomial unchanged.
    // ==========================================
    void addPcaResidual(int i_ccd, double x, double y, float refactor,
                        std::vector<float>& psf_model, std::vector<float>& scratch) {
        constexpr int ns = LensingConfig::ns;
        const auto& lensing = RuntimeConfigStore::get().lensing;
        if (!PSFModel::pca_cache.data_loaded) {
            MPIFailure::abortWorld(
                "reconstruct hierarchical PSF",
                "PCA data is not loaded for CCD " + std::to_string(i_ccd));
        }
        if (i_ccd <= 0 || i_ccd > lensing.nmax_chip) {
            MPIFailure::abortWorld(
                "reconstruct hierarchical PSF",
                "CCD " + std::to_string(i_ccd) +
                    " is outside configured nmax_chip=" +
                    std::to_string(lensing.nmax_chip));
        }

        if (psf_model.size() != static_cast<std::size_t>(ns * ns) || &scratch == &psf_model) {
            MPIFailure::abortWorld("reconstruct hierarchical PSF", "invalid polynomial buffers");
        }
        if (std::isnan(psf_model[0])) return;

        int bx = 0;
        int by = 0;
        double nxc = static_cast<double>(lensing.chipnx) / LensingConfig::nblocks;
        double nyc = static_cast<double>(lensing.chipny) / LensingConfig::nblocks;
        double x_norm = 0.0;
        double y_norm = 0.0;

        for (int j = 1; j <= LensingConfig::nblocks; ++j) {
            double lxd = (j - 1.0) * nxc;
            double uxd = j * nxc;
            for (int k = 1; k <= LensingConfig::nblocks; ++k) {
                double lyd = (k - 1.0) * nyc;
                double uyd = k * nyc;
                if (x < lxd || x > uxd) continue;
                if (y < lyd || y > uyd) continue;
                bx = j;
                by = k;
                x_norm = 2.0 * (x - lxd) / (uxd - lxd) - 1.0;
                y_norm = 2.0 * (y - lyd) / (uyd - lyd) - 1.0;
                break;
            }
            if (bx != 0) break;
        }

        if (bx == 0 || by == 0) {
            std::cerr << "Error: cannot find the block for source " << i_ccd << std::endl;
            return;
        }

        const int slot = PSFModel::pca_cache.detector_slots[i_ccd - 1];
        if (slot < 0 || !(refactor > 0.0f) || !std::isfinite(refactor)
            || PSFModel::pca_cache.components[PSFModel::getCompIndex(slot, 0, 0)] < -1.0e20) {
            return;
        }

        if (PSFModel::pca_cache.poly_coefs[PSFModel::getPolyIndex(slot, bx - 1, by - 1, 0, 0)] < -1.0e20f) {
            return;
        }
        std::array<double, LensingConfig::npp6th> vec_b;
        for (int j = 0; j < LensingConfig::npp6th; ++j) {
            vec_b[j] = UniversalUtils::fitFunc2(x_norm, y_norm, j);
        }
        std::array<float, LensingConfig::n_pcs> coeff_val;
        for (int u = 0; u < LensingConfig::n_pcs; ++u) {
            double val = 0.0;
            for (int j = 0; j < LensingConfig::npp6th; ++j) {
                val += PSFModel::pca_cache.poly_coefs[PSFModel::getPolyIndex(slot, bx - 1, by - 1, u, j)] * vec_b[j];
            }
            coeff_val[u] = static_cast<float>(val);
        }
        scratch.resize(ns * ns);
        PCAImageLayout::reconstructRowMajor(
            PSFModel::pca_cache.mean_psf.data()
                + PSFModel::getMeanIndex(slot, 0),
            PSFModel::pca_cache.components.data()
                + PSFModel::getCompIndex(slot, 0, 0),
            ns * ns, LensingConfig::n_pcs, coeff_val.data(),
            scratch.data());

        PSFModel::PSF_unscale(scratch, refactor);

        for (int idx = 0; idx < ns * ns; ++idx) {
            psf_model[idx] += scratch[idx];
        }
    }

    // ==========================================
    // Function: Fit normalized PSF coefficients and covariance with failure status
    // Method: Propagate the first non-finite, rank, or solver failure without emitting partial covariance output.
    // ==========================================
    LinearSolve::SolveStatus itpNormPSFCov(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, int nx, int ny, std::vector<double>& PSF_coe,
        std::vector<float>& sigmarr, std::vector<float>& comat,
        LinearSolve::SolveDiagnostics* diagnostics) {
        PSF_coe.assign(static_cast<size_t>(ns) * ns * (npp + 1), 0.0);
        sigmarr.assign(static_cast<size_t>(ns) * ns, 0.0f);
        comat.assign(static_cast<size_t>(npp) * npp, 0.0f);

        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        diag = {};
        if (nsam <= npp || ns <= 0 || npp <= 0 || nx <= 0 || ny <= 0 ||
            static_cast<int>(posi.size()) < nsam ||
            image.size() < static_cast<size_t>(nsam) * ns * ns) {
            diag.rows = nsam;
            diag.cols = npp;
            diag.rank = std::min(nsam, npp);
            diag.required_rank = npp;
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        std::vector<Point3D> points(nsam);

        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) {
                for (int k = 0; k < nsam; ++k) {
                    points[k].x = 2.0 * (posi[k][0] / static_cast<double>(nx)) - 1.0;
                    points[k].y = 2.0 * (posi[k][1] / static_cast<double>(ny)) - 1.0;
                    points[k].z = image[static_cast<size_t>(k) * ns * ns + j * ns + i];
                }

                std::vector<double> coe0;
                LinearSolve::SolveStatus status =
                    UniversalUtils::fit2D2(points, 1, coe0, &diag);
                if (status != LinearSolve::SolveStatus::Normal) {
                    PSF_coe.assign(static_cast<size_t>(ns) * ns * (npp + 1), 0.0);
                    sigmarr.assign(static_cast<size_t>(ns) * ns, 0.0f);
                    comat.assign(static_cast<size_t>(npp) * npp, 0.0f);
                    return status;
                }

                std::vector<double> coep;
                std::vector<double> cov_mat;
                double sigma = 0.0;
                status = UniversalUtils::fit2D2Cov(
                    points, npp, coep, sigma, cov_mat, &diag);
                if (status != LinearSolve::SolveStatus::Normal) {
                    PSF_coe.assign(static_cast<size_t>(ns) * ns * (npp + 1), 0.0);
                    sigmarr.assign(static_cast<size_t>(ns) * ns, 0.0f);
                    comat.assign(static_cast<size_t>(npp) * npp, 0.0f);
                    return status;
                }

                for (int k = 0; k < npp; ++k) {
                    PSF_coe[(j * ns + i) * (npp + 1) + k] = coep[k];
                }
                PSF_coe[(j * ns + i) * (npp + 1) + npp] = coe0[0];
                sigmarr[j * ns + i] = static_cast<float>(sigma);
                for (int u = 0; u < npp; ++u) {
                    for (int v = 0; v < npp; ++v) {
                        comat[u * npp + v] = static_cast<float>(cov_mat[u * npp + v]);
                    }
                }
            }
        }
        return LinearSolve::SolveStatus::Normal;
    }
}
