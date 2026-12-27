#include "process_main/UniversalUtils.hpp"
#include "general/CatalogTileNaming.hpp"
#include "general/ExposureList.hpp"
#include "process_main/PSFStarSelection.hpp"
#include "process_main/LinearSolve.hpp"
#include "process_main/MPIFailure.hpp"
#include <charconv>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <stdexcept>
#include <Eigen/Dense>

namespace UniversalUtils {
    namespace {
        // ==========================================
        // Function: Invert a single-precision matrix
        // Method: Match F77 matrix_inverse using ludcmp/lubksb pivoting rules with optional legacy stderr output.
        // ==========================================
        bool invertMatrixF77Impl(std::vector<float> ma, int n, std::vector<float>& ma_inv,
                                 bool print_internal_error) {
            constexpr float tiny = 1.0e-20f;
            std::vector<int> indx(n, 0);
            std::vector<float> vv(n, 0.0f);

            for (int i = 0; i < n; ++i) {
                float aamax = 0.0f;
                for (int j = 0; j < n; ++j) {
                    aamax = std::max(aamax, std::abs(ma[i * n + j]));
                }
                if (aamax == 0.0f) {
                    if (print_internal_error) {
                        std::cerr << "singular matrix in ludcmp" << std::endl;
                    }
                    return false;
                }
                vv[i] = 1.0f / aamax;
            }

            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < j; ++i) {
                    float sum = ma[i * n + j];
                    for (int k = 0; k < i; ++k) {
                        sum -= ma[i * n + k] * ma[k * n + j];
                    }
                    ma[i * n + j] = sum;
                }

                float aamax = 0.0f;
                int imax = j;
                for (int i = j; i < n; ++i) {
                    float sum = ma[i * n + j];
                    for (int k = 0; k < j; ++k) {
                        sum -= ma[i * n + k] * ma[k * n + j];
                    }
                    ma[i * n + j] = sum;
                    float dum = vv[i] * std::abs(sum);
                    if (dum >= aamax) {
                        imax = i;
                        aamax = dum;
                    }
                }

                if (j != imax) {
                    for (int k = 0; k < n; ++k) {
                        std::swap(ma[imax * n + k], ma[j * n + k]);
                    }
                    vv[imax] = vv[j];
                }
                indx[j] = imax;
                if (ma[j * n + j] == 0.0f) {
                    ma[j * n + j] = tiny;
                }
                if (j != n - 1) {
                    float dum = 1.0f / ma[j * n + j];
                    for (int i = j + 1; i < n; ++i) {
                        ma[i * n + j] *= dum;
                    }
                }
            }

            ma_inv.assign(static_cast<size_t>(n) * n, 0.0f);
            std::vector<float> b(n, 0.0f);
            for (int col = 0; col < n; ++col) {
                std::fill(b.begin(), b.end(), 0.0f);
                b[col] = 1.0f;

                int ii = -1;
                for (int i = 0; i < n; ++i) {
                    int ll = indx[i];
                    float sum = b[ll];
                    b[ll] = b[i];
                    if (ii >= 0) {
                        for (int j = ii; j < i; ++j) {
                            sum -= ma[i * n + j] * b[j];
                        }
                    } else if (sum != 0.0f) {
                        ii = i;
                    }
                    b[i] = sum;
                }

                for (int i = n - 1; i >= 0; --i) {
                    float sum = b[i];
                    for (int j = i + 1; j < n; ++j) {
                        sum -= ma[i * n + j] * b[j];
                    }
                    b[i] = sum / ma[i * n + i];
                }

                for (int row = 0; row < n; ++row) {
                    ma_inv[row * n + col] = b[row];
                }
            }
            return true;
        }
    }

    // ==========================================
    // Function: Invert a single-precision matrix with F77 LU rules
    // Method: Preserve legacy output by default while allowing checked callers to emit only the unified Error record.
    // ==========================================
    bool invertMatrixF77(std::vector<float> ma, int n, std::vector<float>& ma_inv,
                         bool print_internal_error) {
        return invertMatrixF77Impl(
            std::move(ma), n, ma_inv, print_internal_error);
    }

    void getChi2(int ns, int n1, int n2, const std::vector<float>& image, const std::vector<float>& model, double& chi2) {
        chi2 = 0.0;
        double cc = ns / 2.0;
        for (int i = n1; i <= n2; ++i) {
            for (int j = n1; j <= n2; ++j) {
                double diff = image[i * ns + j] - model[i * ns + j];
                double dist2 = (i - cc) * (i - cc) + (j - cc) * (j - cc);
                double term = diff * dist2;
                chi2 += term * term;
            }
        }
    }

    void anaChi2(int n, const std::vector<float>& map1, const std::vector<float>& map2, double& p) {
        const PSFModel::Internal::PSFChiWindow window =
            PSFModel::Internal::getPSFChiWindow(n);
        const int n1 = window.first;
        const int n2 = window.last;
        
        double flux = 0.0;
        double p_sum = 0.0;
        for (int i = n1; i <= n2; ++i) {
            for (int j = n1; j <= n2; ++j) {
                double val1 = map1[i * n + j];
                double val2 = map2[i * n + j];
                flux += (val1 + val2) * 0.5;
                p_sum += (val1 - val2) * (val1 - val2);
            }
        }
        if (flux != 0.0) {
            p = p_sum / flux;
        } else {
            p = 0.0;
        }
    }

    double fitFunc(double x, double y, int nx, int term_idx) {
        int px = term_idx % nx;
        int py = term_idx / nx;
        return std::pow(x, px) * std::pow(y, py);
    }

    double funcVal(double x, double y, int nc, int nx, const std::vector<double>& c) {
        double val = 0.0;
        for (int i = 0; i < nc; ++i) {
            val += fitFunc(x, y, nx, i) * c[i];
        }
        return val;
    }

    // ==========================================
    // Function: Prepare powers for one background-model coordinate grid
    // Method: Retain the original std::pow values in independent axis tables.
    // ==========================================
    PolynomialGridBasis::PolynomialGridBasis(
        const std::vector<double>& x_coordinates,
        const std::vector<double>& y_coordinates, int term_count, int x_terms)
        : term_count_(term_count), x_terms_(x_terms) {
        if (term_count <= 0 || x_terms <= 0
            || x_coordinates.empty() || y_coordinates.empty())
            throw std::invalid_argument("invalid polynomial coordinate grid");
        y_terms_ = 1 + (term_count - 1) / x_terms;
        x_powers_.resize(x_coordinates.size() * x_terms_);
        y_powers_.resize(y_coordinates.size() * y_terms_);
        for (std::size_t x = 0; x < x_coordinates.size(); ++x)
            for (int power = 0; power < x_terms_; ++power)
                x_powers_[x * x_terms_ + power] = std::pow(x_coordinates[x], power);
        for (std::size_t y = 0; y < y_coordinates.size(); ++y)
            for (int power = 0; power < y_terms_; ++power)
                y_powers_[y * y_terms_ + power] = std::pow(y_coordinates[y], power);
    }

    // ==========================================
    // Function: Evaluate one pixel from the current background coordinate grid
    // Method: Preserve the original multiplication grouping and coefficient order.
    // ==========================================
    double PolynomialGridBasis::evaluate(
        int x, int y, const std::vector<double>& coefficients) const {
        const std::size_t x_offset = static_cast<std::size_t>(x) * x_terms_;
        const std::size_t y_offset = static_cast<std::size_t>(y) * y_terms_;
        double value = 0.0;
        // Constant trip counts let the compiler unroll the default CCD basis.
        // Keep both multiplications and the coefficient traversal in fit order.
        if (x_terms_ == 3 && term_count_ == 12) {
            for (int py = 0; py < 4; ++py) {
                const double y_power = y_powers_[y_offset + py];
                for (int px = 0; px < 3; ++px) {
                    const double basis = x_powers_[x_offset + px] * y_power;
                    value += basis * coefficients[3 * py + px];
                }
            }
            return value;
        }
        int term = 0;
        for (int py = 0; py < y_terms_; ++py) {
            const double y_power = y_powers_[y_offset + py];
            const int terms = std::min(x_terms_, term_count_ - term);
            for (int px = 0; px < terms; ++px, ++term) {
                const double basis = x_powers_[x_offset + px] * y_power;
                value += basis * coefficients[term];
            }
        }
        return value;
    }

    // ==========================================
    // Function: Fit 2D polynomial coefficients
    // Method: Factor the raw design matrix with column-scaled rank-revealing QR and solve for the
    //         coefficients directly; zero-fill and report the diagnostics on any non-Normal status.
    // Note:   numerical_fix F3. The legacy version accumulated the normal matrix in float and then
    //         formed an EXPLICIT inverse with the single-precision NR LU before multiplying it into
    //         the right-hand side, deliberately reproducing F77 fit_2D. Squaring the condition
    //         number and inverting are two independent error amplifiers: with eps32*cond(A^T A)
    //         reaching 2.4e2 the fitted surface carried a median error of 2.1 ADU and a p99 of
    //         2.3e2 ADU on the second amplifier. Working on the design matrix keeps cond(A) at its
    //         un-squared value, and LeastSquaresQR column-scales before factoring.
    // ==========================================
    void fit2D(const std::vector<Point3D>& points, int nc, int nx, std::vector<double>& c) {
        c.assign(nc, 0.0);
        int n = static_cast<int>(points.size());
        if (n < nc) return;

        Eigen::MatrixXd design(n, nc);
        Eigen::VectorXd rhs(n);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < nc; ++j) {
                design(i, j) = fitFunc(points[i].x, points[i].y, nx, j);
            }
            rhs(i) = points[i].z;
        }

        if (!design.allFinite() || !rhs.allFinite()) {
            LinearSolve::reportFailure("UniversalUtils::fit2D", LinearSolve::SolveStatus::FailedSolver);
            return;
        }

        LinearSolve::LeastSquaresQR solver;
        LinearSolve::SolveDiagnostics diagnostics;
        LinearSolve::SolveStatus status = solver.factorize(design, diagnostics);
        if (status != LinearSolve::SolveStatus::Normal) {
            LinearSolve::reportFailure("UniversalUtils::fit2D", status,
                                       LinearSolve::diagnosticsContext(diagnostics));
            return;
        }

        Eigen::VectorXd solution;
        status = solver.solve(rhs, solution);
        if (status != LinearSolve::SolveStatus::Normal) {
            LinearSolve::reportFailure("UniversalUtils::fit2D", status,
                                       LinearSolve::diagnosticsContext(diagnostics));
            return;
        }

        for (int j = 0; j < nc; ++j) {
            c[j] = solution(j);
        }
    }

    void getPolynomialPowers(int term_idx, int& px, int& py) {
        int nn = term_idx + 1;
        px = 0;
        py = -1;
        int order = -1;
        for (int k = 1; k <= nn; ++k) {
            if (py == order) {
                order++;
                px = order;
                py = 0;
            } else {
                px--;
                py++;
            }
        }
    }

    double fitFunc2(double x, double y, int term_idx) {
        int px, py;
        getPolynomialPowers(term_idx, px, py);
        return std::pow(x, px) * std::pow(y, py);
    }

    double funcVal2(double x, double y, int nc, const std::vector<double>& c) {
        double val = 0.0;
        for (int i = 0; i < nc; ++i) {
            val += fitFunc2(x, y, i) * c[i];
        }
        return val;
    }

    // ==========================================
    // Function: Fit an ordered 2D polynomial with failure status
    // Method: Build the direct design matrix and use one rank-revealing QR without a fallback solver.
    // ==========================================
    LinearSolve::SolveStatus fit2D2(const std::vector<Point3D>& points, int nc,
                                    std::vector<double>& c,
                                    LinearSolve::SolveDiagnostics* diagnostics) {
        c.assign(nc, 0.0);
        int n = static_cast<int>(points.size());
        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        diag = {};
        diag.rows = n;
        diag.cols = nc;
        diag.required_rank = nc;
        if (n < nc || nc <= 0) {
            diag.rank = std::min(n, nc);
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        Eigen::MatrixXd A(n, nc);
        Eigen::VectorXd b(n);
        for (int i = 0; i < n; ++i) {
            b(i) = points[i].z;
            for (int j = 0; j < nc; ++j) {
                A(i, j) = fitFunc2(points[i].x, points[i].y, j);
            }
        }

        LinearSolve::LeastSquaresQR solver;
        LinearSolve::SolveStatus status = solver.factorize(A, diag);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        Eigen::VectorXd sol;
        status = solver.solve(b, sol);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }
        for (int j = 0; j < nc; ++j) {
            c[j] = sol(j);
        }
        return LinearSolve::SolveStatus::Normal;
    }

    // ==========================================
    // Function: Fit an ordered 2D polynomial and coefficient covariance
    // Method: Solve with pivoted QR and derive covariance from R without explicitly inverting A^T A.
    // ==========================================
    LinearSolve::SolveStatus fit2D2Cov(const std::vector<Point3D>& points, int nc,
                                       std::vector<double>& c, double& sigma2,
                                       std::vector<double>& cov_matrix,
                                       LinearSolve::SolveDiagnostics* diagnostics) {
        c.assign(nc, 0.0);
        cov_matrix.assign(static_cast<size_t>(nc) * nc, 0.0);
        sigma2 = 0.0;
        int n = static_cast<int>(points.size());
        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        diag = {};
        diag.rows = n;
        diag.cols = nc;
        diag.required_rank = nc;
        if (n <= nc || nc <= 0) {
            diag.rank = std::min(n, nc);
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        Eigen::MatrixXd A(n, nc);
        Eigen::VectorXd b(n);
        for (int i = 0; i < n; ++i) {
            b(i) = points[i].z;
            for (int j = 0; j < nc; ++j) {
                A(i, j) = fitFunc2(points[i].x, points[i].y, j);
            }
        }

        LinearSolve::LeastSquaresQR solver;
        LinearSolve::SolveStatus status = solver.factorize(A, diag);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        Eigen::VectorXd sol;
        status = solver.solve(b, sol);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }
        for (int j = 0; j < nc; ++j) {
            c[j] = sol(j);
        }

        Eigen::VectorXd residual = b - A * sol;
        double ssr = residual.dot(residual);
        sigma2 = ssr / static_cast<double>(n - nc);
        if (!residual.allFinite() || !std::isfinite(sigma2)) {
            c.assign(nc, 0.0);
            sigma2 = 0.0;
            return LinearSolve::SolveStatus::FailedSolver;
        }

        Eigen::MatrixXd covariance_base;
        status = solver.unscaledCovariance(covariance_base);
        if (status != LinearSolve::SolveStatus::Normal) {
            c.assign(nc, 0.0);
            sigma2 = 0.0;
            return status;
        }
        covariance_base *= sigma2;
        if (!covariance_base.allFinite()) {
            c.assign(nc, 0.0);
            sigma2 = 0.0;
            return LinearSolve::SolveStatus::FailedSolver;
        }

        for (int i = 0; i < nc; ++i) {
            for (int j = 0; j < nc; ++j) {
                cov_matrix[i * nc + j] = covariance_base(i, j);
            }
        }
        return LinearSolve::SolveStatus::Normal;
    }

    // ==========================================
    // Function: Fit a 2D plane and optionally return the covariance of its coefficients
    // Method: Reuse a column-scaled QR only for an identical ordered coordinate
    //         sequence. Always refit the observations and residual variance.
    // Note:   numerical_fix F3. Same cure as fit2D. The legacy float normal equations plus an
    //         explicit single-precision inverse destroyed the plane fit whenever the sample sat far
    //         from the origin -- on raw pixel coordinates cond(A^T A) reached 2.3e8, which is what
    //         made the published sigabc differ by 70% in bb and change sign in cc.
    // ==========================================
    bool findSlope2D(const std::vector<Point3D>& points, double& aa, double& bb, double& cc,
                     std::array<double, 6>* covariance, PlaneFitCache* cache) {
        aa = 0.0; bb = 0.0; cc = 0.0;
        int n = static_cast<int>(points.size());
        if (n < 3) {
            return false;
        }

        PlaneFitCache temporary;
        auto& fit = cache ? *cache : temporary;
        auto& design = fit.design;
        auto& solver = fit.solver;
        auto& diagnostics = fit.diagnostics;
        bool reuse = fit.ready && design.rows() == n;
        Eigen::VectorXd rhs(n);
        for (int i = 0; i < n; ++i) {
            if (reuse && (design(i, 1) != points[i].x || design(i, 2) != points[i].y)) reuse = false;
            rhs(i) = points[i].z;
        }
        if (!rhs.allFinite()) {
            LinearSolve::reportFailure("UniversalUtils::findSlope2D",
                                       LinearSolve::SolveStatus::FailedSolver);
            return false;
        }

        if (!reuse) {
            fit.ready = false;
            design.resize(n, 3);
            for (int i = 0; i < n; ++i) {
                design(i, 0) = 1.0;
                design(i, 1) = points[i].x;
                design(i, 2) = points[i].y;
            }
            const auto status = solver.factorize(design, diagnostics);
            if (status != LinearSolve::SolveStatus::Normal) {
                LinearSolve::reportFailure("UniversalUtils::findSlope2D", status,
                                           LinearSolve::diagnosticsContext(diagnostics));
                return false;
            }
            fit.ready = true;
        }

        Eigen::VectorXd solution;
        const auto status = solver.solve(rhs, solution);
        if (status != LinearSolve::SolveStatus::Normal) {
            LinearSolve::reportFailure("UniversalUtils::findSlope2D", status,
                                       LinearSolve::diagnosticsContext(diagnostics));
            return false;
        }

        if (covariance) {
            Eigen::MatrixXd inverse_gram;
            if (n <= 3 || solver.unscaledCovariance(inverse_gram) != LinearSolve::SolveStatus::Normal)
                return false;
            const double variance = (rhs - design * solution).squaredNorm() / (n - 3);
            inverse_gram *= variance;
            if (!inverse_gram.allFinite()) return false;
            *covariance = {inverse_gram(0, 0), inverse_gram(0, 1), inverse_gram(0, 2),
                           inverse_gram(1, 1), inverse_gram(1, 2), inverse_gram(2, 2)};
        }
        aa = solution(0);
        bb = solution(1);
        cc = solution(2);
        return true;
    }

    // ==========================================
    // Function: Fit a two-coordinate affine mapping with failure status
    // Method: Factor the shared three-column design once and solve both coordinate RHS columns together.
    // ==========================================
    LinearSolve::SolveStatus fitLinear2D(const std::vector<std::array<double, 2>>& x,
                                         const std::vector<std::array<double, 2>>& xt,
                                         double coe[2][3],
                                         LinearSolve::SolveDiagnostics* diagnostics) {
        for (int row = 0; row < 2; ++row) {
            for (int col = 0; col < 3; ++col) {
                coe[row][col] = 0.0;
            }
        }
        int n = static_cast<int>(x.size());
        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        diag = {};
        diag.rows = n;
        diag.cols = 3;
        diag.required_rank = 3;
        if (n < 3 || xt.size() != x.size()) {
            diag.rank = std::min(n, 3);
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        Eigen::MatrixXd A(n, 3);
        Eigen::MatrixXd rhs(n, 2);
        for (int i = 0; i < n; ++i) {
            A(i, 0) = x[i][0];
            A(i, 1) = x[i][1];
            A(i, 2) = 1.0;
            rhs(i, 0) = xt[i][0];
            rhs(i, 1) = xt[i][1];
        }

        LinearSolve::LeastSquaresQR solver;
        LinearSolve::SolveStatus status = solver.factorize(A, diag);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        Eigen::MatrixXd solution;
        status = solver.solve(rhs, solution);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        coe[0][0] = solution(0, 0); coe[0][1] = solution(1, 0); coe[0][2] = solution(2, 0);
        coe[1][0] = solution(0, 1); coe[1][1] = solution(1, 1); coe[1][2] = solution(2, 1);
        return LinearSolve::SolveStatus::Normal;
    }

    std::string generateGaiaFileName(const std::string& baseDir, const double cRVAL[2], int& proc_error) {
        if (proc_error == 1) return "";
        if (cRVAL[0] < 0) {
            proc_error = 1;
            return "";
        }
        double ra_val = cRVAL[0];
        double dec_val = cRVAL[1];
        int dec = std::min(static_cast<int>(std::abs(dec_val) / 10.0) + 1, 9);
        int ra = std::min(static_cast<int>(ra_val / 10.0), 35);

        std::ostringstream oss;
        oss << baseDir;
        if (dec_val >= 0.0) {
            oss << "/gaia_p";
        } else {
            oss << "/gaia_m";
        }
        oss << dec;
        if (dec == 9) {
            oss << ".cat";
        } else {
            oss << "_" << std::setw(2) << std::setfill('0') << ra << ".cat";
        }
        return oss.str();
    }

    std::string generateGaiaFileName(const std::string& baseDir, const double cRVAL[2]) {
        int dummy_proc_error = 0;
        return generateGaiaFileName(baseDir, cRVAL, dummy_proc_error);
    }

    // ==========================================
    // Function: Build nearby one-degree catalog tile paths
    // Method: Apply the caller-selected catalog prefix through the shared basename grammar.
    // ==========================================
    std::vector<std::string> generateGalCatFileNames(
        const std::string& baseDir,
        const double cRVAL[2],
        std::string_view tile_prefix) {
        double ra_val = cRVAL[0];
        double dec_val = cRVAL[1];
        double m_dec = 1.0;
        double m_ra = 1.0;
        double abs_dec = std::abs(dec_val);
        if (abs_dec < 30.0) {
            m_ra = 1.4;
        } else if (abs_dec < 40.0) {
            m_ra = 1.6;
        } else if (abs_dec < 50.0) {
            m_ra = 1.8;
        } else if (abs_dec < 60.0) {
            m_ra = 2.5;
        } else {
            m_ra = 3.0;
        }

        int dec1 = static_cast<int>(std::floor(dec_val - m_dec));
        int dec2 = static_cast<int>(std::floor(dec_val + m_dec));
        int ra1 = static_cast<int>(std::floor(ra_val - m_ra));
        int ra2 = static_cast<int>(std::floor(ra_val + m_ra));

        std::vector<std::string> filenames;
        for (int dec = dec1; dec <= dec2; ++dec) {
            for (int ra = ra1; ra <= ra2; ++ra) {
                int mra = ra;
                if (ra < 0) {
                    mra += 360;
                } else if (ra >= 360) {
                    mra -= 360;
                }

                filenames.push_back(
                    baseDir + "/"
                    + CatalogTileNaming::tileFilename(
                        tile_prefix, mra, dec));
            }
        }
        return filenames;
    }

    // ==========================================
    // Function: Extract chip-level file prefix
    // Method: Match F77 get_PREFIX and stop immediately on malformed paths.
    // ==========================================
    std::string getPrefix(const std::string& imagefile) {
        size_t p_slash = imagefile.find_last_of('/');
        size_t p_dot = imagefile.find_last_of('.');
        if (p_dot == std::string::npos || p_slash == std::string::npos || p_dot <= p_slash + 1) {
            MPIFailure::abortWorld("extract chip file prefix", imagefile);
        }
        return imagefile.substr(p_slash + 1, p_dot - p_slash - 1);
    }

    // ==========================================
    // Function: Extract parent directory by slash depth
    // Method: Match F77 get_dir and stop when slash count is insufficient.
    // ==========================================
    std::string getDir(const std::string& imagefile, int level) {
        int u = 0;
        size_t i = imagefile.length();
        while (i > 0) {
            --i;
            if (imagefile[i] == '/') {
                u++;
                if (u == level) {
                    return imagefile.substr(0, i);
                }
            }
        }
        MPIFailure::abortWorld(
            "extract parent directory",
            imagefile + " level=" + std::to_string(level));
    }

    // ==========================================
    // Function: Extract exposure-level file prefix
    // Method: Match F77 get_PREFIX_expo and stop immediately on malformed paths.
    // ==========================================
    std::string getPrefixExpo(const std::string& imagefile) {
        size_t p_slash = imagefile.find_last_of('/');
        size_t p_under = imagefile.find_last_of('_');
        if (p_under == std::string::npos || p_slash == std::string::npos || p_under <= p_slash + 1) {
            MPIFailure::abortWorld("extract exposure file prefix", imagefile);
        }
        return imagefile.substr(p_slash + 1, p_under - p_slash - 1);
    }

    // ==========================================
    // Function: Extract the physical CCDNUM from a canonical chip filename
    // Method: Parse the complete decimal suffix after the final underscore and
    //         abort collectively for missing, malformed, or non-positive IDs.
    // ==========================================
    int getChipId(const std::string& imagefile) {
        const std::string prefix = getPrefix(imagefile);
        const std::size_t delimiter = prefix.find_last_of('_');
        if (delimiter == std::string::npos || delimiter + 1 >= prefix.size()) {
            MPIFailure::abortWorld(
                "extract CCDNUM from chip filename", imagefile);
        }

        int ccdnum = 0;
        const char* first = prefix.data() + delimiter + 1;
        const char* last = prefix.data() + prefix.size();
        const std::from_chars_result result =
            std::from_chars(first, last, ccdnum);
        if (result.ec != std::errc{} || result.ptr != last || ccdnum <= 0) {
            MPIFailure::abortWorld(
                "parse CCDNUM from chip filename", imagefile);
        }
        return ccdnum;
    }

    void getMedSig(const std::vector<float>& dat, float& med, float& sig) {
        int n = static_cast<int>(dat.size());
        if (n == 0) {
            med = 0.0f; sig = 0.0f;
            return;
        }
        std::vector<float> arr = dat;
        std::sort(arr.begin(), arr.end());
        int idx_med = std::max(0, n / 2 - 1);
        int idx_high = std::max(0, n * 5 / 6 - 1);
        int idx_low = std::max(0, n / 6 - 1);
        med = arr[idx_med];
        sig = 0.5f * (arr[idx_high] - arr[idx_low]);
    }

    void getMedSig(const std::vector<double>& dat, double& med, double& sig) {
        int n = static_cast<int>(dat.size());
        if (n == 0) {
            med = 0.0; sig = 0.0;
            return;
        }
        std::vector<double> arr = dat;
        std::sort(arr.begin(), arr.end());
        int idx_med = std::max(0, n / 2 - 1);
        int idx_high = std::max(0, n * 5 / 6 - 1);
        int idx_low = std::max(0, n / 6 - 1);
        med = arr[idx_med];
        sig = 0.5 * (arr[idx_high] - arr[idx_low]);
    }

    double iden(double x, int n) {
        return x;
    }

    double loga(double x, int n) {
        if (n == 1) {
            if (x < -30.0) {
                return -std::log(-2.0 * x);
            } else {
                return std::log(x + std::sqrt(x * x + 1.0));
            }
        } else {
            return 0.5 * (std::exp(x) - std::exp(-x));
        }
    }

    double boundRA(double ra_input) {
        double res = ra_input;
        if (res >= 360.0) {
            res -= 360.0;
        } else if (res < 0.0) {
            res += 360.0;
        }
        return res;
    }

    // ==========================================
    // Function: Load one exposure's chip-image list and derive its output root
    // Method: Parse non-empty trimmed paths and treat missing or empty exposure
    //         lists as MPI-wide fatal input errors.
    // ==========================================
    void getImageList(const std::string& expo_file_path,
                      std::vector<std::string>& image_files,
                      std::string& dir_output) {
        std::string error;
        if (!ExposureList::loadImageList(expo_file_path, image_files, error)) {
            MPIFailure::abortWorld("read exposure chip list", error);
        }
        dir_output = getDir(image_files[0], 3);
    }
}
