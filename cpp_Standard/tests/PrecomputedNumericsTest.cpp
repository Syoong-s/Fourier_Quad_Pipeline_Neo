#include "process_main/ImageProcessing.hpp"
#include "process_main/LinearSolve.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/ShearMeasurement.hpp"
#include "process_main/UniversalUtils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>

namespace PSFModel {
LinearSolve::SolveStatus interpolatePSF(
    int, const std::vector<float>&, const std::vector<std::array<double, 2>>&,
    int, int, std::vector<double>&, LinearSolve::SolveDiagnostics*, std::vector<double>*);
}

namespace {

// ==========================================
// Function: Stop on a failed numerical invariant
// Method: Print the focused requirement and return a failing test status.
// ==========================================
void require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "Precomputed numerics test failed: " << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// ==========================================
// Function: Reproduce the former per-pixel smoothing solves
// Method: Feed the unchanged scalar QR helper the original periodic neighborhoods.
// ==========================================
void referenceSmooth(int nx, int ny, std::vector<float>& map) {
    std::vector<float> output(map.size());
    std::vector<float> local(25);
    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            for (int u = -2; u <= 2; ++u)
                for (int v = -2; v <= 2; ++v)
                    local[(u + 2) * 5 + v + 2] = map[((y + v + ny) % ny) * nx
                                                       + (x + u + nx) % nx];
            int xh = nx / 2 - x;
            int yh = ny / 2 - y;
            if (std::abs(xh) > 2 || std::abs(yh) > 2) xh = yh = 2;
            ImageProcessing::smoothGrid55WithHole(local, xh, yh, output[y * nx + x]);
        }
    }
    map = std::move(output);
}

// ==========================================
// Function: Reproduce the former logarithmic smoother
// Method: Preserve the signed offset and float log storage around scalar QR fits.
// ==========================================
void referenceLogSmooth(int nx, int ny, std::vector<float>& map) {
    const auto extrema = std::minmax_element(map.begin(), map.end());
    const double minimum = *extrema.first;
    const double maximum = *extrema.second;
    const double span = maximum - minimum;
    const double scale = std::max({std::abs(minimum), std::abs(maximum), span, 1.0e-20});
    const double offset = std::max(1.0e-4 * span, -minimum + 1.0e-4 * scale);
    for (auto& value : map) value = static_cast<float>(std::log(static_cast<double>(value) + offset));
    referenceSmooth(nx, ny, map);
    for (auto& value : map) value = static_cast<float>(std::exp(static_cast<double>(value)) - offset);
}

// ==========================================
// Function: Verify reused smoothing weights across maps and hole positions
// Method: Compare scalar QR output on rectangular, odd, signed, and flat maps,
//         then exercise excluded non-finite samples and standalone callers.
// ==========================================
void testSmoothing() {
    const ImageProcessing::HoleSmoothingWeights weights;
    double maximum_error = 0.0;
    for (const auto shape : {std::pair<int, int>{8, 8}, {7, 9}, {64, 64}}) {
        const int nx = shape.first;
        const int ny = shape.second;
        for (int kind = 0; kind < 4; ++kind) {
            std::vector<float> input(nx * ny);
            for (int i = 0; i < nx * ny; ++i)
                input[i] = kind == 0 ? 0.0f : kind == 1 ? 2.0f
                    : static_cast<float>(std::sin(i * 0.37) + (kind == 2 ? 2.0 : 0.0));
            for (bool logarithmic : {false, true}) {
                auto expected = input;
                auto actual = input;
                if (logarithmic) {
                    referenceLogSmooth(nx, ny, expected);
                    ImageProcessing::smoothImage55HoleLn(nx, ny, actual, &weights);
                } else {
                    referenceSmooth(nx, ny, expected);
                    ImageProcessing::smoothImage55Hole(nx, ny, actual, &weights);
                }
                for (std::size_t i = 0; i < actual.size(); ++i) {
                    const double error = std::abs(static_cast<double>(actual[i]) - expected[i]);
                    maximum_error = std::max(maximum_error, error);
                    require(std::isfinite(actual[i])
                            && error <= 2.0e-6 * std::max(1.0f, std::abs(expected[i])),
                            "precomputed smoothing changed the fitted values");
                }
                auto standalone = input;
                if (logarithmic) ImageProcessing::smoothImage55HoleLn(nx, ny, standalone);
                else ImageProcessing::smoothImage55Hole(nx, ny, standalone);
                require(standalone == actual, "standalone smoothing differs from shared weights");
            }
        }
    }
    std::vector<float> excluded(64, 1.0f);
    excluded[4 * 8 + 4] = std::numeric_limits<float>::quiet_NaN();
    auto expected = excluded;
    referenceSmooth(8, 8, expected);
    ImageProcessing::smoothImage55Hole(8, 8, excluded, &weights);
    for (std::size_t i = 0; i < excluded.size(); ++i)
        require((std::isnan(excluded[i]) && std::isnan(expected[i]))
                || (std::isfinite(excluded[i]) && std::isfinite(expected[i])
                    && std::abs(excluded[i] - expected[i]) < 2.0e-6f),
                "excluded center changed non-finite propagation");
    std::cout << "smoothing maximum absolute difference " << maximum_error << '\n';
}

// ==========================================
// Function: Verify exact cached background-polynomial arithmetic
// Method: Compare double representations across degrees, signed zeros, and
//         normalized and legacy coordinate magnitudes.
// ==========================================
void testPolynomialGrid() {
    const std::vector<double> x_coordinates = {-1.0, -0.0, 0.0, 0.25, 0.9, 3.7};
    const std::vector<double> y_coordinates = {-0.7, -0.0, 0.13, 1.0, 17.0};
    for (int terms : {1, 4, 7, 12}) {
        for (int x_terms : {1, 2, 3, 5}) {
            const UniversalUtils::PolynomialGridBasis basis(
                x_coordinates, y_coordinates, terms, x_terms);
            std::vector<double> coefficients(terms);
            for (int i = 0; i < terms; ++i) coefficients[i] = std::sin(i * 0.23);
            for (std::size_t x = 0; x < x_coordinates.size(); ++x) {
                for (std::size_t y = 0; y < y_coordinates.size(); ++y) {
                    const double expected = UniversalUtils::funcVal(
                        x_coordinates[x], y_coordinates[y], terms, x_terms, coefficients);
                    const double actual = basis.evaluate(x, y, coefficients);
                    require(std::memcmp(&actual, &expected, sizeof(double)) == 0,
                            "background coordinate powers changed double arithmetic");
                }
            }
        }
    }
}

// ==========================================
// Function: Reproduce the former scalar PSF coefficient solves
// Method: Retain one QR per design and the original x-major pixel traversal.
// ==========================================
LinearSolve::SolveStatus referenceFit(
    const std::vector<float>& image, const std::vector<std::array<double, 2>>& positions,
    int ns, int terms, bool normalize, std::vector<double>& coefficients) {
    const int samples = static_cast<int>(positions.size());
    const int pixels = ns * ns;
    coefficients.assign(pixels * (terms + 1), 0.0);
    Eigen::MatrixXd design(samples, terms);
    for (int sample = 0; sample < samples; ++sample) {
        const double x = normalize ? 2.0 * positions[sample][0] / 2048.0 - 1.0 : positions[sample][0];
        const double y = normalize ? 2.0 * positions[sample][1] / 4096.0 - 1.0 : positions[sample][1];
        for (int term = 0; term < terms; ++term)
            design(sample, term) = UniversalUtils::fitFunc2(x, y, term);
    }
    LinearSolve::LeastSquaresQR constant_solver;
    LinearSolve::LeastSquaresQR polynomial_solver;
    LinearSolve::SolveDiagnostics diagnostics;
    auto status = constant_solver.factorize(Eigen::MatrixXd::Ones(samples, 1), diagnostics);
    if (status != LinearSolve::SolveStatus::Normal) return status;
    status = polynomial_solver.factorize(design, diagnostics);
    if (status != LinearSolve::SolveStatus::Normal) return status;
    Eigen::VectorXd rhs(samples), constant_solution, polynomial_solution;
    for (int x = 0; x < ns; ++x) {
        for (int y = 0; y < ns; ++y) {
            const int pixel = y * ns + x;
            for (int sample = 0; sample < samples; ++sample)
                rhs(sample) = image[sample * pixels + pixel];
            status = constant_solver.solve(rhs, constant_solution);
            if (status != LinearSolve::SolveStatus::Normal) return status;
            status = polynomial_solver.solve(rhs, polynomial_solution);
            if (status != LinearSolve::SolveStatus::Normal) return status;
            for (int term = 0; term < terms; ++term)
                coefficients[pixel * (terms + 1) + term] = polynomial_solution(term);
            coefficients[pixel * (terms + 1) + terms] = constant_solution(0);
        }
    }
    return LinearSolve::SolveStatus::Normal;
}

// ==========================================
// Function: Verify batched double-precision PSF fitting against scalar solves
// Method: Cover both coordinate branches, partial blocks, data scales, invalid
//         inputs, reconstructed models, and Fourier_Quad shear estimators.
// ==========================================
void testBatchedPSF() {
    double maximum_scaled_error = 0.0;
    double maximum_absolute_error = 0.0;
    double maximum_shear_error = 0.0;
    for (int ns : {8, 17, 64}) {
        for (int terms : {1, 6, 10}) {
            for (bool normalized : {false, true}) {
                constexpr int samples = 32;
                std::vector<std::array<double, 2>> positions(samples);
                for (int i = 0; i < samples; ++i) {
                    const double x = 0.9 * std::sin(i * 0.73 + 0.2);
                    const double y = 0.85 * std::cos(i * 0.37 + 0.1);
                    positions[i] = normalized
                        ? std::array<double, 2>{1024.0 * (x + 1.0), 2048.0 * (y + 1.0)}
                        : std::array<double, 2>{x, y};
                }
                for (double scale : {1.0e-6, 1.0, 1.0e4}) {
                    std::vector<float> image(samples * ns * ns);
                    for (int sample = 0; sample < samples; ++sample) {
                        for (int y = 0; y < ns; ++y) {
                            for (int x = 0; x < ns; ++x) {
                                const double dx = x - ns / 2;
                                const double dy = y - ns / 2;
                                image[(sample * ns + y) * ns + x] = static_cast<float>(scale
                                    * std::exp(-(dx*dx + dy*dy) / 20.0)
                                    * (1.0 + 0.04 * std::sin(sample * 0.73)
                                           + 0.02 * std::cos(sample * 0.37)));
                            }
                        }
                    }
                    std::vector<double> expected, actual;
                    const auto expected_status = referenceFit(image, positions, ns, terms, normalized, expected);
                    LinearSolve::SolveDiagnostics diagnostics;
                    std::vector<double> leverage;
                    const auto actual_status = normalized
                        ? PSFModel::itpNormPSF(samples, image, positions, ns, terms,
                                               2048, 4096, actual, &diagnostics, &leverage)
                        : PSFModel::interpolatePSF(samples, image, positions, ns, terms,
                                                   actual, &diagnostics, &leverage);
                    require(expected_status == LinearSolve::SolveStatus::Normal
                            && actual_status == expected_status, "PSF fit status changed");
                    for (std::size_t i = 0; i < expected.size(); ++i) {
                        const double error = std::abs(actual[i] - expected[i]);
                        maximum_absolute_error = std::max(maximum_absolute_error, error);
                        maximum_scaled_error = std::max(maximum_scaled_error, error / scale);
                        require(std::isfinite(actual[i]) && error <= 1.0e-11 * scale,
                                "batched PSF coefficients differ from scalar QR");
                    }
                    std::vector<float> expected_model, actual_model, constant_model;
                    PSFModel::getPSFModel(ns, terms, expected, 0.27, -0.2, expected_model, constant_model);
                    PSFModel::getPSFModel(ns, terms, actual, 0.27, -0.2, actual_model, constant_model);
                    std::array<float, 5> expected_shear, actual_shear;
                    ShearMeasurement::getShear(ns, expected_model.data(), expected_model.data(),
                        expected_shear[0], expected_shear[1], expected_shear[2], expected_shear[3], expected_shear[4]);
                    ShearMeasurement::getShear(ns, expected_model.data(), actual_model.data(),
                        actual_shear[0], actual_shear[1], actual_shear[2], actual_shear[3], actual_shear[4]);
                    for (int i = 0; i < 5; ++i) {
                        const double error = std::abs(static_cast<double>(actual_shear[i]) - expected_shear[i]);
                        maximum_shear_error = std::max(maximum_shear_error, error);
                        require(std::isfinite(actual_shear[i])
                                && error <= 2.0e-6 * std::max(1.0f, std::abs(expected_shear[i])),
                                "batched PSF changed reconstructed shear");
                    }
                }
            }
        }
    }
    std::vector<std::array<double, 2>> duplicate_positions(16, {100.0, 200.0});
    std::vector<float> invalid_image(16 * 8 * 8, 1.0f);
    std::vector<double> coefficients;
    require(PSFModel::itpNormPSF(16, invalid_image, duplicate_positions, 8, 10, 2048, 4096, coefficients)
                == LinearSolve::SolveStatus::FailedRankDeficient,
            "rank-deficient PSF input must remain rejected");
    require(std::all_of(coefficients.begin(), coefficients.end(), [](double value){ return value == 0.0; }),
            "failed PSF fit retained partial coefficients");
    invalid_image[0] = std::numeric_limits<float>::infinity();
    require(PSFModel::itpNormPSF(16, invalid_image, duplicate_positions, 8, 10, 2048, 4096, coefficients)
                == LinearSolve::SolveStatus::FailedSolver,
            "non-finite PSF input must remain rejected");
    std::cout << "PSF maximum absolute coefficient difference " << maximum_absolute_error
              << "\nPSF maximum input-scale-normalized difference " << maximum_scaled_error
              << "\nPSF maximum absolute shear difference " << maximum_shear_error << '\n';
}

} // namespace

// ==========================================
// Function: Run focused precomputation numerical regressions
// Method: Check old smoothing, exact polynomial powers, and scalar PSF fits.
// ==========================================
int main() {
    testSmoothing();
    testPolynomialGrid();
    testBatchedPSF();
    std::cout << "Precomputed numerical tests passed\n";
}
