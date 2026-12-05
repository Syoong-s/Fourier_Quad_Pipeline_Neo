#include "process_main/POFKInference.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace pofk {
namespace {
namespace fit {
#include "POFKCoefficients.inc"
}

using Vector6 = Eigen::Matrix<double, 6, 1>;
using Matrix6 = Eigen::Matrix<double, 6, 6>;

// ==========================================
// Function: Convert component log likelihoods into normalized probabilities.
// Method: Subtract the largest log likelihood before exponentiation.
// ==========================================
template <size_t N> void softmax(std::array<double, N>& log_weights) {
    const double peak = *std::max_element(log_weights.begin(), log_weights.end());
    double total = 0.;
    for (double& value : log_weights) {
        value = std::exp(value - peak);
        total += value;
    }
    for (double& value : log_weights) value /= total;
}

// ==========================================
// Function: Marginalize the physical core and exterior flux over 63 wing profiles.
// Method: Fit an unconstrained common amplitude and a zero-centered Gaussian wing
//         amplitude using the whole covariance. All source fluxes remain signed.
// ==========================================
double physicalFlux(const Vector6& y, const Matrix6& covariance) {
    const Matrix6 precision = covariance.llt().solve(Matrix6::Identity());
    const Vector6 u = precision.colwise().sum().transpose();
    const double w0 = u.sum();
    const double common = u.dot(y) / w0;
    const Vector6 residual = precision * (y.array() - common).matrix();
    const double prior_sigma = 2. * std::hypot(common, 3. / std::sqrt(w0));
    const double variance = prior_sigma * prior_sigma;
    std::array<double, 63> weights, totals;
    for (size_t k = 0; k < weights.size(); ++k) {
        const Eigen::Map<const Vector6> response(fit::wing_response[k]);
        const Vector6 h = response.array() - response[5];
        const double hbar = u.dot(h) / w0;
        const double info = h.dot(precision * h) - w0 * hbar * hbar;
        const double denominator = std::max(info, 0.) + 1. / variance;
        const double projection = residual.dot(h);
        const double wing = projection / denominator;
        totals[k] = common - hbar * wing + (1. - response[5]) * wing;
        weights[k] = .5 * (projection * wing - std::log(denominator * variance))
                   + fit::wing_logprior[k];
    }
    softmax(weights);
    return std::inner_product(weights.begin(), weights.end(), totals.begin(), 0.);
}

// ==========================================
// Function: Build the 179 measured-growth features of the isolated-source fit.
// Method: Combine 30 groups of local conditional regressions with seven smooth S/N
//         weights. The frozen regressions were trained with these features in float32.
// ==========================================
double responseFeatures(const Vector6& x, std::array<float, 179>& features) {
    std::array<double, 120> weights, local;
    using RowMatrix6 = Eigen::Matrix<double, 6, 6, Eigen::RowMajor>;
    for (size_t k = 0; k < weights.size(); ++k) {
        const Vector6 d = x - Eigen::Map<const Vector6>(fit::mixture_center[k]);
        const Eigen::Map<const RowMatrix6> precision(&fit::mixture_precision[k][0][0]);
        weights[k] = fit::mixture_lognorm[k] - .5 * d.dot(precision * d);
        const Eigen::Map<const Vector6> slope(fit::regression_slope[k]);
        local[k] = std::clamp(fit::regression_offset[k] + d.dot(slope), -1.5, 2.5);
    }
    softmax(weights);
    const double base = std::inner_product(weights.begin(), weights.end(), local.begin(), 0.);
    for (int group = 0; group < 30; ++group) {
        double probability = 0., deviation = 0.;
        for (int j = 4 * group; j < 4 * group + 4; ++j) {
            probability += weights[j];
            deviation += weights[j] * (local[j] - base);
        }
        features[group] = static_cast<float>(probability);
        features[30 + group] = static_cast<float>(deviation);
    }
    std::array<double, 17> small;
    small[0] = 1.;
    for (int i = 0; i < 5; ++i) {
        small[1 + i] = std::tanh(x[1 + i] / 1.1);
        small[6 + i] = small[1 + i] * small[1 + i];
    }
    for (int i = 0; i < 4; ++i) small[11 + i] = small[i + 1] * small[i + 2];
    small[15] = small[1] * small[5];
    small[16] = small[2] * small[5];
    constexpr double knots[] = {1.1, 2., 2.7, 3.4, 4.2, 5.1, 6.2};
    std::array<double, 7> knot_weights;
    for (size_t k = 0; k < knot_weights.size(); ++k) {
        const double delta = (x[0] - knots[k]) / .57;
        knot_weights[k] = -.5 * delta * delta;
    }
    softmax(knot_weights);
    for (size_t k = 0; k < knot_weights.size(); ++k)
        for (size_t i = 0; i < small.size(); ++i)
            features[60 + k * 17 + i] = static_cast<float>(knot_weights[k] * small[i]);
    return base;
}

// ==========================================
// Function: Combine the isolated-source physical and empirical total flux estimates.
// Method: Apply a resolved-growth dependent calibration with a bounded adjustment,
//         then shrink the difference between the physical and empirical responses.
// ==========================================
double isolatedFlux(const Vector6& x, double anchor, double sigma, double physical) {
    std::array<float, 179> features;
    const double base = responseFeatures(x, features);
    float squared = 0.f;
    for (size_t i = 0; i < 5; ++i) {
        float growth = 0.f;
        for (size_t k = 0; k < 7; ++k) growth += features[60 + k * 17 + 1 + i];
        squared += growth * growth;
    }
    const float resolved = -std::expm1(-squared / .25f);
    const float prior_weight = static_cast<float>(1. - fit::physical_fraction) * resolved;
    const double prior = anchor * std::exp(std::clamp(base, -1.5, 2.5));
    const double low_base = physical + prior_weight * (prior - physical);
    const double correction = resolved * std::inner_product(features.begin(), features.end(),
                                                             fit::physical_coef, 0.);
    const double low = low_base * std::exp(std::clamp(correction, -fit::log_budget, fit::log_budget));
    const double emp_log = base + std::inner_product(features.begin(), features.end(),
                                                      fit::empirical_coef, 0.);
    const double empirical = anchor * std::exp(std::clamp(emp_log, -2.1, 2.7));
    const double scale = 1.5 * std::hypot(sigma, low);
    return low + .70 * scale * std::tanh((empirical - low) / scale);
}

// ==========================================
// Function: Compute the transition to the inner-growth estimator.
// Method: Interpolate the baseline log noise ratio and compare to the measured ratio.
// ==========================================
double sourceWeight(double anchor_snr, double ratio) {
    const double x = std::clamp(std::asinh(std::abs(anchor_snr)),
                                fit::reference_snr[0], fit::reference_snr[13]);
    const double* upper = std::lower_bound(fit::reference_snr + 1, fit::reference_snr + 14, x);
    const int i = static_cast<int>(upper - fit::reference_snr) - 1;
    const double t = (x - fit::reference_snr[i]) / (fit::reference_snr[i + 1] - fit::reference_snr[i]);
    const double baseline = std::exp(fit::reference_log_ratio[i]
                                     + t * (fit::reference_log_ratio[i + 1] - fit::reference_log_ratio[i]));
    const double excess_log = 2. * std::log(ratio / baseline) / .055;
    const double excess = .055 * (std::max(excess_log, 0.) + std::log1p(std::exp(-std::abs(excess_log))));
    const double raw = excess * excess / (excess * excess + fit::source_spec[1] * fit::source_spec[1]);
    return 1. - std::pow(std::clamp(1. - raw, 0., 1.), fit::source_spec[2]);
}

// ==========================================
// Function: Evaluate one frozen uncertainty chart.
// Method: Linearly interpolate along measured S/N, exterior growth and transition
//         weight. Clamp at the edges as in scipy.ndimage.map_coordinates(order=1).
// ==========================================
double intervalValue(int chart, const Vector6& x, double weight) {
    const std::array<double, 3> position = {
        std::clamp(2. * (x[0] + 2.), 0., 23.), std::clamp(4. + 1.6 * (x[3] + x[4] + x[5]), 0., 9.),
        std::clamp(3. * weight, 0., 3.)
    };
    const int lower[] = {std::min(22, int(position[0])), std::min(8, int(position[1])),
                         std::min(2, int(position[2]))};
    const double dx = position[0] - lower[0], dy = position[1] - lower[1], dz = position[2] - lower[2];
    double value = 0.;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            for (int k = 0; k < 2; ++k)
                value += (i ? dx : 1. - dx) * (j ? dy : 1. - dy) * (k ? dz : 1. - dz)
                       * fit::interval_grid[chart][lower[0] + i][lower[1] + j][lower[2] + k];
    return value;
}
} // namespace

// ==========================================
// Function: Infer a total flux and calibrated uncertainty from the 27 compressed values.
// Method: Reject ill-conditioned covariance, bound the isolated response using the
//         inner growth, then interpolate the three uncertainty outputs independently.
// ==========================================
Estimate infer(const std::array<double, 6>& readings, const std::array<double, 21>& covariance) {
    const Eigen::Map<const Vector6> y(readings.data());
    Matrix6 c;
    size_t element = 0;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j <= i; ++j) c(i, j) = c(j, i) = covariance[element++];
    if (!y.allFinite() || !c.allFinite()) return {};
    const Eigen::SelfAdjointEigenSolver<Matrix6> eigen(c, Eigen::EigenvaluesOnly);
    if (eigen.info() != Eigen::Success ||
        eigen.eigenvalues()[0] <= std::max(0., 1.e-11 * eigen.eigenvalues()[5])) return {};

    const double s1 = std::sqrt(c(0, 0)), s2 = std::sqrt(c(1, 1));
    const double snr = y[1] / s2;
    Vector6 x;
    x[0] = std::asinh(snr);
    const double growth_scale = std::hypot(y[1], 2. * s2);
    for (int i = 1; i < 6; ++i)
        x[i] = std::asinh((y[i] - y[i - 1]) / growth_scale / (i == 1 ? .22 : .20));
    const double isolated = isolatedFlux(x, y[1], s2, physicalFlux(y, c));
    static_assert(fit::source_spec[0] == 0., "nonzero native mix requires component response maps");
    const double sm = std::sqrt(.25 * (c(0, 0) + 2. * c(0, 1) + c(1, 1)));
    const double growth_sigma = std::sqrt(std::max(2. * (s1 * s1 + s2 * s2) - 4. * sm * sm,
                                                   1.e-9 * s2 * s2));
    const double growth = y[1] - y[0];
    const double significance = std::tanh(growth / (2. * growth_sigma));
    const double anchor = y[0] + 1.25 * growth * significance * significance;
    const double w = sourceWeight(snr, std::sqrt(c(5, 5)) / s2);
    const double cap = fit::source_spec[3] * std::hypot(s1, fit::source_spec[4] * anchor) / std::max(w, 1.e-12);
    const double flux = anchor + (1. - w) * (cap * std::tanh((isolated - anchor) / cap));
    const double norm = std::hypot(s2, .04 * y[1]);
    const double error = norm * intervalValue(2, x, w);
    const double lo = flux + norm * intervalValue(0, x, w);
    const double hi = flux + norm * intervalValue(1, x, w);
    if (!(std::isfinite(flux) && std::isfinite(error) && std::isfinite(lo) && std::isfinite(hi))) return {};
    return {true, flux, error, lo, hi};
}

} // namespace pofk
