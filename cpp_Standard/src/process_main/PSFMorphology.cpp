#include "process_main/PSFMorphology.hpp"
#include "LensingConfig.hpp"
#include "process_main/LinearSolve.hpp"
#include "process_main/PSFStarSelection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

namespace PSFModel {
namespace Internal {
namespace {

constexpr double missing = std::numeric_limits<double>::quiet_NaN();
constexpr int min_field_stars = 16;
constexpr int min_training_stars = LensingConfig::psf_type4_min_training;
constexpr double min_relative_size = LensingConfig::psf_type4_size_ratio;
constexpr int tile_count = 9;
constexpr int fit_iterations = 6;
constexpr int fit_block = 64;
constexpr double residual_floor = 1e-12;

// ==========================================
// Function: Compute a median without sorting the entire sample
// Method: Partition at the upper central element and average the middle pair
//         for even samples. Callers supply nonempty, finite work buffers.
// ==========================================
template<class Buffer>
double median(Buffer& values) {
    auto middle = values.begin() + values.size() / 2;
    std::nth_element(values.begin(), middle, values.end());
    if (values.size() % 2 == 1) return *middle;
    return 0.5 * (*middle + *std::max_element(values.begin(), middle));
}

// ==========================================
// Function: Estimate the upper residual limit for a frozen population
// Method: Use median + sigma * 1.4826 * MAD. Final classifications need a
//         measurable scatter; the intermediate bisquare fit also accepts
//         a positive residual scale when all training residuals coincide.
// ==========================================
double robustLimit(std::vector<double> values, bool require_scatter) {
    if (values.empty()) return missing;
    const double center = median(values);
    for (double& value : values) value = std::abs(value - center);
    const double mad = median(values);
    if (require_scatter && mad <= residual_floor) return missing;
    return center + LensingConfig::psf_morphology_sigma_cut * 1.4826 * mad;
}

// ==========================================
// Function: Ensure a held-out tile has two-dimensional field coverage
// Method: Require three occupied training tiles whose centres span a triangle.
//         The weighted star-coordinate design is checked separately at each fit.
// ==========================================
bool spansField(const std::array<bool, tile_count>& occupied) {
    for (int a = 0; a < tile_count; ++a) {
        if (!occupied[a]) continue;
        for (int b = a + 1; b < tile_count; ++b) {
            if (!occupied[b]) continue;
            for (int c = b + 1; c < tile_count; ++c) {
                if (occupied[c] && (b % 3 - a % 3) * (c / 3 - a / 3)
                                  != (b / 3 - a / 3) * (c % 3 - a % 3)) return true;
            }
        }
    }
    return false;
}

// ==========================================
// Function: Compare the two Fourier size measures to independent peers
// Method: A wider object has less integrated power at unit DC and fewer
//         pixels in the exp(-1) core. Keep the less extreme ratio, so both
//         measures must agree. Missing measurements cannot veto a source.
// ==========================================
double sizeRatio(const MorphologyCandidate& star, double power, double area) {
    if (!(power > 0.0 && area > 0.0 && star.full_power > 0.0 && star.core_area > 0.0)
        || !std::isfinite(power) || !std::isfinite(area)) return missing;
    return std::max(star.full_power / power, star.core_area / area);
}

// ==========================================
// Function: Tabulate Gaussian-weighted trace and ellipticity kernels
// Method: The legacy chi window is offset from zero frequency by one
//         pixel. Integrate only its central inscribed disc about the true
//         DC pixel. Express the Gaussian width in science-image pixels.
// ==========================================
std::vector<std::array<double, 4>> momentKernel() {
    constexpr int n = LensingConfig::ns;
    const auto window = getPSFChiWindow(n);
    const int center = n / 2;
    const int radius = std::min(center - window.first, window.last - center);
    const double scale = 2.0 * std::acos(-1.0) * LensingConfig::psf_type4_moment_sigma / n;
    std::vector<std::array<double, 4>> kernel;
    kernel.reserve(window.pixelCount());
    for (int y = window.first - center; y <= window.last - center; ++y) {
        for (int x = window.first - center; x <= window.last - center; ++x) {
            const double r2 = x * x + y * y;
            const double w = r2 < radius * radius ? std::exp(-0.5 * scale * scale * r2) : 0.0;
            kernel.push_back({w, w * r2, w * (x * x - y * y), w * 2.0 * x * y});
        }
    }
    return kernel;
}

// ==========================================
// Function: Compare continuous Fourier shape and extent against one template
// Method: Divide the trace by weighted flux and the two spin-2 moments by
//         the trace. Keep signed powers. Invalid moments supply no evidence.
// ==========================================
template<class T>
void scoreMoments(const std::vector<float>& power, const T* reference,
                  std::size_t target, int scale, MorphologyResult& result) {
    static const auto kernel = momentKernel();
    if (power.size() != kernel.size()) return;
    std::array<double, 4> a{}, b{};
    for (std::size_t i = 0; i < kernel.size(); ++i) {
        for (int j = 0; j < 4; ++j) {
            a[j] += power[i] * kernel[i][j];
            b[j] += reference[i] * kernel[i][j];
        }
    }
    if (!(a[0] > 0.0 && a[1] > 0.0 && b[0] > 0.0 && b[1] > 0.0)
        || std::hypot(a[2], a[3]) >= a[1] || std::hypot(b[2], b[3]) >= b[1]) return;
    const double ratio = (a[1] / a[0]) / (b[1] / b[0]);
    const double de = std::hypot(a[2] / a[1] - b[2] / b[1], a[3] / a[1] - b[3] / b[1]);
    if (!std::isfinite(ratio) || !std::isfinite(de)) return;
    result.moment_ratios[target][scale] = ratio;
    result.moment_delta_e[target][scale] = de;
}

// ==========================================
// Function: Measure candidate differences from their spatial neighbours
// Method: Exclude the target, select the nearest stars in physical pixels and
//         construct componentwise and pixelwise median reference templates.
// ==========================================
void localScores(const std::vector<MorphologyCandidate>& stars,
                 const std::vector<std::size_t>& valid,
                 MorphologyResult& result) {
    constexpr std::size_t k = LensingConfig::psf_morphology_neighbors;
    std::vector<std::pair<double, std::size_t>> distances;
    distances.reserve(valid.size());
    std::array<double, k> values;
    std::vector<float> reference(stars[valid.front()].chi_window->size());
    // Valid indices are in coordinate order, giving equidistant neighbours a
    // fixed tie-break even if candidates enter the selector in another order.
    for (const auto target : valid) {
        distances.clear();
        for (std::size_t pos = 0; pos < valid.size(); ++pos) {
            const auto other = valid[pos];
            if (target == other) continue;
            const double dx = stars[other].x - stars[target].x;
            const double dy = stars[other].y - stars[target].y;
            distances.emplace_back(dx * dx + dy * dy, pos);
        }
        if (distances.size() > k) {
            std::nth_element(distances.begin(), distances.begin() + k, distances.end());
        }
        std::array<const MorphologyCandidate*, k> near;
        for (std::size_t j = 0; j < k; ++j) near[j] = &stars[valid[distances[j].second]];
        for (std::size_t j = 0; j < k; ++j) values[j] = near[j]->e1;
        const double delta1 = stars[target].e1 - median(values);
        for (std::size_t j = 0; j < k; ++j) values[j] = near[j]->e2;
        result.scores[target][0] = std::hypot(delta1, stars[target].e2 - median(values));
        for (std::size_t j = 0; j < k; ++j) values[j] = near[j]->full_power;
        const double power = median(values);
        for (std::size_t j = 0; j < k; ++j) values[j] = near[j]->core_area;
        result.size_ratios[target][0] = sizeRatio(stars[target], power, median(values));
        for (std::size_t pixel = 0; pixel < reference.size(); ++pixel) {
            for (std::size_t j = 0; j < k; ++j) values[j] = (*near[j]->chi_window)[pixel];
            reference[pixel] = static_cast<float>(median(values));
        }
        const double score = normalizedChiDistance(*stars[target].chi_window, reference);
        if (std::isfinite(score)) result.scores[target][2] = score;
        scoreMoments(*stars[target].chi_window, reference.data(), target, 0, result);
    }
}

// ==========================================
// Function: Recheck a locally disputed size against the surviving neighbours
// Method: Freeze the two-scale residual decisions. In a clump of extended
//         objects the original neighbourhood may have an unreliable median.
//         Recompute just the two size medians after the confirmed removals.
// ==========================================
void confirmSizes(const std::vector<MorphologyCandidate>& stars,
                  const std::vector<std::size_t>& valid, MorphologyResult& result) {
    constexpr std::size_t k = LensingConfig::psf_morphology_neighbors;
    std::vector<std::pair<double, std::size_t>> distances;
    std::array<double, k> powers, areas;
    for (const auto i : valid) {
        auto& ratios = result.size_ratios[i];
        if (!(ratios[1] < min_relative_size)) continue;
        if (!result.rejected[i] && ratios[0] >= min_relative_size) {
            distances.clear();
            for (std::size_t pos = 0; pos < valid.size(); ++pos) {
                const auto j = valid[pos];
                if (i == j || result.rejected[j]) continue;
                const double dx = stars[i].x - stars[j].x, dy = stars[i].y - stars[j].y;
                distances.emplace_back(dx * dx + dy * dy, pos);
            }
            if (distances.size() >= k) {
                std::nth_element(distances.begin(), distances.begin() + k - 1, distances.end());
                for (std::size_t j = 0; j < k; ++j) {
                    const auto& peer = stars[valid[distances[j].second]];
                    powers[j] = peer.full_power;
                    areas[j] = peer.core_area;
                }
                ratios[0] = sizeRatio(stars[i], median(powers), median(areas));
            }
        }
        result.extended[i] = ratios[0] < min_relative_size;
    }
    for (auto i : valid) result.rejected[i] = result.rejected[i] || result.extended[i];
}

// ==========================================
// Function: Fit an affine field separately for ellipticity and power
// Method: Reweight stars by vector residuals and reuse one checked QR for all
//         components per iteration. Bound temporary storage for wide windows.
// ==========================================
bool fitField(const Eigen::MatrixXd& design, const Eigen::MatrixXd& observed,
              bool power, Eigen::MatrixXd& coefficients) {
    Eigen::VectorXd weights = Eigen::VectorXd::Ones(design.rows());
    coefficients.resize(3, observed.cols());
    for (int pass = 0; pass < fit_iterations; ++pass) {
        const Eigen::VectorXd roots = weights.array().sqrt();
        LinearSolve::LeastSquaresQR solver;
        LinearSolve::SolveDiagnostics diagnostics;
        if (solver.factorize(roots.asDiagonal() * design, diagnostics)
            != LinearSolve::SolveStatus::Normal) return false;

        Eigen::VectorXd squares = Eigen::VectorXd::Zero(design.rows());
        Eigen::VectorXd flux = Eigen::VectorXd::Zero(design.rows());
        for (Eigen::Index col = 0; col < observed.cols(); col += fit_block) {
            const auto width = std::min<Eigen::Index>(fit_block, observed.cols() - col);
            const auto data = observed.middleCols(col, width);
            const Eigen::MatrixXd rhs = roots.asDiagonal() * data;
            Eigen::MatrixXd block;
            if (solver.solve(rhs, block) != LinearSolve::SolveStatus::Normal) return false;
            coefficients.middleCols(col, width) = block;
            if (pass + 1 < fit_iterations) {
                const Eigen::MatrixXd predicted = design * block;
                squares += (data - predicted).rowwise().squaredNorm();
                if (power) flux += 0.5 * (data + predicted).rowwise().sum();
            }
        }
        if (pass + 1 == fit_iterations) break;
        if (power) {
            if ((flux.array() <= 0.0).any()) return false;
            squares.array() /= flux.array();
        }
        if (!squares.allFinite()) return false;
        const Eigen::VectorXd residuals = squares.cwiseSqrt();
        const double limit = robustLimit(
            std::vector<double>(residuals.data(), residuals.data() + residuals.size()), false);
        if (limit <= residual_floor) break;
        weights = (1.0 - (residuals.array() / limit).min(1.0).square()).square();
        if ((weights.array() > 0.0).count() < 8) return false;
    }
    return true;
}

// ==========================================
// Function: Predict the PSF of each tile from the remaining CCD area
// Method: Fit two separate robust affine fields on the training stars only.
//         Measure Euclidean ellipticity or signed-flux normalized power residuals.
// ==========================================
void fieldScores(const std::vector<MorphologyCandidate>& stars,
                 const std::vector<std::size_t>& valid, double width, double height,
                 MorphologyResult& result) {
    const std::size_t pixels = stars[valid.front()].chi_window->size();
    Eigen::MatrixXd design(valid.size(), 3);
    std::vector<int> tiles(valid.size());
    for (std::size_t i = 0; i < valid.size(); ++i) {
        const auto& star = stars[valid[i]];
        const double x = star.x / width, y = star.y / height;
        design.row(i) << 1.0, 2.0 * x - 1.0, 2.0 * y - 1.0;
        tiles[i] = std::min(2, static_cast<int>(3 * x))
                 + 3 * std::min(2, static_cast<int>(3 * y));
    }
    for (int tile = 0; tile < tile_count; ++tile) {
        std::vector<std::size_t> train, test;
        std::array<bool, tile_count> occupied{};
        for (std::size_t i = 0; i < valid.size(); ++i) {
            if (tiles[i] == tile) test.push_back(i);
            else {
                train.push_back(i);
                occupied[tiles[i]] = true;
            }
        }
        if (test.empty() || train.size() < min_training_stars || !spansField(occupied)) continue;
        std::vector<double> powers, areas;
        for (auto i : train) {
            powers.push_back(stars[valid[i]].full_power);
            areas.push_back(stars[valid[i]].core_area);
        }
        const double power_level = median(powers), area_level = median(areas);
        for (auto i : test) {
            result.size_ratios[valid[i]][1] = sizeRatio(stars[valid[i]], power_level, area_level);
        }
        Eigen::MatrixXd train_design(train.size(), 3);
        for (std::size_t row = 0; row < train.size(); ++row) {
            train_design.row(row) = design.row(train[row]);
        }
        for (bool power : {false, true}) {
            const std::size_t channels = power ? pixels : 2;
            Eigen::MatrixXd observed(train.size(), channels);
            for (std::size_t row = 0; row < train.size(); ++row) {
                const auto& star = stars[valid[train[row]]];
                if (power) observed.row(row) = Eigen::Map<const Eigen::RowVectorXf>(
                    star.chi_window->data(), pixels).cast<double>();
                else observed.row(row) << star.e1, star.e2;
            }
            Eigen::MatrixXd coefficients;
            if (!fitField(train_design, observed, power, coefficients)) continue;
            for (const auto i : test) {
                const auto& star = stars[valid[i]];
                const Eigen::RowVectorXd predicted = design.row(i) * coefficients;
                double residual;
                if (power) {
                    const auto data = Eigen::Map<const Eigen::RowVectorXf>(
                        star.chi_window->data(), pixels).cast<double>();
                    const double flux = 0.5 * (data + predicted).sum();
                    residual = flux > 0.0 ? std::sqrt((data - predicted).squaredNorm() / flux)
                                          : missing;
                    if (std::isfinite(residual)) {
                        scoreMoments(*star.chi_window, predicted.data(), valid[i], 1, result);
                    }
                } else {
                    residual = std::hypot(star.e1 - predicted(0), star.e2 - predicted(1));
                }
                if (std::isfinite(residual)) result.scores[valid[i]][power ? 3 : 1] = residual;
            }
        }
    }
}

} // namespace

// ==========================================
// Function: Assign bounded reliability to the final Type 4 sample
// Method: Combine a fractional floor with a term proportional to SNR^-2.
//         Normalize to mean one. Shrink deviations from one as needed so
//         (sum w)^2 / sum(w^2) stays at least nstar_min_local. Legacy
//         candidates without SNR information use equal weights as a group.
// ==========================================
std::vector<double> type4FitWeights(const std::vector<double>& snr) {
    constexpr double scale = LensingConfig::psf_type4_snr_scale * LensingConfig::SNR_PSF;
    constexpr double minimum = LensingConfig::nstar_min_local;
    const double n = static_cast<double>(snr.size());
    if (scale == 0.0 || n <= minimum) return {};
    std::vector<double> weights;
    weights.reserve(snr.size());
    double sum = 0.0;
    for (double s : snr) {
        if (!(s > 0.0) || !std::isfinite(s)) return {};
        const double ratio = scale / std::max(s, LensingConfig::SNR_PSF);
        weights.push_back(1.0 / (1.0 + ratio * ratio));
        sum += weights.back();
    }
    double spread = 0.0;
    for (auto& w : weights) {
        w *= n / sum;
        spread += (w - 1.0) * (w - 1.0);
    }
    const double limit = n * (n / minimum - 1.0);
    if (spread > limit) {
        const double shrink = std::sqrt(limit / spread);
        for (auto& w : weights) w = 1.0 + shrink * (w - 1.0);
    }
    return weights;
}

// ==========================================
// Function: Recover stars rejected through disagreements with other outliers
// Method: Freeze the first-pass majority. When a few bad objects exceed
//         the global fraction budget for an entire CCD, require at least
//         three quarters of the CCD to show strong pairwise consistency
//         before attempting the same independent local test. Exclude the
//         target itself, and never add recovered objects to the voter set.
// ==========================================
std::size_t recoverType4Peers(const std::vector<MorphologyCandidate>& candidates,
                             double pair_cut, std::vector<bool>& selected,
                             const std::vector<double>& fractions) {
    const auto n = candidates.size();
    if (selected.size() != n || fractions.size() != n || n < min_field_stars
        || !std::isfinite(pair_cut) || pair_cut <= 0.0
        || LensingConfig::psf_morphology_neighbors < min_training_stars) return 0;
    const auto usable = [&](std::size_t i) {
        const auto& s = candidates[i];
        return fractions[i] >= 0.0 && fractions[i] <= 1.0 && s.chi_window && !s.chi_window->empty()
            && std::isfinite(s.x) && std::isfinite(s.y) && std::isfinite(s.e1) && std::isfinite(s.e2)
            && std::isfinite(s.full_power) && s.full_power > 0.0
            && std::isfinite(s.core_area) && s.core_area > 0.0;
    };
    std::vector<std::size_t> core;
    for (std::size_t i = 0; i < n; ++i) {
        if (selected[i] && usable(i)) core.push_back(i);
    }
    if (core.size() < min_training_stars || 2 * core.size() <= n) {
        core.clear();
        for (std::size_t i = 0; i < n; ++i) {
            if (usable(i) && fractions[i] <= LensingConfig::psf_type4_peer_bad_fraction) {
                core.push_back(i);
            }
        }
        if (4 * core.size() < 3 * n || core.size() <= min_training_stars) return 0;
    }
    std::vector<std::tuple<double, double, double, std::size_t>> distances;
    distances.reserve(core.size());
    std::vector<double> values;
    std::size_t recovered = 0;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto& target = candidates[i];
        if (selected[i] || !usable(i)) continue;
        distances.clear();
        for (auto j : core) {
            if (i == j) continue;
            const auto& peer = candidates[j];
            const double dx = target.x - peer.x, dy = target.y - peer.y;
            distances.emplace_back(dx * dx + dy * dy, peer.x, peer.y, j);
        }
        const auto k = std::min<std::size_t>(distances.size(), LensingConfig::psf_morphology_neighbors);
        if (k < min_training_stars) continue;
        values.resize(k);
        if (distances.size() > k) {
            std::nth_element(distances.begin(), distances.begin() + k, distances.end());
        }
        const auto peerMedian = [&](double MorphologyCandidate::*member) {
            for (std::size_t j = 0; j < k; ++j) {
                values[j] = candidates[std::get<3>(distances[j])].*member;
            }
            return median(values);
        };
        const double power = peerMedian(&MorphologyCandidate::full_power);
        const double area = peerMedian(&MorphologyCandidate::core_area);
        if (!(power > 0 && area > 0
              && std::abs(target.full_power / power - 1.0) <= LensingConfig::psf_type4_peer_size
              && std::abs(target.core_area / area - 1.0) <= LensingConfig::psf_type4_peer_size)) continue;
        const double de1 = target.e1 - peerMedian(&MorphologyCandidate::e1);
        const double de2 = target.e2 - peerMedian(&MorphologyCandidate::e2);
        if (!(std::hypot(de1, de2) <= LensingConfig::psf_type4_peer_e)) continue;
        bool agrees = true;
        for (std::size_t j = 0; j < k; ++j) {
            const auto* window = candidates[std::get<3>(distances[j])].chi_window;
            if (!window || !(normalizedChiDistance(*target.chi_window, *window) <= pair_cut)) {
                agrees = false;
                break;
            }
        }
        if (agrees) {
            selected[i] = true;
            ++recovered;
        }
    }
    return recovered;
}

// ==========================================
// Function: Evaluate spatial morphology before committing Type 4 survivors
// Method: Calibrate local and held-out residuals on the frozen CCD sample;
//         only a like-feature confirmation may change a candidate's membership.
// ==========================================
MorphologyResult checkType4Morphology(const std::vector<MorphologyCandidate>& candidates,
                                      double ccd_width, double ccd_height) {
    const std::array<double, 4> unavailable{missing, missing, missing, missing};
    const std::vector<std::array<double, 2>> unscored(candidates.size(), {missing, missing});
    MorphologyResult result{std::vector<std::array<double, 4>>(candidates.size(), unavailable),
                            unavailable, std::vector<bool>(candidates.size(), false), "OK",
                            unscored, std::vector<bool>(candidates.size(), false), unscored, unscored,
                            std::vector<bool>(candidates.size(), false)};
    if (!std::isfinite(ccd_width) || !std::isfinite(ccd_height)
        || ccd_width <= 0.0 || ccd_height <= 0.0) {
        result.status = "INVALID_CCD_DIMENSIONS";
        return result;
    }
    std::vector<std::size_t> valid;
    std::size_t pixels = 0;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto& star = candidates[i];
        if (!(star.x >= 0 && star.x <= ccd_width && star.y >= 0 && star.y <= ccd_height)
            || !std::isfinite(star.e1) || !std::isfinite(star.e2)
            || !star.chi_window || star.chi_window->empty()
            || !std::all_of(star.chi_window->begin(), star.chi_window->end(),
                            [](float value) { return std::isfinite(value); })) continue;
        if (pixels != 0 && pixels != star.chi_window->size()) {
            result.status = "INCONSISTENT_WINDOWS";
            return result;
        }
        pixels = star.chi_window->size();
        valid.push_back(i);
    }
    if (valid.size() <= LensingConfig::psf_morphology_neighbors || valid.size() < min_field_stars) {
        result.status = "INSUFFICIENT_STARS";
        return result;
    }
    std::sort(valid.begin(), valid.end(), [&](std::size_t i, std::size_t j) {
        const auto& a = candidates[i];
        const auto& b = candidates[j];
        if (a.x != b.x) return a.x < b.x;
        if (a.y != b.y) return a.y < b.y;
        if (a.e1 != b.e1) return a.e1 < b.e1;
        if (a.e2 != b.e2) return a.e2 < b.e2;
        return *a.chi_window < *b.chi_window;
    });
    localScores(candidates, valid, result);
    fieldScores(candidates, valid, ccd_width, ccd_height, result);
    bool has_field_score = false;
    for (int s = 0; s < 4; ++s) {
        std::vector<double> finite;
        for (const auto& scores : result.scores) {
            if (std::isfinite(scores[s])) finite.push_back(scores[s]);
        }
        if ((s == 1 || s == 3) && !finite.empty()) has_field_score = true;
        if (finite.size() >= min_field_stars) result.cuts[s] = robustLimit(std::move(finite), true);
    }
    int fully_scored = 0;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto& scores = result.scores[i];
        const auto& cuts = result.cuts;
        // A resolved asymmetric source has both smaller radial power
        // extent and a different orientation or axis ratio. Compare with
        // both predictions before applying the veto to a single star.
        const auto& ratios = result.moment_ratios[i];
        const auto& de = result.moment_delta_e[i];
        result.compact_outlier[i] = ratios[0] < LensingConfig::psf_type4_moment_ratio
                                 && ratios[1] < LensingConfig::psf_type4_moment_ratio
                                 && de[0] > LensingConfig::psf_type4_moment_e
                                 && de[1] > LensingConfig::psf_type4_moment_e;
        result.rejected[i] = (scores[0] > cuts[0] && scores[1] > cuts[1])
                          || (scores[2] > cuts[2] && scores[3] > cuts[3])
                          || result.compact_outlier[i];
        if (std::all_of(scores.begin(), scores.end(), [](double v) { return std::isfinite(v); })) {
            ++fully_scored;
        }
    }
    confirmSizes(candidates, valid, result);
    if (!has_field_score) result.status = "INSUFFICIENT_FIELD_COVERAGE";
    else if ((!std::isfinite(result.cuts[0]) || !std::isfinite(result.cuts[1]))
          && (!std::isfinite(result.cuts[2]) || !std::isfinite(result.cuts[3]))) {
        result.status = "UNCALIBRATED_RESIDUALS";
    } else if (static_cast<std::size_t>(fully_scored) < candidates.size()
               || !std::all_of(result.cuts.begin(), result.cuts.end(),
                               [](double v) { return std::isfinite(v); })) {
        result.status = "PARTIAL_COVERAGE";
    }
    return result;
}

} // namespace Internal
} // namespace PSFModel
