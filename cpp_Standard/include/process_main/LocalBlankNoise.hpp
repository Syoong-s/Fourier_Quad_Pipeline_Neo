#ifndef FQ_LOCAL_BLANK_NOISE_HPP
#define FQ_LOCAL_BLANK_NOISE_HPP

#include "LensingConfig.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace SourceExtractor {

// ==========================================
// Class: Estimate Stage 3 detection and blank-transfer noise amplitudes
// Method: Work in Stage 1 sigma units. Predict the residual scatter from
//         surrounding sky, withholding both images from the local estimates
//         and the calibration of the prediction. All coordinates are zero-based.
// ==========================================
class LocalBlankNoise {
public:
    static constexpr int first_ring = 2;
    static constexpr int last_ring = 3;
    // Both the shell prediction and interpolation are convex combinations
    // of these bounded tile residuals and the uncorrected plane.
    static constexpr double maximum_residual = .25;

private:
    static constexpr int tile = std::max(8, LensingConfig::ns / 4);
    static constexpr int core = std::max(1, LensingConfig::ns_2 / tile);
    // Allow half a tile for snapping the centre. Neither the target nor
    // the nearest blank may contribute pixels to either estimate.
    static constexpr int hole = (LensingConfig::nl_2 + tile / 2 + tile - 1) / tile;
    static constexpr int outer = std::min(2 * hole,
        (first_ring * LensingConfig::nl - LensingConfig::nl_2 - tile / 2) / tile);
    static constexpr int guard = last_ring * LensingConfig::nl + LensingConfig::nl_2
                               + outer * tile + tile / 2;

    // ==========================================
    // Structure: Accumulate residual widths over complete sky tiles
    // Method: A rectangular sum contains the first two moments and coverage.
    // ==========================================
    struct Sky {
        double sum = 0., squares = 0.;
        int count = 0;

        // ==========================================
        // Function: Combine non-overlapping sky contributions
        // Method: Sum the sample counts and both raw moments.
        // ==========================================
        Sky operator+(const Sky& b) const {
            return {sum + b.sum, squares + b.squares, count + b.count};
        }
        // ==========================================
        // Function: Remove an inner region from a larger sky sample
        // Method: Difference counts and both moments of nested samples.
        // ==========================================
        Sky operator-(const Sky& b) const {
            return {sum - b.sum, squares - b.squares, count - b.count};
        }
    };

    // ==========================================
    // Structure: Learn how well neighbouring sky predicts withheld sky
    // Method: Regress disjoint core widths on shell widths. Only a change
    //         relative to the common plane is transferred between locations.
    // ==========================================
    struct Fit {
        static constexpr int min_samples = 32;
        double sx = 0., sy = 0., sxx = 0., sxy = 0., syy = 0.;
        int count = 0;

        // ==========================================
        // Function: Accumulate a central and surrounding width pair
        // Method: Use equal weights for every well-covered location.
        // ==========================================
        void add(double x, double y) {
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            syy += y * y;
            ++count;
        }

        // ==========================================
        // Function: Withhold complete rows from the regression
        // Method: Subtract the moments of the excluded training strip.
        // ==========================================
        Fit operator-(const Fit& b) const {
            return {sx - b.sx, sy - b.sy, sxx - b.sxx, sxy - b.sxy, syy - b.syy, count - b.count};
        }

        // ==========================================
        // Function: Shrink the correction toward the Stage 1 plane
        // Method: Subtract two nominal slope errors and bound the result.
        //         Neighbouring shells overlap, so this is a regularizer.
        // ==========================================
        double gain() const {
            if (count < min_samples) return 0.;
            const double xx = sxx - sx * sx / count;
            const double yy = syy - sy * sy / count;
            const double xy = sxy - sx * sy / count;
            if (!(xx > 0. && xy > 0.)) return 0.;
            const double slope = xy / xx;
            const double error = std::sqrt(std::max(0., yy - xy * slope) / ((count - 2) * xx));
            return std::clamp(slope - 2. * error, 0., 1.);
        }

        // ==========================================
        // Function: Score a correction calibrated on disjoint sky
        // Method: Return the reduction in squared error relative to unit width.
        // ==========================================
        double improvement(double g) const {
            return 2. * g * sxy - g * g * sxx;
        }
    };

    // ==========================================
    // Structure: Keep each amplifier's sky and prediction weights independent
    // Method: Integrate sky-tile moments and cache one calibration per target row.
    // ==========================================
    struct Amplifier {
        int start = 0, cols = 0, rows = 0;
        std::vector<Sky> grid;
        std::vector<double> gains;
        std::vector<float> detection;

        // ==========================================
        // Function: Read a square centred on a tile boundary
        // Method: Clip the rectangle at amplifier edges and use four prefix sums.
        // ==========================================
        Sky square(int x, int y, int radius) const {
            const int x1 = std::clamp(x - radius, 0, cols);
            const int x2 = std::clamp(x + radius, 0, cols);
            const int y1 = std::clamp(y - radius, 0, rows) * (cols + 1);
            const int y2 = std::clamp(y + radius, 0, rows) * (cols + 1);
            return (grid[y2 + x2] - grid[y2 + x1]) - (grid[y1 + x2] - grid[y1 + x1]);
        }

        // ==========================================
        // Function: Calibrate the broad shell without using either stamp
        // Method: Withhold all training rows that could intersect the
        //         expanded target or any possible blank. Prefix statistics
        //         allow the same gain to be used on both sides of a pair.
        // ==========================================
        void calibrate(bool forDetection) {
            std::vector<Fit> prefix(rows + 1);
            // Neither validation half may use sky from the other half.
            std::vector<Fit> left, right;
            if (forDetection) {
                left.resize(rows + 1);
                right.resize(rows + 1);
            }
            for (int y = 0; y < rows; ++y) {
                Fit& fit = prefix[y + 1];
                fit = prefix[y];
                if (forDetection) {
                    left[y + 1] = left[y];
                    right[y + 1] = right[y];
                }
                if (y % (2 * core) != core || y + core > rows) continue;
                for (int x = core; x + core <= cols; x += 2 * core) {
                    const Sky centre = square(x, y, core);
                    const Sky shell = square(x, y, outer) - square(x, y, hole);
                    if (centre.count < 2 * core * core
                        || shell.count < 2 * (outer * outer - hole * hole)) continue;
                    const double predictor = shell.sum / shell.count;
                    const double measured = centre.sum / centre.count;
                    fit.add(predictor, measured);
                    if (forDetection && x + outer <= cols / 2) left[y + 1].add(predictor, measured);
                    if (forDetection && x - outer >= cols / 2) right[y + 1].add(predictor, measured);
                }
            }
            gains.resize(rows + 2);
            if (forDetection) detection.resize((rows + 2) * (cols + 2), 1.f);
            for (int row = 0; row < static_cast<int>(gains.size()); ++row) {
                const int lo = std::clamp(row - guard / tile, 0, rows);
                const int hi = std::min(rows, row + guard / tile + 1);
                gains[row] = (prefix.back() - (prefix[hi] - prefix[lo])).gain();
                if (!forDetection) continue;
                const Fit a = left.back() - (left[hi] - left[lo]);
                const Fit b = right.back() - (right[hi] - right[lo]);
                const bool supported = a.count >= Fit::min_samples && b.count >= Fit::min_samples &&
                    a.improvement(b.gain()) + b.improvement(a.gain()) > 0.;
                // Weak, broad changes need predictive support on held-out sky.
                // The independent near-shell significance test remains available.
                const double g = supported ? gains[row] : 0.;
                for (int col = 0; col < cols + 2; ++col)
                    detection[row * (cols + 2) + col] = static_cast<float>(factor(col, row, g));
            }
        }

        // ==========================================
        // Function: Estimate residual sky width around a grid node
        // Method: Combine a calibrated broad prediction with strong nearby
        //         evidence. The central hole is common to both estimates.
        // ==========================================
        double factor(int col, int row, double gain) const {
            const Sky skip = square(col, row, hole);
            const Sky shell = square(col, row, outer) - skip;
            if (shell.count < outer * outer - hole * hole) return 1.;
            double correction = gain * shell.sum / shell.count;
            const Sky near = square(col, row, hole + 1) - skip;
            if (near.count >= 2 * (2 * hole + 1)) {
                const double d = near.sum / near.count;
                const double scatter = (near.squares - near.sum * d) / (near.count - 1);
                // Allow at least the sampling variance of a Gaussian tile width.
                const double variance = std::max(scatter, .5 / (tile * tile - 1)) / near.count;
                const double limit2 = 16. * variance;
                if (d * d > limit2) correction += (d - correction) * (1. - limit2 / (d * d));
            }
            return 1. + correction;
        }
    };

    std::array<Amplifier, 2> amps;
    int split_at = 0, width = 0, height = 0;

    // ==========================================
    // Function: Measure scatter on a small patch of normalized sky
    // Method: Keep only finite sky pixels outside detected islands. Reject
    //         bright wings and large excursions, subtract the cell mean and
    //         bound each tile's influence on the two surrounding shells.
    // ==========================================
    static Sky sample(int nx, int x, int y, const std::vector<float>& norm,
                      const std::vector<int>& weight) {
        double sum = 0., squares = 0.;
        int n = 0;
        for (int j = 0; j < tile; ++j) {
            const auto offset = static_cast<std::size_t>(y + j) * nx + x;
            for (int i = 0; i < tile; ++i) {
                const double v = norm[offset + i];
                if (weight[offset + i] != 1 || !(std::abs(v) < 4.)) continue;
                ++n;
                sum += v;
                squares += v * v;
            }
        }
        if (4 * n < 3 * tile * tile || std::abs(sum) > .5 * n) return {};
        const double variance = (squares - sum * sum / n) / (n - 1);
        if (!(variance > 0.)) return {};
        const double d = std::clamp(std::sqrt(variance) - 1., -maximum_residual, maximum_residual);
        return {d, d * d, 1};
    }

public:
    // ==========================================
    // Function: Build the shared background model once per CCD
    // Method: Integrate tile widths in a compact grid per amplifier. Missing
    //         tiles and incomplete boundary cells have zero statistical weight.
    // ==========================================
    void build(int nx, int ny, int split, const std::vector<float>& norm,
               const std::vector<int>& weight, bool forDetection = false) {
        amps = {};
        width = height = 0;
        if (outer <= hole || (split != 1 && split != 2) || nx < split || ny < 1
            || norm.size() != weight.size() || norm.size() != static_cast<std::size_t>(nx) * ny) return;
        width = nx;
        height = ny;
        split_at = split == 2 ? nx / 2 : nx;
        for (int k = 0; k < split; ++k) {
            auto& amp = amps[k];
            amp.start = k ? split_at : 0;
            amp.cols = ((k ? nx : split_at) - amp.start) / tile;
            amp.rows = ny / tile;
            amp.grid.resize(static_cast<std::size_t>(amp.rows + 1) * (amp.cols + 1));
            for (int y = 0; y < amp.rows; ++y) {
                Sky line;
                for (int x = 0; x < amp.cols; ++x) {
                    line = line + sample(nx, amp.start + x * tile, y * tile, norm, weight);
                    const int i = y * (amp.cols + 1) + x + 1;
                    amp.grid[i + amp.cols + 1] = amp.grid[i] + line;
                }
            }
            amp.calibrate(forDetection);
        }
    }

    // ==========================================
    // Function: Read a smooth detection factor at a zero-based CCD pixel
    // Method: Interpolate adjacent grid nodes within one amplifier. The
    //         padded end nodes use clipped sky, even for partial edge tiles.
    // ==========================================
    float detectionFactor(int x, int y) const {
        if (x < 0 || x >= width || y < 0 || y >= height) return 1.f;
        const auto& amp = amps[x >= split_at];
        if (amp.detection.empty()) return 1.f;
        const int localX = x - amp.start;
        const int stride = amp.cols + 2;
        const auto* p = amp.detection.data() + (y / tile) * stride + localX / tile;
        const double u = (localX % tile) / double(tile);
        const double v = (y % tile) / double(tile);
        const double a = (1. - v) * p[0] + v * p[stride];
        const double b = (1. - v) * p[1] + v * p[stride + 1];
        return static_cast<float>((1. - u) * a + u * b);
    }

    // ==========================================
    // Function: Predict the background sigma in science units at a given cutout
    // Method: Use the broad shell for spatially coherent changes. A strong
    //         independent signal in the nearest shell can recover a localized
    //         change even if distant calibration cells see a uniform sky.
    // ==========================================
    double adjust(int x, int y, int source_y, double plane) const {
        if (x < 0 || x >= width || y < 0 || y >= height || source_y < 0 || source_y >= height)
            return plane;
        const auto& amp = amps[x >= split_at];
        const int col = (x - amp.start + tile / 2) / tile;
        const int row = (y + tile / 2) / tile;
        const double gain = amp.gains[(source_y + tile / 2) / tile];
        return plane * amp.factor(col, row, gain);
    }
};

// ==========================================
// Structure: Keep source-detection and noise-stamp amplitudes distinct
// Method: Keep the fitted plane intact when calibrating local amplitudes.
// ==========================================
struct StampNoise {
    std::vector<float> plane;
    LocalBlankNoise local;
};
} // namespace SourceExtractor
#endif
