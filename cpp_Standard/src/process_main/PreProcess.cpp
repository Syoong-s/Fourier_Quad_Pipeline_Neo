#include "process_main/PreProcess.hpp"
#include "process_main/PreProcessLegacy.hpp"
#include "process_main/ProcessMainState.hpp"
#include "general/OutputLayout.hpp"
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "pathconfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/Astrometry.hpp"
#include "process_main/ImageProcessing.hpp"
#include "general/NumericalRecipes.hpp"
#include <Eigen/Dense>
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <array>
#include <limits>
#include <utility>

// Global/extern variables representing exposure filenames list (defined in main.cpp)

namespace PreProcess {

    namespace {
        // ==========================================
        // Function: Normalize a sub-region onto [-1,1]x[-1,1] for polynomial fitting
        // Method: Build the affine map (p - mid) / half from the F77 one-based inclusive
        //         bounds [x_start+1, x_end] x [y_start+1, y_end], so the monomial basis stays
        //         well conditioned on every amplifier instead of only on the one nearest the origin.
        // Note:   numerical_fix F1/F2. The legacy code multiplied the ABSOLUTE pixel index by a
        //         single ratio 1/max(dx,dy); on the second amplifier that placed x in [0.275,0.470]
        //         where {1,x,x^2} are nearly collinear (cond(A^T A)=2.0e9, eps32*cond=235).
        //         The tensor-product monomial span is invariant under an affine change of x and of
        //         y, so the fitted surface is unchanged in exact arithmetic; only the conditioning
        //         improves (cond(A^T A) drops to 5.3e2).
        // ==========================================
        struct SubRegionFrame {
            double x_mid = 0.0;
            double y_mid = 0.0;
            double x_half_inv = 0.0;
            double y_half_inv = 0.0;

            SubRegionFrame(int x_start, int x_end, int y_start, int y_end) {
                x_mid = 0.5 * (static_cast<double>(x_start + 1) + static_cast<double>(x_end));
                y_mid = 0.5 * (static_cast<double>(y_start + 1) + static_cast<double>(y_end));
                x_half_inv = 2.0 / static_cast<double>(std::max(x_end - x_start - 1, 1));
                y_half_inv = 2.0 / static_cast<double>(std::max(y_end - y_start - 1, 1));
            }

            // Map a zero-based pixel index to the normalized frame (the +1 restores F77 indexing).
            double normX(int i) const { return (static_cast<double>(i + 1) - x_mid) * x_half_inv; }
            double normY(int j) const { return (static_cast<double>(j + 1) - y_mid) * y_half_inv; }
        };

        struct SigPlane {
            double a = 0.0;
            double b = 0.0;
            double c = 0.0;
        };

        // ==========================================
        // Function: Compute a deterministic median of a finite sample
        // Method: Partition once and average the two central values for an even count.
        // ==========================================
        double medianValue(std::vector<double>& values) {
            const auto middle = values.begin() + values.size() / 2;
            std::nth_element(values.begin(), middle, values.end());
            if (values.size() % 2 != 0) return *middle;
            return 0.5 * (*middle + *std::max_element(values.begin(), middle));
        }

        // ==========================================
        // Function: Place a regular bin edge at the nearest pixel boundary
        // Method: Round the fractional position once so a remainder does
        //         not systematically shift sky and noise samples to one side.
        // ==========================================
        int binEdge(int i, int length, int bins) {
            return static_cast<int>((static_cast<long long>(i) * length + bins / 2) / bins);
        }

        // ==========================================
        // Function: Re-estimate block sky levels around a preliminary smooth surface
        // Method: Clip both tails after subtracting a smooth pilot. Grow the
        //         exclusion across cell boundaries within this amplifier only.
        //         Evaluate the surface at each surviving pixel centroid. The
        //         private exclusion never propagates into the science mask.
        // ==========================================
        std::vector<Point3D> refineSkyBlocks(
            int x_start, int x_end, int y_start, int y_end, int nx, int nbx, int nby,
            const std::vector<float>& image, const std::vector<int>& weight,
            const std::vector<double>& xs, const std::vector<double>& ys,
            int nct, int ncx, const std::vector<double>& pilot, double& noise) {
            const UniversalUtils::PolynomialGridBasis basis(xs, ys, nct, ncx);
            std::vector<Point3D> points;
            const int width = x_end - x_start, height = y_end - y_start;
            constexpr int radius = LensingConfig::bg_refine_radius;
            std::vector<float> residuals(static_cast<std::size_t>(width) * height);
            std::vector<unsigned char> excluded(residuals.size());
            std::vector<double> sample, widths, limits(nbx * nby, -1.);
            for (int by = 0; by < nby; ++by) {
                const int y0 = binEdge(by, height, nby), y1 = binEdge(by + 1, height, nby);
                for (int bx = 0; bx < nbx; ++bx) {
                    const int x0 = binEdge(bx, width, nbx), x1 = binEdge(bx + 1, width, nbx);
                    const int area = (x1 - x0) * (y1 - y0);
                    sample.clear();
                    for (int y = y0; y < y1; ++y) {
                        for (int x = x0; x < x1; ++x) {
                            const int index = (y_start + y) * nx + x_start + x;
                            const int local = y * width + x;
                            if (weight[index] <= 0 || !std::isfinite(image[index])) {
                                excluded[local] = 1;
                                continue;
                            }
                            residuals[local] = static_cast<float>(image[index] - basis.evaluate(x, y, pilot));
                            sample.push_back(residuals[local]);
                        }
                    }
                    if (sample.size() < LensingConfig::bg_min_block_pixels
                        || sample.size() < area * LensingConfig::bg_min_valid_frac) continue;
                    const double center = medianValue(sample);
                    for (double& value : sample) value = std::abs(value - center);
                    const double limit = LensingConfig::bg_refine_sigma * 1.4826 * medianValue(sample);
                    if (!std::isfinite(limit)) continue;
                    limits[by * nbx + bx] = limit;
                    for (int y = y0; y < y1; ++y) {
                        for (int x = x0; x < x1; ++x) {
                            const int local = y * width + x;
                            // A neighboring seed can already be in a grown
                            // mask. It must still grow its own full footprint.
                            if ((excluded[local] & 1) != 0
                                || std::abs(residuals[local] - center) <= limit) continue;
                            for (int yy = std::max(0, y - radius); yy <= std::min(height - 1, y + radius); ++yy) {
                                for (int xx = std::max(0, x - radius); xx <= std::min(width - 1, x + radius); ++xx) {
                                    excluded[yy * width + xx] |= 2;
                                }
                            }
                        }
                    }
                }
            }
            for (int by = 0; by < nby; ++by) {
                const int y0 = binEdge(by, height, nby), y1 = binEdge(by + 1, height, nby);
                for (int bx = 0; bx < nbx; ++bx) {
                    const double limit = limits[by * nbx + bx];
                    if (limit < 0.) continue;
                    const int x0 = binEdge(bx, width, nbx), x1 = binEdge(bx + 1, width, nbx);
                    const int area = (x1 - x0) * (y1 - y0);
                    int count = 0;
                    double sx = 0.0, sy = 0.0, sum = 0.0;
                    for (int y = y0; y < y1; ++y) {
                        for (int x = x0; x < x1; ++x) {
                            const int local = y * width + x;
                            if (excluded[local]) continue;
                            sx += xs[x];
                            sy += ys[y];
                            sum += residuals[local];
                            ++count;
                        }
                    }
                    if (count < LensingConfig::bg_min_clipped_pixels
                        || count < area * LensingConfig::bg_min_valid_frac) continue;
                    const double x = sx / count, y = sy / count;
                    const double sky = UniversalUtils::funcVal(x, y, nct, ncx, pilot) + sum / count;
                    if (std::isfinite(sky)) {
                        points.push_back({x, y, sky});
                        widths.push_back(limit / LensingConfig::bg_refine_sigma);
                    }
                }
            }
            noise = widths.empty() ? 0.0 : medianValue(widths);
            return points;
        }

        // ==========================================
        // Function: Measure coherent sky structure beyond the polynomial
        // Method: Compare source-excluded cell means along each amplifier axis.
        //         Require a significant median over a majority of cells and a
        //         confirming neighbour. Omit isolated excursions, severe defects
        //         and bins with inadequate coverage.
        // ==========================================
        void appendSkyProfiles(const std::vector<Point3D>& cells, double noise,
                               int width, int height, int nct, int ncx,
                               const std::vector<double>& coeffs, SkyProfiles& profiles) {
            const int cols = profiles.bins(width), rows = profiles.bins(height);
            const auto offset = profiles.values.size();
            profiles.values.resize(offset + cols + rows, 0.0);
            if (noise <= 0.0 || cols < 6 || rows < 6 || cells.empty()) return;
            std::vector<std::vector<double>> samples(cols + rows);
            for (const auto& cell : cells) {
                const int x = std::clamp(static_cast<int>((cell.x + 1.0) * cols / 2.0), 0, cols - 1);
                const int y = std::clamp(static_cast<int>((cell.y + 1.0) * rows / 2.0), 0, rows - 1);
                const double residual = cell.z - UniversalUtils::funcVal(cell.x, cell.y, nct, ncx, coeffs);
                samples[x].push_back(residual);
                samples[cols + y].push_back(residual);
            }
            // The two axes share an offset. Subtract it only once.
            std::vector<double> column_levels;
            for (int i = 0; i < cols; ++i) {
                if (2 * samples[i].size() > static_cast<std::size_t>(rows)) {
                    column_levels.push_back(medianValue(samples[i]));
                }
            }
            if (column_levels.size() * 2 <= static_cast<std::size_t>(cols)) return;
            const double center = medianValue(column_levels);
            std::vector<double> level(cols + rows, 0.0);
            for (int i = 0; i < cols + rows; ++i) {
                auto& sample = samples[i];
                const auto count = sample.size();
                const int extent = i < cols ? rows : cols;
                if (count < 6 || 2 * count <= static_cast<std::size_t>(extent)) continue;
                const double value = medianValue(sample);
                for (double& v : sample) v = std::abs(v - value);
                const double scatter = std::max(1.4826 * medianValue(sample), noise / profiles.spacing);
                const double error = 1.2533 * scatter / std::sqrt(static_cast<double>(count));
                const double correction = value - (i < cols ? center : 0.0);
                if (std::abs(correction) > 3.0 * error && std::abs(correction) < 2.0 * noise) {
                    level[i] = correction;
                }
            }
            for (int i = 0; i < cols + rows; ++i) {
                const double previous = i == 0 || i == cols ? 0.0 : level[i - 1];
                const double next = i + 1 == cols || i + 1 == cols + rows ? 0.0 : level[i + 1];
                if (std::max(previous * level[i], next * level[i]) > 0.25 * level[i] * level[i]) {
                    profiles.values[offset + i] = level[i];
                }
            }
        }

        // ==========================================
        // Function: Partition detector rows and columns symmetrically
        // Method: Spread the remainder over the full dimension. An odd number
        //         of pixels needs one central bin containing the middle pixel.
        // ==========================================
        std::vector<int> stripeEdges(int length, int target) {
            int bins = 1 + (length - 1) / target;
            if (length % 2 && bins % 2 == 0) ++bins;
            std::vector<int> edges(bins + 1);
            for (int i = 0; i <= bins / 2; ++i) {
                edges[i] = binEdge(i, length, bins);
                edges[bins - i] = length - edges[i];
            }
            return edges;
        }

        // ==========================================
        // Function: Recognize a narrow bright track within a source mask
        // Method: Require at least twelve pixels with usable sky on both
        //         sides and at least twice the square root of the length.
        // ==========================================
        bool brightTrack(int count, int length) {
            return count >= 12 && static_cast<long long>(count) * count >= 4LL * length;
        }

        // ==========================================
        // Function: Test whether a line segment stands out across the detector
        // Method: Compare against parallel segments at offsets 3 through 8
        //         on both sides. Use the median so an isolated adjacent bad
        //         row or column cannot shift the reference significantly.
        // ==========================================
        float parallelMedian(const std::vector<float>& map, int stride, int i, float fallback) {
            std::array<float, 12> values{};
            int count = 0;
            for (int step = 3; step <= 8; ++step) {
                for (const int j : {i - step * stride, i + step * stride}) {
                    if (j >= 0 && j < static_cast<int>(map.size()) && std::isfinite(map[j])) {
                        values[count++] = map[j];
                    }
                }
            }
            if (count < 4) return fallback;
            std::sort(values.begin(), values.begin() + count);
            return 0.5f * (values[(count - 1) / 2] + values[count / 2]);
        }

        // ==========================================
        // Function: Confirm a marginal isolated positive line away from source wings
        // Method: Recompute the clipped projection on the original sky weights,
        //         omitting only a two-pixel rim around protected footprints. This
        //         check is never used for DQ, negative or continuous tracks.
        // ==========================================
        bool supportedBySky(int nx, int ny, const std::vector<float>& normap,
                            const std::vector<int>& weight, int first, int last,
                            int fixed, bool row, double minimum) {
            constexpr int rim = 2;
            double sum = 0.0;
            int count = 0;
            for (int i = first; i < last; ++i) {
                const int x = row ? i : fixed, y = row ? fixed : i;
                const int index = y * nx + x;
                if (weight[index] != 1) continue;
                bool near = false;
                for (int v = std::max(0, y - rim); !near && v <= std::min(ny - 1, y + rim); ++v) {
                    for (int u = std::max(0, x - rim); u <= std::min(nx - 1, x + rim); ++u) {
                        if (weight[v * nx + u] == 2) {
                            near = true;
                            break;
                        }
                    }
                }
                if (near) continue;
                sum += std::clamp(normap[index], -3.5f, 3.5f);
                ++count;
            }
            return count > 0 && sum >= minimum * std::sqrt(count);
        }

        // ==========================================
        // Function: Identify isolated and continuous row or column defects
        // Method: Require both a global excess and transverse contrast. A
        //         weaker segment needs a same-sign neighbour on the same
        //         line. All scores are frozen before any weight is changed.
        // ==========================================
        template<class CheckSky>
        void rejectStripes(const std::vector<float>& map, int stride,
                           std::vector<unsigned char>& flagged, CheckSky checkSky) {
            constexpr float isolated = 4.0f;
            constexpr float minimum = 2.5f;
            // Two segments with independent sky noise have a sum of width sqrt(2).
            constexpr float combined = 5.0f * 1.41421356f;
            std::vector<float> values;
            values.reserve(map.size());
            for (float value : map) {
                if (std::isfinite(value)) values.push_back(value);
            }
            const auto n = values.size();
            std::vector<float> scores(map.size());
            float minimumSky = 0.0f;
            if (n > 0) {
                std::sort(values.begin(), values.end());
                const float sigma = 0.5f * (values[5 * n / 6] - values[n / 6]);
                const float median = values[n / 2];
                if (sigma > 0.0f) {
                    minimumSky = median + isolated * sigma;
                    for (int i = 0; i < static_cast<int>(map.size()); ++i) {
                        const float excess = map[i] - median;
                        if (!(std::abs(excess) >= minimum * sigma)) continue;
                        const float local = parallelMedian(map, stride, i, median);
                        const float contrast = map[i] - local;
                        if (excess * contrast > 0.0f) {
                            scores[i] = std::copysign(std::min(std::abs(excess), std::abs(contrast)) / sigma, excess);
                        }
                    }
                }
            }
            for (std::size_t i = 0; i < map.size(); ++i) {
                const float z = scores[i];
                const int k = i % stride;
                const auto agrees = [z](float other) {
                    return z * other > 0.0f && std::abs(other) >= minimum &&
                           std::abs(z + other) >= combined;
                };
                if (flagged[i]) continue;
                const bool paired = std::abs(z) >= minimum &&
                    ((k > 0 && agrees(scores[i - 1])) || (k + 1 < stride && agrees(scores[i + 1])));
                flagged[i] = paired || z <= -isolated || z >= 6.0f ||
                             (z >= isolated && checkSky(static_cast<int>(i), minimumSky));
            }
        }

        // ==========================================
        // Function: Validate a linear F6 plane on an amplifier
        // Method: Check the four one-based rectangle corners for finite positive extrema and the
        //         configured maximum-to-minimum ratio.
        // ==========================================
        bool validateSigPlane(int x_start, int x_end, int y_start, int y_end,
                              const SigPlane& plane, double& plane_min, double& plane_max) {
            const double x1 = static_cast<double>(x_start + 1);
            const double x2 = static_cast<double>(x_end);
            const double y1 = static_cast<double>(y_start + 1);
            const double y2 = static_cast<double>(y_end);
            const double corners[4] = {
                plane.a + plane.b * x1 + plane.c * y1,
                plane.a + plane.b * x2 + plane.c * y1,
                plane.a + plane.b * x1 + plane.c * y2,
                plane.a + plane.b * x2 + plane.c * y2
            };

            plane_min = corners[0];
            plane_max = corners[0];
            for (double value : corners) {
                if (!std::isfinite(value)) {
                    std::cerr << "Error / set_sig nonfinite plane corner" << std::endl;
                    return false;
                }
                plane_min = std::min(plane_min, value);
                plane_max = std::max(plane_max, value);
            }
            if (plane_min <= LensingConfig::sig_plane_min) {
                std::cerr << "Error / set_sig nonpositive noise plane " << plane_min << " "
                          << plane_max << std::endl;
                return false;
            }
            if (plane_max / plane_min > LensingConfig::sig_max_plane_ratio) {
                std::cerr << "Error / set_sig excessive plane variation " << plane_min << " "
                          << plane_max << std::endl;
                return false;
            }
            return true;
        }

        // ==========================================
        // Function: Build the image-only private F6 brightness mask
        // Method: Symmetrically clip around the amplifier mode, optionally scale the width by a
        //         provisional plane, and dilate without modifying the caller's weight map.
        // ==========================================
        bool buildSigPrivateMask(int x_start, int x_end, int y_start, int y_end, int nx,
                                 const std::vector<float>& image, const std::vector<int>& weight,
                                 double center, double sigma0, double sig_scale, bool use_local,
                                 const SigPlane& plane, std::vector<unsigned char>& src,
                                 long& nmask) {
            std::fill(src.begin(), src.end(), static_cast<unsigned char>(0));

            long nbase = 0;
            for (int j = y_start; j < y_end; ++j) {
                for (int i = x_start; i < x_end; ++i) {
                    const size_t idx = static_cast<size_t>(j) * nx + i;
                    if (weight[idx] <= 0) continue;
                    ++nbase;
                    const double value = image[idx];
                    if (!std::isfinite(value)) {
                        std::cerr << "Error / set_sig nonfinite mask pixel" << std::endl;
                        return false;
                    }
                    double sigma_local = sigma0;
                    if (use_local) {
                        const double local_plane = plane.a + plane.b * static_cast<double>(i + 1)
                                                 + plane.c * static_cast<double>(j + 1);
                        if (!std::isfinite(local_plane)
                            || local_plane <= LensingConfig::sig_plane_min) {
                            std::cerr << "Error / set_sig invalid local mask value" << std::endl;
                            return false;
                        }
                        // The global lower-half width underestimates the width in
                        // steep gradients. The fitted plane already has units of
                        // twice the local variance after clipping calibration.
                        sigma_local = std::sqrt(0.5 * sig_scale * local_plane);
                    }
                    if (std::abs(value - center) <= LensingConfig::sig_clip_k * sigma_local) continue;

                    const int i1 = std::max(x_start, i - LensingConfig::sig_rdil);
                    const int i2 = std::min(x_end - 1, i + LensingConfig::sig_rdil);
                    const int j1 = std::max(y_start, j - LensingConfig::sig_rdil);
                    const int j2 = std::min(y_end - 1, j + LensingConfig::sig_rdil);
                    for (int ii = i1; ii <= i2; ++ii) {
                        for (int jj = j1; jj <= j2; ++jj) {
                            src[static_cast<size_t>(jj) * nx + ii] = 1;
                        }
                    }
                }
            }
            if (nbase < LensingConfig::sig_min_fit_triples) {
                std::cerr << "Error / set_sig too few base pixels " << nbase << std::endl;
                return false;
            }

            nmask = 0;
            for (int j = y_start; j < y_end; ++j) {
                for (int i = x_start; i < x_end; ++i) {
                    const size_t idx = static_cast<size_t>(j) * nx + i;
                    if (weight[idx] > 0 && src[idx] != 0) ++nmask;
                }
            }
            return true;
        }

        // ==========================================
        // Function: Solve the scaled three-by-three F6 normal equations
        // Method: Use checked Cholesky factorization and reject singular or nonfinite pivots.
        // ==========================================
        bool solveSigPlane3(const Eigen::Matrix3d& matrix, const Eigen::Vector3d& rhs,
                            Eigen::Vector3d& solution) {
            Eigen::Matrix3d lower = Eigen::Matrix3d::Zero();
            Eigen::Vector3d work = Eigen::Vector3d::Zero();
            solution.setZero();

            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j <= i; ++j) {
                    double value = matrix(i, j);
                    for (int k = 0; k < j; ++k) value -= lower(i, k) * lower(j, k);
                    if (!std::isfinite(value)) {
                        std::cerr << "Error / set_sig nonfinite Cholesky term" << std::endl;
                        return false;
                    }
                    if (i == j) {
                        if (value <= LensingConfig::sig_pivot_min) {
                            std::cerr << "Error / set_sig singular normal matrix" << std::endl;
                            return false;
                        }
                        lower(i, j) = std::sqrt(value);
                    } else {
                        if (lower(j, j) <= LensingConfig::sig_pivot_min) {
                            std::cerr << "Error / set_sig invalid Cholesky pivot" << std::endl;
                            return false;
                        }
                        lower(i, j) = value / lower(j, j);
                    }
                }
            }

            for (int i = 0; i < 3; ++i) {
                double value = rhs(i);
                for (int k = 0; k < i; ++k) value -= lower(i, k) * work(k);
                work(i) = value / lower(i, i);
                if (!std::isfinite(work(i))) {
                    std::cerr << "Error / set_sig nonfinite forward solve" << std::endl;
                    return false;
                }
            }
            for (int i = 2; i >= 0; --i) {
                double value = work(i);
                for (int k = i + 1; k < 3; ++k) value -= lower(k, i) * solution(k);
                solution(i) = value / lower(i, i);
                if (!std::isfinite(solution(i))) {
                    std::cerr << "Error / set_sig nonfinite backward solve" << std::endl;
                    return false;
                }
            }
            return true;
        }

        // ==========================================
        // Function: Measure local widths after rejecting sources and bad pixels
        // Method: Check a marginal plane against pixel MADs on its accepted sky.
        //         Use the centroid of surviving pixels in each block. Blocks
        //         that lose support cannot vote for a slope adjustment.
        // ==========================================
        std::vector<Point3D> measureSkyWidths(int x0, int x1, int y0, int y1, int nx,
                                             const std::vector<float>& image,
                                             const std::vector<int>& weight,
                                             const std::vector<unsigned char>& excluded) {
            constexpr int side = LensingConfig::sig_blocksize;
            const int cols = (x1 - x0 + side - 1) / side, rows = (y1 - y0 + side - 1) / side;
            std::vector<Point3D> blocks;
            std::vector<double> sample;
            sample.reserve(LensingConfig::sig_block_max);
            for (int by = 0; by < rows; ++by) {
                const int start = y0 + binEdge(by, y1 - y0, rows);
                const int end = y0 + binEdge(by + 1, y1 - y0, rows);
                for (int bx = 0; bx < cols; ++bx) {
                    const int left = x0 + binEdge(bx, x1 - x0, cols);
                    const int right = x0 + binEdge(bx + 1, x1 - x0, cols);
                    double sx = 0.0, sy = 0.0;
                    sample.clear();
                    for (int y = start; y < end; ++y) {
                        for (int x = left; x < right; ++x) {
                            const auto i = static_cast<std::size_t>(y) * nx + x;
                            if (weight[i] <= 0 || excluded[i]) continue;
                            sx += x + 1;
                            sy += y + 1;
                            sample.push_back(image[i]);
                        }
                    }
                    if (sample.size() < LensingConfig::sig_min_block_pixels ||
                        sample.size() < LensingConfig::sig_min_fit_frac * (right-left) * (end-start)) continue;
                    const double center = medianValue(sample);
                    for (auto& v : sample) v = std::abs(v - center);
                    const double sigma = 1.482602218505602 * medianValue(sample);
                    if (sigma > 0.0) blocks.push_back({sx / sample.size(), sy / sample.size(), sigma});
                }
            }
            return blocks;
        }

        // ==========================================
        // Function: Constrain a marginally steep variance gradient
        // Method: Limit the slope at fixed direction. Anchor the level to the
        //         robust block widths and require broad spatial agreement before
        //         accepting a small adjustment to a positive plane.
        // ==========================================
        void constrainSigGradient(int x0, int x1, int y0, int y1, int nx,
                                  const std::vector<float>& image, const std::vector<int>& weight,
                                  const std::vector<unsigned char>& excluded, std::size_t valid_blocks,
                                  double sig_scale, SigPlane& plane) {
            const SubRegionFrame frame(x0, x1, y0, y1);
            constexpr double ratio = LensingConfig::sig_max_plane_ratio;
            const double level = plane.a + plane.b * frame.x_mid + plane.c * frame.y_mid;
            const double span = std::abs(plane.b) / frame.x_half_inv
                              + std::abs(plane.c) / frame.y_half_inv;
            if (level <= span || span <= 0.0 || valid_blocks < 16) return;
            const double allowed = level * (ratio - 1.0) / (ratio + 1.0);
            if (span <= allowed) return;
            // Leave room for single-precision serialization at both corners.
            const double shrink = 0.99999 * allowed / span;
            if (shrink < 1.0 - LensingConfig::sig_gradient_max_shrink) return;
            const auto blocks = measureSkyWidths(x0, x1, y0, y1, nx, image, weight, excluded);
            if (blocks.size() < 16 || 10 * blocks.size() < 9 * valid_blocks) return;
            SigPlane fitted{0.0, plane.b * shrink, plane.c * shrink};
            fitted.a = level - fitted.b * frame.x_mid - fitted.c * frame.y_mid;
            std::vector<double> ratios;
            ratios.reserve(blocks.size());
            for (const auto& block : blocks) {
                const double predicted = fitted.a + fitted.b * block.x + fitted.c * block.y;
                ratios.push_back(2.0 * block.z * block.z / (sig_scale * predicted));
            }
            const double scale = medianValue(ratios);
            if (!std::isfinite(scale) || std::abs(scale - 1.0) >
                LensingConfig::sig_gradient_max_shrink) return;
            fitted.a *= scale;
            fitted.b *= scale;
            fitted.c *= scale;
            std::size_t supported = 0;
            bool quadrants[2][2] = {};
            for (const auto& block : blocks) {
                const double sigma = std::sqrt(0.5 * sig_scale *
                    (fitted.a + fitted.b * block.x + fitted.c * block.y));
                if (std::abs(sigma / block.z - 1.0) <= LensingConfig::sig_gradient_block_tolerance) {
                    ++supported;
                    quadrants[block.x >= frame.x_mid][block.y >= frame.y_mid] = true;
                }
            }
            const auto required = std::max(valid_blocks, blocks.size());
            if (10 * supported < 9 * required || !quadrants[0][0] || !quadrants[0][1]
                || !quadrants[1][0] || !quadrants[1][1]) return;
            plane = fitted;
            std::cout << "setSig gradient_scale=" << shrink << " supported_blocks="
                      << supported << "/" << required << '\n';
        }

        // ==========================================
        // Function: Measure twice the local variance without a preferred corner
        // Method: Pair opposite corners of a square and average both squared
        //         differences. For independent Gaussian pixels the statistic
        //         divided by sigma^2 has a chi-squared distribution with two
        //         degrees of freedom, median 2 log(2) and expectation 2.
        // ==========================================
        double diagonalVariance(const std::vector<float>& image, size_t first, size_t opposite) {
            constexpr int lag = LensingConfig::sig_difference_lag;
            const double a = static_cast<double>(image[first]) - image[opposite];
            const double b = static_cast<double>(image[first + lag]) - image[opposite - lag];
            return 0.5 * (a * a + b * b);
        }

        // ==========================================
        // Function: Fit the raw F6 2*sigma^2 plane from private-mask survivors
        // Method: Use both diagonals to reduce short-range covariance bias,
        //         solve the scaled three-coefficient system, then check the
        //         gradient against the robust block measurements.
        // ==========================================
        bool fitSigMaskedPlane(int x_start, int x_end, int y_start, int y_end, int nx,
                               const std::vector<float>& image, const std::vector<int>& weight,
                               const std::vector<unsigned char>& src, std::size_t valid_blocks,
                               double sig_scale, SigPlane& plane,
                               long& npossible, long& nuse) {
            const SubRegionFrame frame(x_start, x_end, y_start, y_end);
            Eigen::Matrix3d matrix = Eigen::Matrix3d::Zero();
            Eigen::Vector3d rhs = Eigen::Vector3d::Zero();
            npossible = 0;
            nuse = 0;

            constexpr int lag = LensingConfig::sig_difference_lag;
            for (int j = y_start; j < y_end - lag; ++j) {
                for (int i = x_start; i < x_end - lag; ++i) {
                    const size_t idx = static_cast<size_t>(j) * nx + i;
                    const size_t opposite = idx + lag * (nx + 1);
                    if (weight[idx] <= 0 || weight[opposite] <= 0 ||
                        weight[idx + lag] <= 0 || weight[opposite - lag] <= 0) continue;
                    ++npossible;
                    if (src[idx] || src[opposite] || src[idx + lag] || src[opposite - lag]) continue;

                    const double pix = diagonalVariance(image, idx, opposite);
                    if (!std::isfinite(pix)) {
                        std::cerr << "Error / set_sig nonfinite final pix" << std::endl;
                        return false;
                    }
                    const Eigen::Vector3d basis(1.0, frame.normX(i) + 0.5 * lag * frame.x_half_inv,
                                                frame.normY(j) + 0.5 * lag * frame.y_half_inv);
                    matrix.noalias() += basis * basis.transpose();
                    rhs.noalias() += pix * basis;
                    ++nuse;
                }
            }

            if (npossible < LensingConfig::sig_min_fit_triples
                || nuse < LensingConfig::sig_min_fit_triples) {
                std::cerr << "Error / set_sig too few final squares " << nuse << std::endl;
                return false;
            }
            if (static_cast<double>(nuse) / static_cast<double>(npossible)
                < LensingConfig::sig_min_fit_frac) {
                std::cerr << "Error / set_sig private mask too large " << nuse << std::endl;
                return false;
            }

            Eigen::Vector3d scale;
            for (int i = 0; i < 3; ++i) {
                if (!std::isfinite(matrix(i, i)) || matrix(i, i) <= 0.0) {
                    std::cerr << "Error / set_sig invalid normal matrix" << std::endl;
                    return false;
                }
                scale(i) = 1.0 / std::sqrt(matrix(i, i));
            }
            for (int i = 0; i < 3; ++i) {
                rhs(i) *= scale(i);
                for (int j = 0; j < 3; ++j) {
                    matrix(i, j) *= scale(i) * scale(j);
                    if (!std::isfinite(matrix(i, j))) {
                        std::cerr << "Error / set_sig nonfinite normal matrix" << std::endl;
                        return false;
                    }
                }
            }

            Eigen::Vector3d solution;
            if (!solveSigPlane3(matrix, rhs, solution)) return false;
            plane.b = solution(1) * scale(1) * frame.x_half_inv;
            plane.c = solution(2) * scale(2) * frame.y_half_inv;
            plane.a = solution(0) * scale(0) - plane.b * frame.x_mid - plane.c * frame.y_mid;
            if (!std::isfinite(plane.a) || !std::isfinite(plane.b) || !std::isfinite(plane.c)) {
                std::cerr << "Error / set_sig nonfinite raw coefficients" << std::endl;
                return false;
            }
            constrainSigGradient(x_start, x_end, y_start, y_end, nx, image, weight, src,
                                 valid_blocks, sig_scale, plane);
            double plane_min = 0.0;
            double plane_max = 0.0;
            return validateSigPlane(x_start, x_end, y_start, y_end, plane,
                                    plane_min, plane_max);
        }

        // ==========================================
        // Function: Apply a validated F6 noise plane to one amplifier
        // Method: Divide the image immediately by sqrt(plane/2) in double precision.
        // ==========================================
        void applySigPlane(int x_start, int x_end, int y_start, int y_end, int nx,
                           std::vector<float>& image, const SigPlane& plane) {
            for (int j = y_start; j < y_end; ++j) {
                for (int i = x_start; i < x_end; ++i) {
                    const size_t idx = static_cast<size_t>(j) * nx + i;
                    const double value = plane.a + plane.b * static_cast<double>(i + 1)
                                               + plane.c * static_cast<double>(j + 1);
                    image[idx] = static_cast<float>(static_cast<double>(image[idx])
                                                    / std::sqrt(0.5 * value));
                }
            }
        }
    }

    // ==========================================
    // Function: Run Stage 1 preprocessing for one exposure
    // Method: Preserve the science filename for products and resolve detector
    //         calibrations after reading each image header.
    // ==========================================
    void preProcess(int iexpo) {
        if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
            std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
            return;
        }
        std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
        std::vector<std::string> image_files;
        std::string dir_output;
        UniversalUtils::getImageList(expo_file_path, image_files, dir_output);
        
        for (const auto& image_file : image_files) {
            chipPreProcess(image_file, dir_output);
        }
    }

    // ==========================================
    // Function: Calibrate one detector and publish its normalization and validity map
    // Method: Verify the detector before using its DQ map. Exclude nonfinite
    //         pixels, bad flats and saturation from both sky and variance fits.
    // ==========================================
    void chipPreProcess(const std::string& imageFile, const std::string& dirOutput,
                        const std::string& flatFile) {
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        int proc_error = 0;
        int nx = 0, ny = 0;
        std::vector<float> array;
        WCSParams wcs;
        std::string prefix = UniversalUtils::getPrefix(imageFile);

        std::string sip_error;
        int science_ccd = 0;
        const bool image_read_ok = FitsIO::readImagePara(imageFile, nx, ny, array, wcs,
            lensing.astrometry_use_sip == 1 ? &sip_error : nullptr, &science_ccd);
        if (!sip_error.empty()) {
            const auto separator = prefix.rfind('_');
            const std::string ccd = separator == std::string::npos ? "unknown" : prefix.substr(separator + 1);
            std::cerr << "Stage 1 SIP fallback: exposure=" << prefix.substr(0, separator)
                      << " CCD=" << ccd << " image=" << imageFile
                      << " (" << sip_error << "); using the original WCS path\n";
        }
        // A valid CCD can start with a large negative DQ fill value. The
        // FITS reader reports actual I/O failures separately from the pixels.
        const bool source_image_unreadable = !image_read_ok;
        if (source_image_unreadable) {
            std::cerr << "Error reading image parameters of: " << imageFile << std::endl;
            proc_error = 1;
            nx = 1;
            ny = 1;
            array.assign(1, -99999.0f);
        }

        std::vector<float> dqmask;
        if (proc_error == 0
            && (lensing.include_mask == 2 || lensing.include_mask == 3)) {
            const std::string prefix_e = UniversalUtils::getPrefixExpo(imageFile);
            const std::string directory = dirOutput + "/dqmask/" + prefix_e + "/";
            const std::string local_mask_file = directory + prefix + ".fits";
            const int suffix = UniversalUtils::getChipId(imageFile);
            const bool remap = science_ccd > 0 && science_ccd != suffix;
            int dnx = 0, dny = 0;
            bool matched = false;
            if (remap) {
                // Some split archives number science files by HDU position
                // but DQ files by physical detector, with missing CCDs.
                const std::string physical = directory + prefix_e + "_"
                                           + std::to_string(science_ccd) + ".fits";
                matched = FitsIO::readCalibration(physical, dnx, dny, dqmask, science_ccd, true);
                if (matched) {
                    std::cerr << "Stage 1 DQ remap image=" << imageFile << " CCDNUM="
                              << science_ccd << " mask=" << physical << '\n';
                }
            }
            if (!matched && science_ccd >= 0) {
                matched = FitsIO::readCalibration(local_mask_file, dnx, dny, dqmask,
                                                  science_ccd > 0 ? science_ccd : suffix, remap);
            }
            if (!matched) {
                std::cerr << "Error / no matching DQ for " << imageFile
                          << " CCDNUM=" << science_ccd << std::endl;
                proc_error = 1;
            } else if (dnx != nx || dny != ny) {
                std::cerr << "Error / wrong size of DQ file!" << std::endl;
                proc_error = 1;
            }
        }

        std::vector<float> flat;
        const bool mask_flat = lensing.include_mask == 1 || lensing.include_mask == 3;
        if (proc_error == 0 && (lensing.include_flat == 1 || mask_flat)) {
            int fnx = 0, fny = 0;
            if (!FitsIO::readFlatField(lensing.flat_path, UniversalUtils::getChipId(imageFile),
                                       science_ccd, fnx, fny, flat, flatFile)) {
                std::cerr << "Error reading super-flat for " << imageFile
                          << " CCDNUM=" << science_ccd << std::endl;
                proc_error = 1;
            } else if (fnx != nx || fny != ny) {
                std::cerr << "Error: flat file dimensions do not match image!" << std::endl;
                proc_error = 1;
            }
        }

        std::vector<int> weight(nx * ny, 1);
        std::vector<float> normap(nx * ny);

        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                int idx = y * nx + x;
                if (!flat.empty() && proc_error == 0) {
                    if (!std::isfinite(flat[idx]) || (mask_flat && flat[idx] < -900.0f)
                        || (lensing.include_flat == 1 && flat[idx] < 0.5f)) {
                        weight[idx] = 0;
                    } else if (lensing.include_flat == 1) {
                        array[idx] *= flat[idx];
                    }
                }
                if (!std::isfinite(array[idx])) {
                    weight[idx] = 0;
                    array[idx] = 0.0f;
                } else if (array[idx] > LensingConfig::saturation_thresh) {
                    weight[idx] = 0;
                }
                if (!dqmask.empty() && proc_error == 0
                    && (!std::isfinite(dqmask[idx]) || std::abs(dqmask[idx]) > 1e-7f)) {
                    weight[idx] = 0;
                }
                // Invalid samples have no weight in the sky fit. Starting
                // them at zero leaves the negative fitted sky after subtraction.
                normap[idx] = (LensingConfig::PreprocsType == 2 && !weight[idx]) ? 0.0f : array[idx];
            }
        }

        // The combined weights and science plane now contain both calibrations.
        std::vector<float>().swap(dqmask);
        std::vector<float>().swap(flat);

        std::vector<double> bg_coeffs;
        std::vector<double> amplifier_bg_coeffs;
        std::vector<double> sig_coeffs;
        SkyProfiles profiles;
        if (LensingConfig::PreprocsType == 2) profiles.spacing = LensingConfig::bg_profile_spacing;
        int nxc = nx / 2;
        double aa = 0.0, bb = 0.0, cc = 0.0;

        const auto collectBackground = [&](int x_start, int x_end) {
            amplifier_bg_coeffs.clear();
            if (LensingConfig::PreprocsType == 1) {
                if (!PreProcessLegacy::setBackground(
                        x_start, x_end, 0, ny, nx, ny, normap,
                        LensingConfig::blocksize, LensingConfig::nct,
                        LensingConfig::ncx, amplifier_bg_coeffs)) {
                    proc_error = 1;
                }
            } else {
                setBackground(x_start, x_end, 0, ny, nx, ny, normap, weight,
                              LensingConfig::blocksize, LensingConfig::nct,
                              LensingConfig::ncx, amplifier_bg_coeffs, proc_error, &profiles);
            }
            if (proc_error == 0) {
                bg_coeffs.insert(bg_coeffs.end(), amplifier_bg_coeffs.begin(),
                                 amplifier_bg_coeffs.end());
            }
        };

        const auto collectSigma = [&](int x_start, int x_end) {
            if (proc_error != 0) return;
            if (LensingConfig::PreprocsType == 1) {
                if (!PreProcessLegacy::setSig(
                        x_start, x_end, 0, ny, nx, ny, normap,
                        aa, bb, cc)) {
                    proc_error = 1;
                }
            } else {
                setSig(x_start, x_end, 0, ny, nx, ny, normap, weight,
                       aa, bb, cc, proc_error, LensingConfig::sig_scale);
            }
            if (proc_error == 0) {
                sig_coeffs.push_back(aa);
                sig_coeffs.push_back(bb);
                sig_coeffs.push_back(cc);
            }
        };

        if (lensing.ccd_split == 2) {
            collectBackground(0, nxc);
            collectBackground(nxc, nx);
        } else {
            collectBackground(0, nx);
        }
        if (proc_error != 0 || std::all_of(profiles.values.begin(), profiles.values.end(),
                                          [](double value) { return value == 0.0; })) profiles = {};
        if (!profiles.subtract(nx, ny, lensing.ccd_split, normap)) {
            std::cerr << "Error / invalid residual sky geometry for " << imageFile << '\n';
            proc_error = 1;
        }
        if (LensingConfig::PreprocsType == 2 && proc_error == 0) {
            // Smoothing, entropy and halo detection use neighbouring pixels.
            // Give masked locations their fitted sky and zero residual while
            // preserving the veto for every fit and the final mask.
            for (std::size_t i = 0; i < weight.size(); ++i) {
                if (weight[i] == 0) {
                    array[i] = -normap[i];
                    normap[i] = 0.0f;
                }
            }
        }
        if (lensing.ccd_split == 2) {
            collectSigma(0, nxc);
            collectSigma(nxc, nx);
        } else {
            collectSigma(0, nx);
        }

        std::string astroFilename = OutputLayout::chipPath(
            dirOutput, "astrometry/dat_Astro", prefix, "_astro.dat");

        // ==========================================
        // Logic: Select the Gaia astrometry catalog layout
        // Method: Preserve the legacy large-tile path or accumulate 1-degree candidates
        //         rooted at the runtime astrometry catalog before one matching operation.
        // ==========================================
        if (proc_error != 0) {
            Astrometry::genAstrometryData(
                "", nx, ny, normap, weight, wcs, astroFilename, proc_error);
        } else if (lensing.astrometry_trivial == 1) {
            Astrometry::genAstrometryDataTrivial(wcs, astroFilename);
        } else if (lensing.astrometry_cat_type == 1) {
            std::string catfile = UniversalUtils::generateGaiaFileName(
                lensing.astrometry_cat, wcs.crval, proc_error);
            Astrometry::genAstrometryData(catfile, nx, ny, normap, weight, wcs, astroFilename, proc_error);
        } else {
            std::vector<std::string> catfiles = UniversalUtils::generateGalCatFileNames(
                lensing.astrometry_cat,
                wcs.crval,
                AstroCatConfig::ASTROMETRY_TILE_PREFIX);
            Astrometry::genAstrometryDataMulti(
                catfiles, nx, ny, normap, weight, wcs, astroFilename, proc_error);
        }

        locateDefects(nx, ny, std::move(array), normap, weight, LensingConfig::area_max,
                      LensingConfig::area_thresh, proc_error, lensing.ccd_split);
        mergeDefects(nx, ny, weight, normap, LensingConfig::area_max, LensingConfig::source_thresh, LensingConfig::area_thresh, proc_error);

        if (proc_error == 0) {
            // Serialize the final combined saturation, DQ, superflat, and detected-defect mask.
            for (int i = 0; i < nx * ny; ++i) {
                if (weight[static_cast<size_t>(i)] == 0) {
                    normap[static_cast<size_t>(i)] = -1000.0f;
                }
            }
        } else {
            std::fill(normap.begin(), normap.end(), -1000.0f);
        }
        if (proc_error == 0) {
            normap[0] = -1.0f;
        } else {
            normap[0] = 1.0f;
        }

        std::string normFilename = OutputLayout::chipPath(
            dirOutput, "stamps/Norm", prefix, "_norm.fits");
        const bool norm_write_ok = source_image_unreadable
            ? FitsIO::writeImage(normFilename, 1, 1, std::vector<float>{1.0f})
            : FitsIO::writeNormHDU(imageFile, normFilename, nx, ny, normap,
                                   bg_coeffs, sig_coeffs, lensing.ccd_split,
                                   LensingConfig::nct, wcs.sip.has_value()
                                       && lensing.astrometry_trivial == 0 && proc_error == 0,
                                   profiles);
        if (!norm_write_ok) {
            std::cerr << "Error writing normalized image: " << normFilename << std::endl;
            proc_error = 1;
        }

        // if (proc_error == 0) {
        //     std::cout << "Status of processing " << imageFile << ": OK." << std::endl;
        // } else {
        //     std::cout << "Status of processing " << imageFile << ": ERROR!" << std::endl;
        // }
    }

    // ==========================================
    // Function: Estimate and subtract one amplifier's global background model
    // Method: Use the clipped block surface as a pilot for symmetric
    //         source-excluded sky measurements. Require coverage before
    //         iterative MAD rejection and one validated subtraction.
    // ==========================================
    void setBackground(int x_start, int x_end, int y_start, int y_end, int nx, int ny,
                       std::vector<float>& image, const std::vector<int>& weight,
                       int blocksize, int nct, int ncx, std::vector<double>& bg_coeffs,
                       int& ierror, SkyProfiles* profiles) {
        bg_coeffs.clear();
        if (ierror != 0) return;

        const size_t image_size = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        if (nx <= 0 || ny <= 0 || x_start < 0 || x_end > nx || y_start < 0 || y_end > ny
            || x_end <= x_start || y_end <= y_start || image.size() < image_size
            || weight.size() < image_size || blocksize <= 0 || nct <= 0 || ncx <= 0) {
            std::cerr << "Error / setBackground invalid amplifier geometry or configuration"
                      << std::endl;
            ierror = 1;
            return;
        }

        constexpr double fit_zero_epsilon = 1.0e-14;
        constexpr double mad_epsilon = 1.0e-12;
        const auto fitFailed = [fit_zero_epsilon](const std::vector<double>& coeffs,
                                                   int expected_size) {
            if (coeffs.size() != static_cast<size_t>(expected_size)) return true;

            bool all_zero = true;
            for (double value : coeffs) {
                if (!std::isfinite(value)) return true;
                if (std::abs(value) > fit_zero_epsilon) all_zero = false;
            }
            return all_zero;
        };

        const SubRegionFrame frame(x_start, x_end, y_start, y_end);
        const int width = x_end - x_start;
        const int height = y_end - y_start;

        struct RoughSample {
            Point3D point;
            double flux = 0.0;
        };

        // Rough fitting is only a preconditioner for block residuals. It must never mutate image.
        std::vector<RoughSample> rough_samples;
        rough_samples.reserve(static_cast<size_t>(LensingConfig::bg_rough_grid_x)
                              * static_cast<size_t>(LensingConfig::bg_rough_grid_y));
        for (int gy = 0; gy < LensingConfig::bg_rough_grid_y; ++gy) {
            const int y = y_start + static_cast<int>(
                (static_cast<long long>(2 * gy + 1) * height)
                / (2 * LensingConfig::bg_rough_grid_y));
            for (int gx = 0; gx < LensingConfig::bg_rough_grid_x; ++gx) {
                const int x = x_start + static_cast<int>(
                    (static_cast<long long>(2 * gx + 1) * width)
                    / (2 * LensingConfig::bg_rough_grid_x));
                const size_t index = static_cast<size_t>(y) * static_cast<size_t>(nx)
                                   + static_cast<size_t>(x);
                if (weight[index] <= 0 || !std::isfinite(image[index])) continue;
                RoughSample sample;
                sample.point.x = frame.normX(x);
                sample.point.y = frame.normY(y);
                sample.point.z = static_cast<double>(image[index]);
                sample.flux = sample.point.z;
                if (std::isfinite(sample.flux)) rough_samples.push_back(sample);
            }
        }

        const size_t rough_lower = rough_samples.size() / 3;
        const size_t rough_upper = (rough_samples.size() * 2) / 3;
        if (rough_upper <= rough_lower || rough_upper - rough_lower < 4) {
            std::cerr << "Error / setBackground insufficient rough samples: "
                      << rough_samples.size() << std::endl;
            ierror = 1;
            return;
        }
        std::sort(rough_samples.begin(), rough_samples.end(),
                  [](const RoughSample& lhs, const RoughSample& rhs) {
                      return lhs.flux < rhs.flux;
                  });

        std::vector<Point3D> rough_points;
        rough_points.reserve(rough_upper - rough_lower);
        for (size_t i = rough_lower; i < rough_upper; ++i) {
            rough_points.push_back(rough_samples[i].point);
        }
        std::vector<double> rough_coeffs;
        UniversalUtils::fit2D(rough_points, 4, 2, rough_coeffs);
        if (fitFailed(rough_coeffs, 4)) {
            std::cerr << "Error / setBackground rough fit failed" << std::endl;
            ierror = 1;
            return;
        }

        const auto evaluateRough = [&](double x, double y) {
            return UniversalUtils::funcVal(x, y, 4, 2, rough_coeffs);
        };

        std::vector<double> x_coordinates(width);
        std::vector<double> y_coordinates(height);
        for (int x = 0; x < width; ++x) x_coordinates[x] = frame.normX(x_start + x);
        for (int y = 0; y < height; ++y) y_coordinates[y] = frame.normY(y_start + y);
        const UniversalUtils::PolynomialGridBasis rough_basis(
            x_coordinates, y_coordinates, 4, 2);

        const int nbx = std::max(
            static_cast<int>(std::lround(static_cast<double>(width) / blocksize)), 1);
        const int nby = std::max(
            static_cast<int>(std::lround(static_cast<double>(height) / blocksize)), 1);
        const size_t initial_block_count = static_cast<size_t>(nbx) * static_cast<size_t>(nby);
        const int min_fit_blocks = std::max(LensingConfig::bg_min_fit_factor * nct, 30);

        std::vector<Point3D> block_points;
        block_points.reserve(initial_block_count);
        const size_t max_block_pixels = static_cast<size_t>((width + nbx - 1) / nbx)
                                      * static_cast<size_t>((height + nby - 1) / nby);
        std::vector<double> residual_values;
        std::vector<double> deviations;
        std::vector<double> clipped_values;
        residual_values.reserve(max_block_pixels);
        deviations.reserve(max_block_pixels);
        clipped_values.reserve(max_block_pixels);

        for (int ib = 0; ib < nbx; ++ib) {
            const int xmin = x_start + binEdge(ib, width, nbx);
            const int xmax = x_start + binEdge(ib + 1, width, nbx);
            for (int jb = 0; jb < nby; ++jb) {
                const int ymin = y_start + binEdge(jb, height, nby);
                const int ymax = y_start + binEdge(jb + 1, height, nby);
                const size_t total_pixels = static_cast<size_t>(xmax - xmin)
                                          * static_cast<size_t>(ymax - ymin);

                residual_values.clear();
                for (int y = ymin; y < ymax; ++y) {
                    for (int x = xmin; x < xmax; ++x) {
                        const size_t index = static_cast<size_t>(y) * static_cast<size_t>(nx)
                                           + static_cast<size_t>(x);
                        if (weight[index] <= 0 || !std::isfinite(image[index])) continue;
                        const double rough = rough_basis.evaluate(
                            x - x_start, y - y_start, rough_coeffs);
                        const double residual = static_cast<double>(image[index]) - rough;
                        if (std::isfinite(residual)) residual_values.push_back(residual);
                    }
                }

                if (residual_values.size() < static_cast<size_t>(LensingConfig::bg_min_block_pixels)
                    || total_pixels == 0
                    || static_cast<double>(residual_values.size()) / total_pixels
                       < LensingConfig::bg_min_valid_frac) {
                    continue;
                }

                const double residual_median = medianValue(residual_values);
                deviations.resize(residual_values.size());
                for (size_t i = 0; i < residual_values.size(); ++i) {
                    deviations[i] = std::abs(residual_values[i] - residual_median);
                }
                const double sigma_mad = 1.4826 * medianValue(deviations);

                if (!std::isfinite(sigma_mad)) continue;
                double block_residual = 0.0;
                if (sigma_mad <= mad_epsilon) {
                    block_residual = residual_median;
                } else {
                    clipped_values.clear();
                    const double lower = residual_median
                                       - LensingConfig::bg_clip_low * sigma_mad;
                    const double upper = residual_median
                                       + LensingConfig::bg_clip_high * sigma_mad;
                    for (double residual : residual_values) {
                        if (residual >= lower && residual <= upper) {
                            clipped_values.push_back(residual);
                        }
                    }
                    if (clipped_values.size()
                        < static_cast<size_t>(LensingConfig::bg_min_clipped_pixels)) {
                        continue;
                    }

                    double residual_sum = 0.0;
                    for (double residual : clipped_values) residual_sum += residual;
                    block_residual = residual_sum
                                   / static_cast<double>(clipped_values.size());
                }
                if (!std::isfinite(block_residual)) continue;
                const double x_center = 0.5 * (frame.normX(xmin) + frame.normX(xmax - 1));
                const double y_center = 0.5 * (frame.normY(ymin) + frame.normY(ymax - 1));
                const double z = evaluateRough(x_center, y_center) + block_residual;
                if (!std::isfinite(x_center) || !std::isfinite(y_center) || !std::isfinite(z)) {
                    continue;
                }
                block_points.push_back({x_center, y_center, z});
            }
        }

        const auto hasQuadrantCoverage = [](const std::vector<Point3D>& points) {
            bool coverage[2][2] = {{false, false}, {false, false}};
            for (const Point3D& point : points) {
                if (!std::isfinite(point.x) || !std::isfinite(point.y)) continue;
                const int x_side = point.x < 0.0 ? 0 : 1;
                const int y_side = point.y < 0.0 ? 0 : 1;
                coverage[x_side][y_side] = true;
            }
            return coverage[0][0] && coverage[0][1]
                && coverage[1][0] && coverage[1][1];
        };

        if (block_points.size() < static_cast<size_t>(min_fit_blocks)
            || !hasQuadrantCoverage(block_points)) {
            std::cerr << "Error / setBackground insufficient block coverage: "
                      << block_points.size() << " of " << initial_block_count << std::endl;
            ierror = 1;
            return;
        }

        const bool use_profiles = profiles && profiles->spacing > 0;
        double cell_noise = 0.0;
        std::vector<double> pilot;
        UniversalUtils::fit2D(block_points, nct, ncx, pilot);
        if (!fitFailed(pilot, nct)) {
            auto refined = refineSkyBlocks(x_start, x_end, y_start, y_end, nx,
                                           use_profiles ? profiles->bins(width) : nbx,
                                           use_profiles ? profiles->bins(height) : nby,
                                           image, weight, x_coordinates, y_coordinates,
                                           nct, ncx, pilot, cell_noise);
            if (refined.size() >= static_cast<size_t>(min_fit_blocks)
                && hasQuadrantCoverage(refined)) block_points.swap(refined);
            else cell_noise = 0.0;
        }
        std::vector<Point3D> fit_points = block_points;
        std::vector<double> final_coeffs;
        std::vector<double> fit_residuals;
        fit_residuals.reserve(fit_points.size());
        double final_residual_median = 0.0;
        double final_sigma_mad = 0.0;

        for (int iter = 0; iter < LensingConfig::bg_fit_max_iter; ++iter) {
            UniversalUtils::fit2D(fit_points, nct, ncx, final_coeffs);
            if (fitFailed(final_coeffs, nct)) {
                std::cerr << "Error / setBackground final fit failed" << std::endl;
                ierror = 1;
                return;
            }

            fit_residuals.clear();
            for (const Point3D& point : fit_points) {
                const double residual = point.z
                    - UniversalUtils::funcVal(point.x, point.y, nct, ncx, final_coeffs);
                if (!std::isfinite(residual)) {
                    std::cerr << "Error / setBackground nonfinite model residual" << std::endl;
                    ierror = 1;
                    return;
                }
                fit_residuals.push_back(residual);
            }
            std::vector<double> median_residuals = fit_residuals;
            final_residual_median = medianValue(median_residuals);
            deviations.resize(fit_residuals.size());
            for (size_t i = 0; i < fit_residuals.size(); ++i) {
                deviations[i] = std::abs(fit_residuals[i] - final_residual_median);
            }
            final_sigma_mad = 1.4826 * medianValue(deviations);
            if (!std::isfinite(final_sigma_mad)) {
                std::cerr << "Error / setBackground nonfinite final MAD" << std::endl;
                ierror = 1;
                return;
            }
            if (final_sigma_mad <= mad_epsilon) break;

            const double clip_limit = LensingConfig::bg_fit_clip_sigma * final_sigma_mad;
            std::vector<Point3D> filtered_points;
            filtered_points.reserve(fit_points.size());
            for (size_t i = 0; i < fit_points.size(); ++i) {
                if (std::abs(fit_residuals[i] - final_residual_median) <= clip_limit) {
                    filtered_points.push_back(fit_points[i]);
                }
            }
            if (filtered_points.size() == fit_points.size()) break;
            if (filtered_points.size() < static_cast<size_t>(min_fit_blocks)
                || !hasQuadrantCoverage(filtered_points)) {
                // Reject this clipping step and retain the previous valid fit_points.
                break;
            }
            fit_points.swap(filtered_points);
        }

        UniversalUtils::fit2D(fit_points, nct, ncx, final_coeffs);
        if (fitFailed(final_coeffs, nct)) {
            std::cerr << "Error / setBackground final refit failed" << std::endl;
            ierror = 1;
            return;
        }

        const double x_low = frame.normX(x_start);
        const double x_high = frame.normX(x_end - 1);
        const double y_low = frame.normY(y_start);
        const double y_high = frame.normY(y_end - 1);
        const double x_mid = 0.5 * (x_low + x_high);
        const double y_mid = 0.5 * (y_low + y_high);
        const double validation_points[9][2] = {
            {x_low, y_low}, {x_low, y_high}, {x_high, y_low}, {x_high, y_high},
            {x_mid, y_low}, {x_mid, y_high}, {x_low, y_mid}, {x_high, y_mid},
            {x_mid, y_mid}
        };
        for (const auto& point : validation_points) {
            const double value = UniversalUtils::funcVal(
                point[0], point[1], nct, ncx, final_coeffs);
            if (!std::isfinite(value)) {
                std::cerr << "Error / setBackground nonfinite validation model" << std::endl;
                ierror = 1;
                return;
            }
        }
        fit_residuals.clear();
        for (const Point3D& point : fit_points) {
            fit_residuals.push_back(point.z
                - UniversalUtils::funcVal(point.x, point.y, nct, ncx, final_coeffs));
        }
        std::vector<double> median_residuals = fit_residuals;
        final_residual_median = medianValue(median_residuals);
        deviations.resize(fit_residuals.size());
        for (size_t i = 0; i < fit_residuals.size(); ++i) {
            deviations[i] = std::abs(fit_residuals[i] - final_residual_median);
        }
        final_sigma_mad = 1.4826 * medianValue(deviations);
        bg_coeffs = final_coeffs;
        if (use_profiles) {
            appendSkyProfiles(block_points, cell_noise, width, height, nct, ncx,
                              final_coeffs, *profiles);
        }

        std::cout << "setBackground blocks=" << initial_block_count
                  << " valid=" << block_points.size()
                  << " fit=" << fit_points.size()
                  << " residual_median=" << final_residual_median
                  << " residual_sigma_mad=" << final_sigma_mad << std::endl;

        // Apply only the final validated model. The rough predictor and block residuals never
        // write to image, so this is the one and only background subtraction.
        const UniversalUtils::PolynomialGridBasis final_basis(
            x_coordinates, y_coordinates, nct, ncx);
        for (int y = y_start; y < y_end; ++y) {
            for (int x = x_start; x < x_end; ++x) {
                const size_t index = static_cast<size_t>(y) * static_cast<size_t>(nx)
                                   + static_cast<size_t>(x);
                const double background = final_basis.evaluate(
                    x - x_start, y - y_start, final_coeffs);
                image[index] -= static_cast<float>(background);
            }
        }
    }

    void flattenChip(int x_start, int x_end, int y_start, int y_end, int nx, int ny, std::vector<float>& array,
                     int nct, int ncx, int& ierror) {
        if (ierror == 1) return;

        // numerical_fix F1: same defect and same cure as in setBackground.
        const SubRegionFrame frame(x_start, x_end, y_start, y_end);
        constexpr int npp = 1000;

        std::vector<float> pix(npp);
        std::vector<Point3D> arr2(npp);

      for (int i = 0; i < npp; ++i) {
          int ix = x_start + static_cast<int>(NumericalRecipes::ran1() * (x_end - x_start - 1));
          int iy = y_start + static_cast<int>(NumericalRecipes::ran1() * (y_end - y_start - 1));
          pix[i] = array[iy * nx + ix];
           arr2[i].x = frame.normX(ix);
           arr2[i].y = frame.normY(iy);
           arr2[i].z = pix[i];
       }

        std::sort(pix.begin(), pix.end());

        if (pix[0] == pix[npp - 1]) {
            ierror = 1;
            return;
        }

        double arr_min = pix[npp / 3 - 1];
        double arr_max = pix[(2 * npp) / 3 - 1];

        std::vector<Point3D> arr;
        arr.reserve(npp);
        for (int i = 0; i < npp; ++i) {
            if (arr2[i].z >= arr_min && arr2[i].z <= arr_max) {
                arr.push_back(arr2[i]);
            }
        }

        int nr = arr.size();
        if (nr < npp / 10) {
            ierror = 1;
            return;
        }

        std::vector<double> c_coeffs;
        UniversalUtils::fit2D(arr, nct, ncx, c_coeffs);

        // numerical_fix F1: evaluate on the same normalized frame used to fit.
        for (int i = x_start; i < x_end; ++i) {
            for (int j = y_start; j < y_end; ++j) {
                double x = frame.normX(i);
                double y = frame.normY(j);
                array[j * nx + i] -= UniversalUtils::funcVal(x, y, nct, ncx, c_coeffs);
            }
        }
    }

    // ==========================================
    // Function: Estimate, validate, and apply one amplifier's noise-sigma plane
    // Method: Use a lower-side width seed and a private symmetric clip mask.
    //         Fit squared differences on both diagonals of each valid square.
    // ==========================================
    void setSig(int x_start, int x_end, int y_start, int y_end, int nx, int ny,
                std::vector<float>& image, const std::vector<int>& weight,
                double& aa, double& bb, double& cc, int& ierror, double sig_scale) {
        aa = 0.0;
        bb = 0.0;
        cc = 0.0;
        if (ierror != 0) return;

        const size_t image_size = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        if (x_start < 0 || x_end > nx || y_start < 0 || y_end > ny
            || x_end <= x_start || y_end <= y_start
            || image.size() < image_size || weight.size() < image_size) {
            std::cerr << "Error / set_sig invalid amplifier geometry" << std::endl;
            ierror = 1;
            return;
        }
        if (!std::isfinite(sig_scale) || sig_scale <= 0.0) {
            std::cerr << "Error / set_sig invalid sig_scale" << std::endl;
            ierror = 1;
            return;
        }
        if (LensingConfig::sig_hist_nbin < 4
            || (LensingConfig::sig_hist_nbin % 2) != 0
            || LensingConfig::sig_clip_niter < 1) {
            std::cerr << "Error / set_sig invalid configured iteration" << std::endl;
            ierror = 1;
            return;
        }

        const int width = x_end - x_start;
        const int height = y_end - y_start;
        const int nbx = (width + LensingConfig::sig_blocksize - 1)
                      / LensingConfig::sig_blocksize;
        const int nby = (height + LensingConfig::sig_blocksize - 1)
                      / LensingConfig::sig_blocksize;
        if (nbx * nby > LensingConfig::sig_max_blocks) {
            std::cerr << "Error / set_sig block table overflow " << nbx * nby << std::endl;
            ierror = 1;
            return;
        }

        std::vector<double> block_medians;
        std::vector<double> block_sigmas;
        block_medians.reserve(static_cast<size_t>(nbx * nby));
        block_sigmas.reserve(static_cast<size_t>(nbx * nby));
        std::vector<double> block_values;
        block_values.reserve(LensingConfig::sig_block_max);

        for (int ib = 0; ib < nbx; ++ib) {
            const int xmin = x_start + binEdge(ib, width, nbx);
            const int xmax = x_start + binEdge(ib + 1, width, nbx);
            for (int jb = 0; jb < nby; ++jb) {
                const int ymin = y_start + binEdge(jb, height, nby);
                const int ymax = y_start + binEdge(jb + 1, height, nby);

                block_values.clear();
                for (int j = ymin; j < ymax; ++j) {
                    for (int i = xmin; i < xmax; ++i) {
                        const size_t idx = static_cast<size_t>(j) * nx + i;
                        if (weight[idx] <= 0) continue;
                        const double value = image[idx];
                        if (!std::isfinite(value)) {
                            std::cerr << "Error / set_sig nonfinite image pixel" << std::endl;
                            ierror = 1;
                            return;
                        }
                        block_values.push_back(value);
                    }
                }
                if (block_values.size() < static_cast<size_t>(LensingConfig::sig_min_block_pixels)) {
                    continue;
                }
                if (block_values.size() > static_cast<size_t>(LensingConfig::sig_block_max)) {
                    std::cerr << "Error / set_sig block buffer overflow" << std::endl;
                    ierror = 1;
                    return;
                }
                const double block_median = medianValue(block_values);

                block_values.clear();
                constexpr int lag = LensingConfig::sig_difference_lag;
                for (int j = ymin; j < ymax - lag; ++j) {
                    for (int i = xmin; i < xmax - lag; ++i) {
                        const size_t idx = static_cast<size_t>(j) * nx + i;
                        const size_t opposite = idx + lag * (nx + 1);
                        if (weight[idx] <= 0 || weight[opposite] <= 0 ||
                            weight[idx + lag] <= 0 || weight[opposite - lag] <= 0) continue;
                        const double pix = diagonalVariance(image, idx, opposite);
                        if (!std::isfinite(pix)) {
                            std::cerr << "Error / set_sig nonfinite block pix" << std::endl;
                            ierror = 1;
                            return;
                        }
                        block_values.push_back(pix);
                    }
                }
                if (block_values.size() < static_cast<size_t>(LensingConfig::sig_min_block_triples)) {
                    continue;
                }
                if (block_values.size() > static_cast<size_t>(LensingConfig::sig_block_max)) {
                    std::cerr << "Error / set_sig square buffer overflow" << std::endl;
                    ierror = 1;
                    return;
                }
                const double pix_median = medianValue(block_values);
                if (!std::isfinite(pix_median) || pix_median <= LensingConfig::sig_plane_min) {
                    continue;
                }
                block_medians.push_back(block_median);
                block_sigmas.push_back(std::sqrt(pix_median / LensingConfig::sig_median_ratio));
            }
        }

        if (block_medians.size() < static_cast<size_t>(LensingConfig::sig_min_blocks)
            || block_medians.size() < LensingConfig::sig_min_fit_frac * nbx * nby) {
            std::cerr << "Error / set_sig too few valid blocks " << block_medians.size() << std::endl;
            ierror = 1;
            return;
        }
        const double center_seed = medianValue(block_medians);
        const double sigma_seed = medianValue(block_sigmas);
        if (!std::isfinite(center_seed) || !std::isfinite(sigma_seed) || sigma_seed <= 0.0) {
            std::cerr << "Error / set_sig invalid mode seeds" << std::endl;
            ierror = 1;
            return;
        }

        std::vector<long> histogram(static_cast<size_t>(LensingConfig::sig_hist_nbin), 0);
        double hist_lo = center_seed - LensingConfig::sig_hist_range * sigma_seed;
        double hist_hi = center_seed + LensingConfig::sig_hist_range * sigma_seed;
        double hist_step = (hist_hi - hist_lo) / LensingConfig::sig_hist_nbin;
        if (!std::isfinite(hist_step) || hist_step <= 0.0) {
            std::cerr << "Error / set_sig invalid histogram range" << std::endl;
            ierror = 1;
            return;
        }

        long nhist = 0;
        for (int j = y_start; j < y_end; ++j) {
            for (int i = x_start; i < x_end; ++i) {
                const size_t idx = static_cast<size_t>(j) * nx + i;
                if (weight[idx] <= 0) continue;
                const double value = image[idx];
                if (!std::isfinite(value)) {
                    std::cerr << "Error / set_sig nonfinite mode pixel" << std::endl;
                    ierror = 1;
                    return;
                }
                if (value < hist_lo || value >= hist_hi) continue;
                int bin = static_cast<int>((value - hist_lo) / hist_step);
                bin = std::max(0, std::min(LensingConfig::sig_hist_nbin - 1, bin));
                ++histogram[static_cast<size_t>(bin)];
                ++nhist;
            }
        }

        int mode_bin = 2;
        long score_max = -1;
        for (int bin = 2; bin < LensingConfig::sig_hist_nbin - 2; ++bin) {
            const long score = histogram[bin - 2] + 2 * histogram[bin - 1]
                             + 3 * histogram[bin] + 2 * histogram[bin + 1]
                             + histogram[bin + 2];
            if (score > score_max) {
                score_max = score;
                mode_bin = bin;
            }
        }
        if (nhist < LensingConfig::sig_min_lower_count
            || histogram[mode_bin] < LensingConfig::sig_min_mode_count
            || mode_bin <= 2 || mode_bin >= LensingConfig::sig_hist_nbin - 3) {
            std::cerr << "Error / set_sig unresolved brightness mode" << std::endl;
            ierror = 1;
            return;
        }

        const long score_minus = histogram[mode_bin - 3] + 2 * histogram[mode_bin - 2]
                               + 3 * histogram[mode_bin - 1] + 2 * histogram[mode_bin]
                               + histogram[mode_bin + 1];
        const long score_center = histogram[mode_bin - 2] + 2 * histogram[mode_bin - 1]
                                + 3 * histogram[mode_bin] + 2 * histogram[mode_bin + 1]
                                + histogram[mode_bin + 2];
        const long score_plus = histogram[mode_bin - 1] + 2 * histogram[mode_bin]
                              + 3 * histogram[mode_bin + 1] + 2 * histogram[mode_bin + 2]
                              + histogram[mode_bin + 3];
        const double denominator = static_cast<double>(score_minus - 2 * score_center + score_plus);
        double delta = 0.0;
        if (denominator < 0.0) {
            delta = 0.5 * static_cast<double>(score_minus - score_plus) / denominator;
            delta = std::max(-0.5, std::min(0.5, delta));
        }
        const double center = hist_lo + (static_cast<double>(mode_bin) + 0.5 + delta) * hist_step;

        std::fill(histogram.begin(), histogram.end(), 0);
        hist_lo = center - LensingConfig::sig_hist_range * sigma_seed;
        hist_hi = center + LensingConfig::sig_hist_range * sigma_seed;
        hist_step = (hist_hi - hist_lo) / LensingConfig::sig_hist_nbin;
        for (int j = y_start; j < y_end; ++j) {
            for (int i = x_start; i < x_end; ++i) {
                const size_t idx = static_cast<size_t>(j) * nx + i;
                if (weight[idx] <= 0) continue;
                const double value = image[idx];
                if (value < hist_lo || value >= hist_hi) continue;
                int bin = static_cast<int>((value - hist_lo) / hist_step);
                bin = std::max(0, std::min(LensingConfig::sig_hist_nbin - 1, bin));
                ++histogram[static_cast<size_t>(bin)];
            }
        }

        long nbelow = 0;
        for (int bin = 0; bin < LensingConfig::sig_hist_nbin / 2; ++bin) {
            nbelow += histogram[static_cast<size_t>(bin)];
        }
        if (nbelow < LensingConfig::sig_min_lower_count) {
            std::cerr << "Error / set_sig too few lower-half pixels " << nbelow << std::endl;
            ierror = 1;
            return;
        }

        const double target = LensingConfig::sig_lower_quantile * static_cast<double>(nbelow);
        double cumulative = 0.0;
        int quantile_bin = -1;
        double quantile_value = 0.0;
        for (int bin = 0; bin < LensingConfig::sig_hist_nbin / 2; ++bin) {
            const long count = histogram[static_cast<size_t>(bin)];
            if (quantile_bin < 0 && count > 0 && cumulative + static_cast<double>(count) >= target) {
                double fraction = (target - cumulative) / static_cast<double>(count);
                fraction = std::max(0.0, std::min(1.0, fraction));
                quantile_value = hist_lo + (static_cast<double>(bin) + fraction) * hist_step;
                quantile_bin = bin;
            }
            cumulative += static_cast<double>(count);
        }
        const double sigma0 = center - quantile_value;
        if (quantile_bin < 0 || !std::isfinite(center) || !std::isfinite(sigma0)
            || sigma0 <= std::sqrt(LensingConfig::sig_plane_min)) {
            std::cerr << "Error / set_sig invalid mode width" << std::endl;
            ierror = 1;
            return;
        }

        SigPlane raw_plane;
        std::vector<unsigned char> src(image_size, 0);
        for (int iter = 0; iter < LensingConfig::sig_clip_niter; ++iter) {
            long nmask = 0;
            if (!buildSigPrivateMask(x_start, x_end, y_start, y_end, nx, image, weight,
                                     center, sigma0, sig_scale, iter > 0, raw_plane, src, nmask)) {
                std::cerr << "F6_DIAG mask " << x_start + 1 << " " << x_end << " " << iter + 1
                          << " " << center << " " << sigma0 << " " << nmask << std::endl;
                ierror = 1;
                return;
            }
            long npossible = 0;
            long nuse = 0;
            if (!fitSigMaskedPlane(x_start, x_end, y_start, y_end, nx, image, weight, src,
                                   block_sigmas.size(), sig_scale, raw_plane, npossible, nuse)) {
                std::cerr << "F6_DIAG fit " << x_start + 1 << " " << x_end << " " << iter + 1
                          << " " << center << " " << sigma0 << " " << nmask << " " << nuse
                          << " " << npossible << std::endl;
                ierror = 1;
                return;
            }
        }

        SigPlane scaled_plane{raw_plane.a * sig_scale,
                              raw_plane.b * sig_scale,
                              raw_plane.c * sig_scale};
        if (!std::isfinite(scaled_plane.a) || !std::isfinite(scaled_plane.b)
            || !std::isfinite(scaled_plane.c)) {
            std::cerr << "Error / set_sig nonfinite coefficients" << std::endl;
            ierror = 1;
            return;
        }
        double plane_min = 0.0;
        double plane_max = 0.0;
        if (!validateSigPlane(x_start, x_end, y_start, y_end, scaled_plane,
                              plane_min, plane_max)) {
            ierror = 1;
            return;
        }

        // Match the F77 real-coefficient inter-stage contract before mutating the image: validate
        // once in double precision, convert to the stored precision, then validate and apply that
        // exact plane so normap and the coefficients exported to the norm header cannot diverge.
        const SigPlane stored_plane{static_cast<double>(static_cast<float>(scaled_plane.a)),
                                    static_cast<double>(static_cast<float>(scaled_plane.b)),
                                    static_cast<double>(static_cast<float>(scaled_plane.c))};
        if (!std::isfinite(stored_plane.a) || !std::isfinite(stored_plane.b)
            || !std::isfinite(stored_plane.c)
            || !validateSigPlane(x_start, x_end, y_start, y_end, stored_plane,
                                 plane_min, plane_max)) {
            ierror = 1;
            return;
        }
        aa = stored_plane.a;
        bb = stored_plane.b;
        cc = stored_plane.c;
        applySigPlane(x_start, x_end, y_start, y_end, nx, image, stored_plane);
    }

    // ==========================================
    // Function: Locate detector defects in one preprocessed CCD
    // Method: Reserve edges and only a real amplifier seam. Protect detected
    //         footprints during the entropy test before expanding true defects.
    // ==========================================
    void locateDefects(int nx, int ny, std::vector<float> map, std::vector<float>& normap,
                       std::vector<int>& weight, int area_max, int area_thresh, int& ierror,
                       int ccd_split) {
        if (ierror != 0) return;

        constexpr int margin = 10;
        constexpr double defect_halo_thresh = 1.0;
        constexpr int y_smooth = 200;
        constexpr int x_smooth = 100;

        if (nx <= 2 * margin || ny <= 2 * margin) {
            ierror = 1;
            return;
        }
        for (int y = 0; y < ny; ++y) {
            const auto row = weight.begin() + y * nx;
            if (y < margin || y >= ny - margin) {
                std::fill_n(row, nx, 0);
                continue;
            }
            std::fill_n(row, margin, 0);
            std::fill_n(row + nx - margin, margin, 0);
            if (ccd_split == 2) {
                std::fill(row + nx / 2 - margin, row + nx / 2 + margin, 0);
            }
        }

        // The chip worker transfers its last use of the calibrated plane.
        for (int i = 0; i < nx * ny; ++i) {
            map[i] = UniversalUtils::loga(map[i], 1);
        }

        // The identity transform needs no extra copy of the logarithmic map.
        {
            std::vector<float> smooth;
            ImageProcessing::smoothImage55(nx, ny, map, 1, smooth);
            for (std::size_t i = 0; i < map.size(); ++i) map[i] -= smooth[i];
        }

        std::vector<float> diffx(nx * ny);
        std::vector<float> diffy(nx * ny);
        for (int y = 0; y < ny; ++y) {
            int next_y = (y + 1) % ny;
            for (int x = 0; x < nx; ++x) {
                int next_x = (x + 1) % nx;
                diffx[y * nx + x] = map[y * nx + x] - map[y * nx + next_x];
                diffy[y * nx + x] = map[y * nx + x] - map[next_y * nx + x];
            }
        }

        float sigx = 0.0f, medx = 0.0f, sigy = 0.0f, medy = 0.0f;
        // Gradients live on edges. Exclude the periodic wrap sample, then
        // reject the larger high-pass excursion at either end of a sharp edge.
        ImageProcessing::getSigMed(nx - 1, ny, diffx, sigx, medx, nx);
        ImageProcessing::getSigMed(nx, ny - 1, diffy, sigy, medy);
        for (int y = margin - 1; y < ny - margin; ++y) {
            for (int x = margin - 1; x < nx - margin; ++x) {
                const int i = y * nx + x;
                if (sigx > 0 && std::abs(diffx[i] - medx) > 8.0f * sigx) {
                    const float a = std::abs(map[i]), b = std::abs(map[i + 1]);
                    if (a >= b) weight[i] = 0;
                    if (b >= a) weight[i + 1] = 0;
                }
                if (sigy > 0 && std::abs(diffy[i] - medy) > 8.0f * sigy) {
                    const float a = std::abs(map[i]), b = std::abs(map[i + nx]);
                    if (a >= b) weight[i] = 0;
                    if (b >= a) weight[i + nx] = 0;
                }
            }
        }

        std::vector<float>().swap(map);
        maskSourceRegions(nx, ny, weight, normap, area_max, defect_halo_thresh * 2.0, area_thresh);
        detectStripes(nx, ny, normap, weight, x_smooth, y_smooth);
        detectArtificialStripes(nx, ny, weight, diffx, diffy, sigx, sigy, medx, medy);
        std::vector<float>().swap(diffx);
        std::vector<float>().swap(diffy);
        for (int i = 0; i < nx * ny; ++i) {
            if (weight[i] > 1) weight[i] = 1;
        }
        detectStellarHalo(nx, ny, normap, weight, area_max, defect_halo_thresh);
        detectDent(nx, ny, normap, weight, area_max, defect_halo_thresh);
    }

    // ==========================================
    // Function: Classify each eight-connected island exactly once
    // Method: Clear the discovery bit when queued and defer the decision
    //         until the full area and any contact with a defect are known.
    //         The byte map and queue are reused for every island in a pass.
    // ==========================================
    template<class IsMember>
    static void labelRegions(int nx, int ny, std::vector<int>& weight, IsMember member,
                             int minimum, int label, bool merge_touching = false) {
        std::vector<unsigned char> pending(static_cast<std::size_t>(nx) * ny);
        for (std::size_t i = 0; i < pending.size(); ++i) pending[i] = member(i);
        std::vector<int> component;
        for (int start = 0; start < nx * ny; ++start) {
            if (!pending[start]) continue;
            component.clear();
            component.push_back(start);
            pending[start] = 0;
            bool touches = false;
            for (std::size_t head = 0; head < component.size(); ++head) {
                const int x = component[head] % nx, y = component[head] / nx;
                for (int yy = std::max(0, y - 1); yy <= std::min(ny - 1, y + 1); ++yy) {
                    for (int xx = std::max(0, x - 1); xx <= std::min(nx - 1, x + 1); ++xx) {
                        const int next = yy * nx + xx;
                        if (merge_touching && weight[next] == 0) touches = true;
                        if (!pending[next]) continue;
                        pending[next] = 0;
                        component.push_back(next);
                    }
                }
            }
            if (touches || static_cast<int>(component.size()) >= minimum) {
                for (const int pixel : component) weight[pixel] = label;
            }
        }
    }

    // ==========================================
    // Function: Merge defect-connected source regions
    // Method: Discard the entire super-threshold component if it contacts a
    //         masked pixel or reaches the configured stamp-area limit.
    // ==========================================
    void mergeDefects(int nx, int ny, std::vector<int>& weight, const std::vector<float>& normap,
                      int area_max, double source_thresh, int /*area_thresh*/, int& ierror) {
        if (ierror != 0) return;
        labelRegions(nx, ny, weight, [&](std::size_t i) {
            return weight[i] == 1 && normap[i] >= source_thresh;
        }, area_max, 0, true);
    }

    // ==========================================
    // Function: Reject low-entropy artifacts without erasing isolated source rims
    // Method: Require anomalous entropy on the two edges bracketing a pixel
    //         in either direction. Check the full component against the
    //         protected source rim before applying the mask.
    // ==========================================
    void detectArtificialStripes(int nx, int ny, std::vector<int>& weight,
                                 const std::vector<float>& diffx, const std::vector<float>& diffy,
                                 float sigx, float sigy, float medx, float medy) {
        const int pixelCount = nx * ny;
        std::vector<unsigned char> candidate(pixelCount, 0);
        {
            std::vector<float> entropy;
            const auto markOutliers = [&](const std::vector<float>& diff, float sigma, float median,
                                          bool horizontal) {
                ImageProcessing::getEntropy(nx, ny, diff, sigma, median, 2, entropy);
                float entropySigma = 0.0f, entropyMedian = 0.0f;
                ImageProcessing::getSigMed(horizontal ? nx - 1 : nx, horizontal ? ny : ny - 1, entropy,
                                           entropySigma, entropyMedian, nx);
                const int step = horizontal ? 1 : nx;
                const float limit = 10.0f * entropySigma;
                for (int y = 1; y < ny - 1; ++y) {
                    for (int x = 1; x < nx - 1; ++x) {
                        const int i = y * nx + x;
                        if (weight[i] == 1 && std::abs(entropy[i] - entropyMedian) > limit &&
                            std::abs(entropy[i - step] - entropyMedian) > limit) {
                            candidate[i] = 1;
                        }
                    }
                }
            };
            markOutliers(diffx, sigx, medx, true);
            markOutliers(diffy, sigy, medy, false);
        }

        // mergeDefects rejects an entire source for one adjacent bad pixel.
        // Suppress an entropy component only if every pixel lies on the
        // one-pixel rim of sources marked by maskSourceRegions (weight == 2).
        std::vector<int> component;
        for (int i = 0; i < pixelCount; ++i) {
            if (!candidate[i]) continue;
            candidate[i] = 0;
            component.clear();
            component.push_back(i);
            bool extendsBeyondRim = false;
            for (size_t head = 0; head < component.size(); ++head) {
                const int x = component[head] % nx;
                const int y = component[head] / nx;
                bool touchesSource = false;
                for (int yy = std::max(y - 1, 0); yy <= std::min(y + 1, ny - 1); ++yy) {
                    for (int xx = std::max(x - 1, 0); xx <= std::min(x + 1, nx - 1); ++xx) {
                        const int neighbor = yy * nx + xx;
                        if (weight[neighbor] == 2) touchesSource = true;
                        if (candidate[neighbor]) {
                            candidate[neighbor] = 0;
                            component.push_back(neighbor);
                        }
                    }
                }
                if (!touchesSource) extendsBeyondRim = true;
            }
            if (extendsBeyondRim) {
                for (int pixel : component) weight[pixel] = 0;
            }
        }
    }

    // ==========================================
    // Function: Protect the full footprints of significant source islands
    // Method: Apply the area threshold to complete eight-connected islands.
    // ==========================================
    void maskSourceRegions(int nx, int ny, std::vector<int>& weight, const std::vector<float>& normap,
                           int area_max, double source_thresh, int area_thresh) {
        labelRegions(nx, ny, weight, [&](std::size_t i) {
            return weight[i] == 1 && normap[i] >= source_thresh;
        }, std::min(area_max, area_thresh), 2);
    }

    // ==========================================
    // Function: Measure both directions of a line defect before changing the mask
    // Method: Limit individual sky excursions and omit source footprints.
    //         A bright track may itself form an island. Count its narrow
    //         pixels only when both transverse neighbours are usable sky.
    // ==========================================
    void detectStripes(int nx, int ny, const std::vector<float>& normap,
                       std::vector<int>& weight, int x_smooth, int y_smooth) {
        if (nx <= 0 || ny <= 0 || x_smooth <= 0 || y_smooth <= 0) return;
        const auto xs = stripeEdges(nx, x_smooth), ys = stripeEdges(ny, y_smooth);
        const int cols = static_cast<int>(xs.size()) - 1, rows = static_cast<int>(ys.size()) - 1;
        const float empty = std::numeric_limits<float>::quiet_NaN();
        std::vector<float> xmap(cols * ny, empty), ymap(rows * nx, empty);
        std::vector<unsigned char> xflag(xmap.size()), yflag(ymap.size());
        std::vector<double> colSum(nx);
        std::vector<int> colCount(nx), brightColumn(nx);
        for (int by = 0; by < rows; ++by) {
            std::fill(colSum.begin(), colSum.end(), 0.0);
            std::fill(colCount.begin(), colCount.end(), 0);
            std::fill(brightColumn.begin(), brightColumn.end(), 0);
            for (int y = ys[by]; y < ys[by + 1]; ++y) {
                for (int bx = 0; bx < cols; ++bx) {
                    double sum = 0.0;
                    int count = 0, brightRow = 0;
                    for (int x = xs[bx]; x < xs[bx + 1]; ++x) {
                        const int i = y * nx + x;
                        if (weight[i] == 1) {
                            const float value = std::clamp(normap[i], -3.5f, 3.5f);
                            sum += value;
                            ++count;
                            colSum[x] += value;
                            ++colCount[x];
                        } else if (weight[i] == 2 && normap[i] >= LensingConfig::source_thresh) {
                            if (y > 0 && y + 1 < ny && weight[i - nx] == 1 && weight[i + nx] == 1) ++brightRow;
                            if (x > 0 && x + 1 < nx && weight[i - 1] == 1 && weight[i + 1] == 1) ++brightColumn[x];
                        }
                    }
                    const int index = y * cols + bx;
                    if (count) xmap[index] = static_cast<float>(sum / std::sqrt(count));
                    xflag[index] = brightTrack(brightRow, xs[bx + 1] - xs[bx]);
                }
            }
            for (int x = 0; x < nx; ++x) {
                const int index = x * rows + by;
                if (colCount[x]) ymap[index] = static_cast<float>(colSum[x] / std::sqrt(colCount[x]));
                yflag[index] = brightTrack(brightColumn[x], ys[by + 1] - ys[by]);
            }
        }
        // Decide both directions before applying either mask. The second
        // projection must see the same unmodified source footprints as the first.
        rejectStripes(xmap, cols, xflag, [&](int i, double minimum) {
            const int bx = i % cols;
            return supportedBySky(nx, ny, normap, weight, xs[bx], xs[bx + 1], i / cols, true, minimum);
        });
        rejectStripes(ymap, rows, yflag, [&](int i, double minimum) {
            const int by = i % rows;
            return supportedBySky(nx, ny, normap, weight, ys[by], ys[by + 1], i / rows, false, minimum);
        });
        for (int i = 0; i < static_cast<int>(xflag.size()); ++i) {
            if (!xflag[i]) continue;
            const int y = i / cols, bx = i % cols;
            const auto row = weight.begin() + y * nx;
            std::fill(row + xs[bx], row + xs[bx + 1], 0);
        }
        for (int i = 0; i < static_cast<int>(yflag.size()); ++i) {
            if (!yflag[i]) continue;
            const int x = i / rows, by = i % rows;
            for (int y = ys[by]; y < ys[by + 1]; ++y) weight[y * nx + x] = 0;
        }
    }

    // ==========================================
    // Function: Mask large positive halos in the smoothed signal-to-noise map
    // Method: Apply the area threshold to complete eight-connected islands.
    // ==========================================
    void detectStellarHalo(int nx, int ny, const std::vector<float>& normap, std::vector<int>& weight,
                           int npmax, double defect_halo_thresh) {
        std::vector<float> smoothed;
        ImageProcessing::smoothImage55(nx, ny, normap, 1, smoothed);
        labelRegions(nx, ny, weight, [&](std::size_t i) {
            return smoothed[i] >= defect_halo_thresh;
        }, npmax, 0);
    }

    // ==========================================
    // Function: Mask extended negative excursions
    // Method: Apply the area threshold to complete eight-connected islands.
    // ==========================================
    void detectDent(int nx, int ny, const std::vector<float>& normap, std::vector<int>& weight,
                    int npmax, double defect_halo_thresh) {
        labelRegions(nx, ny, weight, [&](std::size_t i) {
            return normap[i] <= -defect_halo_thresh;
        }, npmax, 0);
    }

}
