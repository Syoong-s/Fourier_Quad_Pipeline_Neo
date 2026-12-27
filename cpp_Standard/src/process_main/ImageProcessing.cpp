#include "process_main/ImageProcessing.hpp"
#include "general/NumericalRecipes.hpp"
#include "process_main/UniversalUtils.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <complex>
#include <memory>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>
#include <array>
#include <Eigen/Dense>
#include <fftw3.h>

namespace ImageProcessing {

    namespace {
        // ==========================================
        // Function: Resolve one periodic image coordinate
        // Method: Normalize a signed remainder into the positive grid extent.
        // ==========================================
        int periodicIndex(std::int64_t coordinate, int extent) {
            const int remainder = static_cast<int>(coordinate % extent);
            return remainder < 0 ? remainder + extent : remainder;
        }

        // ==========================================
        // Function: Convert F77 stamp(x,y) coordinates to C++ row-major storage
        // Method: Preserve the first-dimension x convention in y*n+x vectors.
        // ==========================================
        inline std::size_t stampIndex(int x, int y, int n) {
            return static_cast<std::size_t>(y) * n + x;
        }

        // ==========================================
        // Class: Reusable correlated-fill inverse FFT workspace
        // Method: Bind one backward FFTW plan to a fixed synthesis grid and copy each Hermitian
        //         realization into the persistent buffer before execution.
        // ==========================================
        class SynthesisInverseWorkspace {
        public:
            // ==========================================
            // Function: Construct one fixed-side correlated-fill inverse transform
            // Method: Allocate persistent complex storage and bind an in-place backward FFTW plan.
            // ==========================================
            explicit SynthesisInverseWorkspace(int size)
                : size_(size),
                  buffer_(static_cast<std::size_t>(size) * static_cast<std::size_t>(size)) {
                backward_ = fftwf_plan_dft_2d(
                    size_, size_, data(), data(), FFTW_BACKWARD, FFTW_ESTIMATE);
            }

            // ==========================================
            // Function: Destroy the correlated-fill inverse transform
            // Method: Release the plan while its bound vector storage is still alive.
            // ==========================================
            ~SynthesisInverseWorkspace() {
                if (backward_ != nullptr) fftwf_destroy_plan(backward_);
            }

            SynthesisInverseWorkspace(const SynthesisInverseWorkspace&) = delete;
            SynthesisInverseWorkspace& operator=(const SynthesisInverseWorkspace&) = delete;

            // ==========================================
            // Function: Report whether the inverse plan was created
            // Method: Validate the sole FFTW handle required by execution.
            // ==========================================
            bool valid() const {
                return backward_ != nullptr;
            }

            // ==========================================
            // Function: Return the synthesis-grid side used as the cache key
            // Method: Expose the immutable constructor size.
            // ==========================================
            int size() const {
                return size_;
            }

            // ==========================================
            // Function: Inverse-transform one normalized Hermitian spectrum
            // Method: Copy into bound storage and execute the unnormalized backward plan.
            // ==========================================
            void execute(const std::vector<std::complex<float>>& fourierNoise) {
                std::copy(fourierNoise.begin(), fourierNoise.end(), buffer_.begin());
                fftwf_execute(backward_);
            }

            // ==========================================
            // Function: Read one synthesized real-space complex sample
            // Method: Return the immutable post-transform buffer value for validation/cropping.
            // ==========================================
            const std::complex<float>& value(std::size_t index) const {
                return buffer_[index];
            }

        private:
            // ==========================================
            // Function: Access persistent storage through FFTW's complex ABI
            // Method: Reinterpret the std::complex buffer used throughout ImageProcessing.
            // ==========================================
            fftwf_complex* data() {
                return reinterpret_cast<fftwf_complex*>(buffer_.data());
            }

            int size_ = 0;
            std::vector<std::complex<float>> buffer_;
            fftwf_plan backward_ = nullptr;
        };

        // ==========================================
        // Function: Reuse the current thread's correlated-fill inverse FFT plan
        // Method: Rebuild only when the derived synthesis side changes, never once per source.
        // ==========================================
        SynthesisInverseWorkspace& synthesisInverseWorkspace(int size) {
            thread_local std::unique_ptr<SynthesisInverseWorkspace> workspace;
            if (!workspace || workspace->size() != size) {
                workspace = std::make_unique<SynthesisInverseWorkspace>(size);
            }
            return *workspace;
        }

        // ==========================================
        // Class: Own one aligned ordinary complex FFT workspace
        // Method: Bind the plan to persistent FFTW-allocated storage and retain
        //         the existing forward normalization for every execution.
        // ==========================================
        class ComplexFFTWorkspace {
        public:
            // ==========================================
            // Function: Prepare a fixed-shape transform
            // Method: Allocate aligned storage once and create its in-place plan.
            // ==========================================
            ComplexFFTWorkspace(int nx, int ny, int direction)
                : nx_(nx), ny_(ny), direction_(direction),
                  count_(static_cast<std::size_t>(nx) * ny) {
                data_ = reinterpret_cast<std::complex<float>*>(fftwf_alloc_complex(count_));
                if (data_ == nullptr) throw std::bad_alloc();
                std::uninitialized_default_construct_n(data_, count_);
                auto* fftw_data = reinterpret_cast<fftwf_complex*>(data_);
                plan_ = fftwf_plan_dft_2d(
                    ny_, nx_, fftw_data, fftw_data, direction_, FFTW_ESTIMATE);
                if (plan_ == nullptr) {
                    std::destroy_n(data_, count_);
                    fftwf_free(data_);
                    throw std::runtime_error("cannot create ordinary complex FFT plan");
                }
            }

            // ==========================================
            // Function: Release the transform and its bound storage
            // Method: Destroy the plan before freeing its input/output buffer.
            // ==========================================
            ~ComplexFFTWorkspace() {
                fftwf_destroy_plan(plan_);
                std::destroy_n(data_, count_);
                fftwf_free(data_);
            }

            ComplexFFTWorkspace(const ComplexFFTWorkspace&) = delete;
            ComplexFFTWorkspace& operator=(const ComplexFFTWorkspace&) = delete;

            // ==========================================
            // Function: Check the dimensions used to create this workspace
            // Method: Compare the fixed shape for bounded per-direction reuse.
            // ==========================================
            bool matches(int nx, int ny) const {
                return nx_ == nx && ny_ == ny;
            }

            // ==========================================
            // Function: Access one aligned complex sample
            // Method: Preserve the caller's complex representation in aligned storage.
            // ==========================================
            std::complex<float>& value(std::size_t index) {
                return data_[index];
            }

            // ==========================================
            // Function: Execute the retained ordinary transform
            // Method: Normalize forward samples by the original grid area.
            // ==========================================
            void execute() {
                fftwf_execute(plan_);
                if (direction_ == FFTW_FORWARD) {
                    const float norm = 1.0f / static_cast<float>(count_);
                    for (std::size_t index = 0; index < count_; ++index) {
                        data_[index] *= norm;
                    }
                }
            }

        private:
            int nx_;
            int ny_;
            int direction_;
            std::size_t count_;
            std::complex<float>* data_ = nullptr;
            fftwf_plan plan_ = nullptr;
        };

        // ==========================================
        // Function: Reuse ordinary forward and backward FFT workspaces
        // Method: Retain one shape per direction on each thread and rebuild
        //         only the workspace whose requested dimensions change.
        // ==========================================
        ComplexFFTWorkspace& complexFFTWorkspace(int nx, int ny, int direction) {
            thread_local std::unique_ptr<ComplexFFTWorkspace> forward;
            thread_local std::unique_ptr<ComplexFFTWorkspace> backward;
            auto& workspace = direction == FFTW_FORWARD ? forward : backward;
            if (!workspace || !workspace->matches(nx, ny)) {
                workspace = std::make_unique<ComplexFFTWorkspace>(nx, ny, direction);
            }
            return *workspace;
        }

        // ==========================================
        // Class: Own an aligned batch of real-to-complex Fourier transforms
        // Method: Retain one FFTW plan and half spectra, then reconstruct each
        //         full shifted power image with the original float operations.
        // ==========================================
        class RealPowerFFTWorkspace {
        public:
            // ==========================================
            // Function: Prepare one fixed-shape real FFT batch
            // Method: Allocate independent input/output buffers and bind the
            //         exact batch length so a partial batch performs useful work.
            // ==========================================
            RealPowerFFTWorkspace(int nx, int ny, int count)
                : nx_(nx), ny_(ny), count_(count), half_width_(nx / 2 + 1),
                  elements_(static_cast<std::size_t>(nx) * ny),
                  spectrum_elements_(static_cast<std::size_t>(half_width_) * ny),
                  shifted_x_(nx), shifted_y_(ny) {
                if (elements_ > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
                    throw std::invalid_argument("real FFT stamp exceeds FFTW batch stride range");
                }
                input_.reset(fftwf_alloc_real(elements_ * count_));
                spectrum_.reset(reinterpret_cast<std::complex<float>*>(
                    fftwf_alloc_complex(spectrum_elements_ * count_)));
                if (!input_ || !spectrum_) throw std::bad_alloc();
                std::uninitialized_default_construct_n(spectrum_.get(), spectrum_elements_ * count_);
                const int dimensions[2] = {ny_, nx_};
                plan_ = fftwf_plan_many_dft_r2c(
                    2, dimensions, count_, input_.get(), nullptr,
                    1, static_cast<int>(elements_),
                    reinterpret_cast<fftwf_complex*>(spectrum_.get()), nullptr,
                    1, static_cast<int>(spectrum_elements_), FFTW_ESTIMATE);
                if (plan_ == nullptr) {
                    std::destroy_n(spectrum_.get(), spectrum_elements_ * count_);
                    throw std::runtime_error("cannot create real FFT batch plan");
                }
                for (int x = 0; x < nx_; ++x) {
                    shifted_x_[x] = periodicIndex(static_cast<std::int64_t>(x) + nx_ / 2, nx_);
                }
                for (int y = 0; y < ny_; ++y) {
                    shifted_y_[y] = periodicIndex(static_cast<std::int64_t>(y) + ny_ / 2, ny_);
                }
            }

            // ==========================================
            // Function: Release the batch plan before its bound buffers
            // Method: Let the FFTW buffer owners complete cleanup after the plan.
            // ==========================================
            ~RealPowerFFTWorkspace() {
                if (plan_ != nullptr) fftwf_destroy_plan(plan_);
                std::destroy_n(spectrum_.get(), spectrum_elements_ * count_);
            }

            RealPowerFFTWorkspace(const RealPowerFFTWorkspace&) = delete;
            RealPowerFFTWorkspace& operator=(const RealPowerFFTWorkspace&) = delete;

            // ==========================================
            // Function: Check the geometry and exact transform count
            // Method: Reuse a plan only for its original FFTW layout.
            // ==========================================
            bool matches(int nx, int ny, int count) const {
                return nx == nx_ && ny == ny_ && count == count_;
            }

            // ==========================================
            // Function: Transform a complete contiguous real batch
            // Method: Copy before output resizing so caller input/output aliasing
            //         remains safe, execute the independent FFTs, and normalize
            //         persistent complex objects before magnitude evaluation.
            // ==========================================
            void transform(const float* maps) {
                std::copy_n(maps, elements_ * count_, input_.get());
                fftwf_execute(plan_);
                const float norm = 1.0f / static_cast<float>(elements_);
                for (std::size_t index = 0; index < spectrum_elements_ * count_; ++index) {
                    spectrum_.get()[index] *= norm;
                }
            }

            // ==========================================
            // Function: Reconstruct normalized full-grid shifted power
            // Method: Normalize real/imaginary components before magnitude and
            //         squaring, and mirror only omitted Hermitian coefficients.
            // ==========================================
            void writePower(float* output, double* center_power) const {
                for (int stamp = 0; stamp < count_; ++stamp) {
                    float* power = output + static_cast<std::size_t>(stamp) * elements_;
                    const auto* spectrum = spectrum_.get()
                        + static_cast<std::size_t>(stamp) * spectrum_elements_;
                    for (int y = 0; y < ny_; ++y) {
                        const std::size_t row = static_cast<std::size_t>(shifted_y_[y]) * nx_;
                        const int mirror_y = y == 0 ? 0 : ny_ - y;
                        const std::size_t mirror_row =
                            static_cast<std::size_t>(shifted_y_[mirror_y]) * nx_;
                        for (int x = 0; x < half_width_; ++x) {
                            const std::size_t index = static_cast<std::size_t>(y) * half_width_ + x;
                            const float magnitude = std::abs(spectrum[index]);
                            const float squared = magnitude * magnitude;
                            power[row + shifted_x_[x]] = squared;
                            if (x > 0 && x != nx_ - x) {
                                power[mirror_row + shifted_x_[nx_ - x]] = squared;
                            }
                        }
                    }
                    if (center_power != nullptr) {
                        center_power[stamp] = power[static_cast<std::size_t>(ny_ / 2) * nx_ + nx_ / 2];
                    }
                }
            }

        private:
            int nx_;
            int ny_;
            int count_;
            int half_width_;
            std::size_t elements_;
            std::size_t spectrum_elements_;
            std::vector<int> shifted_x_;
            std::vector<int> shifted_y_;
            std::unique_ptr<float, decltype(&fftwf_free)> input_{nullptr, &fftwf_free};
            std::unique_ptr<std::complex<float>, decltype(&fftwf_free)> spectrum_{nullptr, &fftwf_free};
            fftwf_plan plan_ = nullptr;
        };

        // ==========================================
        // Function: Reuse single, full, and partial real FFT batch workspaces
        // Method: Keep bounded per-thread plan slots so CCD tails preserve the
        //         full-batch plan and standalone transforms retain their plan.
        // ==========================================
        RealPowerFFTWorkspace& realPowerFFTWorkspace(int nx, int ny, int count) {
            thread_local std::unique_ptr<RealPowerFFTWorkspace> single;
            thread_local std::unique_ptr<RealPowerFFTWorkspace> full;
            thread_local std::unique_ptr<RealPowerFFTWorkspace> partial;
            auto& workspace = count == 1 ? single
                : count == power_fft_batch_size ? full : partial;
            if (!workspace || !workspace->matches(nx, ny, count)) {
                workspace = std::make_unique<RealPowerFFTWorkspace>(nx, ny, count);
            }
            return *workspace;
        }

        // ==========================================
        // Function: Derive the signed-safe logarithmic smoothing offset
        // Method: Validate every input pixel and retain the established extrema,
        //         scale floor, and double-precision offset arithmetic.
        // ==========================================
        bool logarithmicPowerOffset(const std::vector<float>& map, double& offset) {
            if (map.empty()) return false;
            double minimum = static_cast<double>(map.front());
            double maximum = minimum;
            for (float value : map) {
                if (!std::isfinite(value)) return false;
                minimum = std::min(minimum, static_cast<double>(value));
                maximum = std::max(maximum, static_cast<double>(value));
            }
            const double span = maximum - minimum;
            const double scale = std::max({std::abs(minimum), std::abs(maximum), span, 1.0e-20});
            const double legacy_offset = 1.0e-4 * span;
            const double epsilon = 1.0e-4 * scale;
            offset = std::max(legacy_offset, -minimum + epsilon);
            return true;
        }
    }

    // ==========================================
    // Function: Grow and mask all unrelated islands on a stamp
    // Method: Expand bright cores and initial bad pixels once, then add
    //         their two-pixel rim. A collision with the target fails the
    //         stamp before the caller's weights change.
    // ==========================================
    static bool maskNeighbours(int n, const std::vector<float>& stamp, double threshold,
                               std::vector<int>& mark, std::vector<int>& weight,
                               std::vector<int>& pending) {
        for (int i = 0; i < n * n; ++i) {
            if (mark[i] == 1) pending.push_back(i);
        }
        for (std::size_t head = 0; head < pending.size(); ++head) {
            const int x = pending[head] % n, y = pending[head] / n;
            for (int yy = std::max(y - 1, 0); yy <= std::min(y + 1, n - 1); ++yy) {
                for (int xx = std::max(x - 1, 0); xx <= std::min(x + 1, n - 1); ++xx) {
                    const int i = yy * n + xx;
                    if (mark[i] == 0 && stamp[i] >= threshold) {
                        mark[i] = 1;
                        pending.push_back(i);
                    }
                }
            }
        }
        if (pending.empty()) return true;
        for (const int index : pending) {
            const int x = index % n, y = index / n;
            for (int yy = std::max(y - 2, 0); yy <= std::min(y + 2, n - 1); ++yy) {
                for (int xx = std::max(x - 2, 0); xx <= std::min(x + 2, n - 1); ++xx) {
                    const int i = yy * n + xx;
                    if (mark[i] == 2) return false;
                    mark[i] = 1;
                }
            }
        }
        for (int i = 0; i < n * n; ++i) {
            if (mark[i] == 1) weight[i] = 0;
        }
        return true;
    }

    // ==========================================
    // Function: Confirm faint emission at an external catalogue position
    // Method: A detached core at most one pixel beyond the footprint limit
    //         needs an intact, centred aperture with independent spatial
    //         support. Measure on the plane-subtracted, undecorated stamp.
    // ==========================================
    static bool hasProjectedSignal(int n, const std::vector<float>& stamp,
                                   const std::vector<int>& weight, double sig,
                                   SourceAnchor anchor, double peakDistance2) {
        constexpr double radius = 3.5, width = 1.75;
        const double maxDistance = std::min(3.0, anchor.tolerance + 1.0);
        if (n < 9 || anchor.tolerance <= 0.0 || peakDistance2 > maxDistance * maxDistance) {
            return false;
        }
        const int cc = n / 2;
        double flux = 0.0, power = 0.0, mx = 0.0, my = 0.0;
        for (int y = cc - 4; y <= cc + 4; ++y) {
            for (int x = cc - 4; x <= cc + 4; ++x) {
                const double dx = x - cc - anchor.dx, dy = y - cc - anchor.dy;
                const double r2 = dx * dx + dy * dy;
                if (r2 > radius * radius) continue;
                const auto i = stampIndex(x, y, n);
                if (weight[i] <= 0) return false;
                const double w = std::exp(-r2 / (2.0 * width * width));
                const double value = w * stamp[i];
                flux += value;
                power += w * w;
                mx += value * dx;
                my += value * dy;
            }
        }
        // Use an S/N proxy and require the weighted centroid within one pixel.
        return flux >= 5.0 * sig * std::sqrt(power) && mx * mx + my * my <= flux * flux;
    }

    // ==========================================
    // Function: Detect and mask the primary source on a stamp
    // Method: Grow from the blind detection or the nearest projected core.
    //         Require the island itself to reach the requested position,
    //         allowing an offset peak for resolved or asymmetric objects.
    // ==========================================
    void markSource(int n, const std::vector<float>& stamp, std::vector<int>& weight, double sig, 
                    double source_thresh, double core_thresh, int boundx[2], int boundy[2], 
                    double& total_flux, int& total_area, double& peak, double& half_light_flux, 
                    int& half_light_area, int& flag, double& radius, int& xp, int& yp,
                    SourceAnchor anchor) {
        
        int cc = n / 2;
        double r2min = n * n * 2.0;
        int ix = -1;
        int iy = -1;
        double r2_thresh = std::pow(n / 8.0, 2);

        // Keep both target and neighbour decisions on one width. The original
        // sig still normalizes peak and flux and sets the physical saturation cut.
        const double checkSigma = anchor.mode == SourceAnchor::Projected && anchor.projectedSigma > 0.
                                ? anchor.projectedSigma : sig;
        const double thresh1 = core_thresh * checkSigma;
        const double thresh2 = source_thresh * checkSigma;
        const auto center = stampIndex(cc, cc, n);
        if (anchor.mode != SourceAnchor::NearestCore && weight[center] <= 0) {
            flag = -2;
            return;
        }
        const auto separation2 = [&](int x, int y) {
            const double dx = x - cc - anchor.dx, dy = y - cc - anchor.dy;
            return dx * dx + dy * dy;
        };

        std::vector<int> mark(n * n, 0);

        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                std::size_t idx = stampIndex(i, j, n);
                if (stamp[idx] >= thresh1 && weight[idx] > 0) {
                    mark[idx] = 1;
                    const double r2 = separation2(i, j);
                    if (r2 < r2min) {
                        r2min = r2;
                        ix = i;
                        iy = j;
                    }
                } else if (weight[idx] == 0) {
                    mark[idx] = 1;
                } else {
                    mark[idx] = 0;
                }
            }
        }

        if (r2min > r2_thresh) {
            flag = -2;
            return;
        }
        if (anchor.mode == SourceAnchor::BlindPeak) {
            if (!(stamp[center] >= thresh2)) {
                flag = -2;
                return;
            }
            ix = iy = cc;
        }

        mark[stampIndex(ix, iy, n)] = 2;
        int changed = 1;
        int xmin = ix;
        int xmax = ix;
        int ymin = iy;
        int ymax = iy;

        total_flux = stamp[stampIndex(ix, iy, n)];
        total_area = 1;
        peak = stamp[stampIndex(ix, iy, n)];
        xp = ix;
        yp = iy;

        while (changed == 1) {
            changed = 0;
            for (int i = xmin; i <= xmax; ++i) {
                for (int j = ymin; j <= ymax; ++j) {
                    if (mark[stampIndex(i, j, n)] == 2) {
                        for (int u = std::max(i - 1, 0); u <= std::min(i + 1, n - 1); ++u) {
                            for (int v = std::max(j - 1, 0); v <= std::min(j + 1, n - 1); ++v) {
                                std::size_t uidx = stampIndex(u, v, n);
                                if (mark[uidx] < 2 && stamp[uidx] >= thresh2 && weight[uidx] > 0) {
                                    mark[uidx] = 2;
                                    changed = 1;
                                    xmin = std::min(xmin, u);
                                    ymin = std::min(ymin, v);
                                    xmax = std::max(xmax, u);
                                    ymax = std::max(ymax, v);
                                    if (stamp[uidx] > peak) {
                                        peak = stamp[uidx];
                                        xp = u;
                                        yp = v;
                                    }
                                    total_flux += stamp[uidx];
                                    total_area += 1;
                                } else if (weight[uidx] == 0) {
                                    flag = -1;
                                    return;
                                }
                            }
                        }
                    }
                }
            }
        }

        if (anchor.mode != SourceAnchor::NearestCore && peak < thresh1) {
            flag = -2;
            return;
        }

        half_light_flux = 0.0;
        half_light_area = 0;
        double thresh = peak * 0.5;
        double r2max = 0.0;
        double closest = r2min;

        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                std::size_t idx = stampIndex(i, j, n);
                if (mark[idx] == 2) {
                    if (anchor.mode == SourceAnchor::Projected) {
                        closest = std::min(closest, separation2(i, j));
                    }
                    double r_2 = std::pow(i - xp, 2) + std::pow(j - yp, 2);
                    r2max = std::max(r2max, r_2);
                    if (stamp[idx] >= thresh) {
                        half_light_flux += stamp[idx];
                        half_light_area += 1;
                    }
                }
            }
        }

        // The centre pixel contains the projected position, including a
        // fractional offset. Zero tolerance therefore tests membership of
        // that pixel, without requiring the projection to be an integer.
        if (anchor.mode == SourceAnchor::Projected && closest > anchor.tolerance * anchor.tolerance
            && mark[center] != 2
            && !hasProjectedSignal(n, stamp, weight, checkSigma, anchor, separation2(xp, yp))) {
            flag = -2;
            return;
        }
        radius = std::sqrt(r2max);
        total_flux /= sig;
        half_light_flux /= sig;
        peak /= sig;

        boundx[0] = xmin;
        boundx[1] = xmax;
        boundy[0] = ymin;
        boundy[1] = ymax;

        std::vector<int> pending;
        if (!maskNeighbours(n, stamp, thresh2, mark, weight, pending)) {
            flag = -1;
            return;
        }
        flag = 10;
        if (pending.empty()) return;
        // Multi-source breadth-first distances reproduce the original
        // eight-connected flag, without nine full scans of the stamp.
        pending.clear();
        for (int y = ymin; y <= ymax; ++y) {
            for (int x = xmin; x <= xmax; ++x) {
                if (mark[y * n + x] == 2) pending.push_back(y * n + x);
            }
        }
        for (std::size_t head = 0; head < pending.size(); ++head) {
            const int index = pending[head];
            const int distance = mark[index] - 1;
            if (distance >= flag) break;
            const int x = index % n, y = index / n;
            for (int yy = std::max(y - 1, 0); yy <= std::min(y + 1, n - 1); ++yy) {
                for (int xx = std::max(x - 1, 0); xx <= std::min(x + 1, n - 1); ++xx) {
                    const int i = yy * n + xx;
                    if (weight[i] == 0) {
                        flag = distance;
                        return;
                    }
                    if (mark[i] == 0) {
                        mark[i] = distance + 2;
                        pending.push_back(i);
                    }
                }
            }
        }
    }

    // ==========================================
    // Function: Mask detected sources in a noise stamp
    // Method: Use the same connected components and rim as the source stamp.
    // ==========================================
    void markNoise(int n, const std::vector<float>& stamp, std::vector<int>& weight, double sig,
                   double source_thresh, double core_thresh) {
        std::vector<int> mark(n * n), pending;
        for (int i = 0; i < n * n; ++i) {
            mark[i] = (stamp[i] >= core_thresh * sig && weight[i] > 0) || weight[i] == 0;
        }
        maskNeighbours(n, stamp, source_thresh * sig, mark, weight, pending);
    }

    // ==========================================
    // Function: Subtract a fitted 2D background plane and optionally record its covariance
    // Method: Traverse the outer rim in the historical x-major fit order.
    //         Keep one geometry for complete rims and subtract in memory order.
    // ==========================================
    void flattenStamp2D(int ns, int nl, std::vector<float>& stamp, const std::vector<int>& weight,
                        int& ierror, StampPlane* plane) {
        ierror = 0;
        if (ns <= 0 || nl <= ns || stamp.size() < static_cast<std::size_t>(nl) * nl
            || weight.size() < static_cast<std::size_t>(nl) * nl) {
            ierror = -1;
            return;
        }
        const int d1 = (nl - ns) / 2;
        const int max_np = nl * nl - ns * ns;
        std::vector<Point3D> points;
        points.reserve(max_np);

        for (int i = 0; i < nl; ++i) {
            const auto collect = [&](int begin, int end) {
                for (int j = begin; j < end; ++j) {
                    const auto idx = stampIndex(i, j, nl);
                    if (weight[idx] == 1 && std::isfinite(stamp[idx])) {
                        points.push_back({static_cast<double>(i + 1), static_cast<double>(j + 1), stamp[idx]});
                    }
                }
            };
            if (i < d1 || i >= nl - d1) {
                collect(0, nl);
            } else {
                collect(0, d1);
                collect(nl - d1, nl);
            }
        }

        if (points.size() <= max_np * 0.3) {
            ierror = -1;
            return;
        }

        double aa = 0.0, bb = 0.0, cc = 0.0;
        static thread_local UniversalUtils::PlaneFitCache completeRim;
        const bool fitted = UniversalUtils::findSlope2D(
            points, aa, bb, cc, plane ? &plane->covariance : nullptr,
            points.size() == static_cast<std::size_t>(max_np) ? &completeRim : nullptr);
        if (!fitted) {
            ierror = -1;
            return;
        }
        if (plane) {
            plane->coefficients = {aa, bb, cc};
        }

        for (int j = 0; j < nl; ++j) {
            float* row = stamp.data() + static_cast<std::size_t>(j) * nl;
            for (int i = 0; i < nl; ++i) {
                row[i] -= static_cast<float>(aa + bb * (i + 1) + cc * (j + 1));
            }
        }
    }

    void flattenStampNew(int ns, int nl, std::vector<float>& stamp, const std::vector<int>& weight, int& ierror) {
        ierror = 0;
        int d1 = (nl - ns) / 2;
        std::vector<float> border_vals;
        border_vals.reserve(nl * nl - ns * ns);

        for (int i = 0; i < nl; ++i) {
            for (int j = 0; j < nl; ++j) {
                int idx = i * nl + j;
                if ((i < d1 || i >= nl - d1 || j < d1 || j >= nl - d1) && weight[idx] == 1) {
                    border_vals.push_back(stamp[idx]);
                }
            }
        }

        int max_np = nl * nl - ns * ns;
        if (border_vals.size() <= max_np * 0.3) {
            ierror = -1;
            return;
        }

        std::sort(border_vals.begin(), border_vals.end());
        int np = border_vals.size();
        double bg_median = 0.0;
        if (np % 2 == 0) {
            bg_median = (border_vals[np / 2 - 1] + border_vals[np / 2]) / 2.0;
        } else {
            bg_median = border_vals[np / 2];
        }

        for (int i = 0; i < nl; ++i) {
            for (int j = 0; j < nl; ++j) {
                stamp[i * nl + j] -= static_cast<float>(bg_median);
            }
        }
    }

    // ==========================================
    // Function: Fill masked pixels with Gaussian noise
    // Method: Preserve F77 decorate_stamp x-major traversal and row-major storage.
    // ==========================================
    void decorateStamp(int ns, double sig, const std::vector<int>& weights, std::vector<float>& stamp) {
        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) {
                std::size_t idx = stampIndex(i, j, ns);
                if (weights[idx] == 0) {
                    stamp[idx] = static_cast<float>(NumericalRecipes::gasdev() * sig);
                }
            }
        }
    }

    // ==========================================
    // Function: Fill masked stamp pixels with one local correlated-noise realization
    // Method: Clip only a temporary dynamic-grid PSD, renormalize it to C(0,0), ifftshift it,
    //         generate a cached Hermitian realization, centrally crop the source footprint, and
    //         copy only masked coordinates while preserving every valid stamp pixel.
    // ==========================================
    bool decorateStampCorrelated(int stampSize,
                                 int synthesisSize,
                                 const std::vector<float>& synthesisPower,
                                 double zeroLagCovariance,
                                 const std::vector<int>& weights,
                                 std::vector<float>& stamp) {
        if (stampSize <= 0) return false;
        const std::size_t stampElements = static_cast<std::size_t>(stampSize)
                                        * static_cast<std::size_t>(stampSize);
        if (weights.size() != stampElements || stamp.size() != stampElements) {
            return false;
        }
        for (float value : stamp) {
            if (!std::isfinite(value)) return false;
        }

        const bool hasMaskedPixel = std::any_of(
            weights.begin(), weights.end(), [](int value) { return value == 0; });
        if (!hasMaskedPixel) return true;
        if (synthesisSize < stampSize || synthesisSize % 2 != 0
            || !std::isfinite(zeroLagCovariance) || zeroLagCovariance <= 0.0) {
            return false;
        }
        const std::size_t synthesisElements = static_cast<std::size_t>(synthesisSize)
                                            * static_cast<std::size_t>(synthesisSize);
        if (synthesisPower.size() != synthesisElements) return false;

        double positivePowerSum = 0.0;
        for (float value : synthesisPower) {
            if (!std::isfinite(value)) return false;
            positivePowerSum += std::max(0.0, static_cast<double>(value));
        }
        if (!std::isfinite(positivePowerSum) || positivePowerSum <= 0.0) {
            return false;
        }

        const double powerScale = zeroLagCovariance / positivePowerSum;
        if (!std::isfinite(powerScale) || powerScale <= 0.0) return false;

        const int half = synthesisSize / 2;
        std::vector<double> fillPower(synthesisElements, 0.0);
        for (int y = 0; y < synthesisSize; ++y) {
            const int shiftedY = (y + half) % synthesisSize;
            for (int x = 0; x < synthesisSize; ++x) {
                const int shiftedX = (x + half) % synthesisSize;
                const std::size_t unshiftedIndex = static_cast<std::size_t>(y)
                                                 * synthesisSize + x;
                const std::size_t shiftedIndex = static_cast<std::size_t>(shiftedY)
                                               * synthesisSize
                                               + shiftedX;
                fillPower[unshiftedIndex] = std::max(
                    0.0, static_cast<double>(synthesisPower[shiftedIndex])) * powerScale;
            }
        }

        SynthesisInverseWorkspace& inverseWorkspace = synthesisInverseWorkspace(synthesisSize);
        if (!inverseWorkspace.valid()) return false;

        std::vector<std::complex<float>> fourierNoise(
            synthesisElements, {0.0f, 0.0f});
        for (int y = 0; y < synthesisSize; ++y) {
            const int conjugateY = (synthesisSize - y) % synthesisSize;
            for (int x = 0; x < synthesisSize; ++x) {
                const int conjugateX = (synthesisSize - x) % synthesisSize;
                const std::size_t index = static_cast<std::size_t>(y) * synthesisSize + x;
                const std::size_t conjugateIndex = static_cast<std::size_t>(conjugateY)
                                                 * synthesisSize
                                                 + conjugateX;
                if (index > conjugateIndex) continue;

                if (index == conjugateIndex) {
                    const double coefficient = std::sqrt(fillPower[index])
                                             * NumericalRecipes::gasdev();
                    if (!std::isfinite(coefficient)) return false;
                    fourierNoise[index] = std::complex<float>(
                        static_cast<float>(coefficient), 0.0f);
                    continue;
                }

                const double pairPower = 0.5 * (
                    fillPower[index] + fillPower[conjugateIndex]);
                const double coefficientScale = std::sqrt(0.5 * pairPower);
                double gaussianReal = 0.0;
                double gaussianImaginary = 0.0;
                NumericalRecipes::gasdev2(gaussianReal, gaussianImaginary);
                const std::complex<float> coefficient(
                    static_cast<float>(coefficientScale * gaussianReal),
                    static_cast<float>(coefficientScale * gaussianImaginary));
                if (!std::isfinite(coefficient.real())
                    || !std::isfinite(coefficient.imag())) {
                    return false;
                }
                fourierNoise[index] = coefficient;
                fourierNoise[conjugateIndex] = std::conj(coefficient);
            }
        }

        inverseWorkspace.execute(fourierNoise);
        double maximumRealMagnitude = 0.0;
        double maximumImaginaryMagnitude = 0.0;
        for (std::size_t index = 0; index < synthesisElements; ++index) {
            const std::complex<float>& value = inverseWorkspace.value(index);
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) return false;
            maximumRealMagnitude = std::max(
                maximumRealMagnitude, std::abs(static_cast<double>(value.real())));
            maximumImaginaryMagnitude = std::max(
                maximumImaginaryMagnitude, std::abs(static_cast<double>(value.imag())));
        }
        if (maximumImaginaryMagnitude
            > 1.0e-5 * std::max(1.0, maximumRealMagnitude)) {
            return false;
        }

        const int cropStart = (synthesisSize - stampSize) / 2;
        for (int y = 0; y < stampSize; ++y) {
            for (int x = 0; x < stampSize; ++x) {
                const std::size_t stampPosition = static_cast<std::size_t>(y)
                                                * stampSize + x;
                if (weights[stampPosition] != 0) continue;
                const std::size_t realizationPosition =
                    static_cast<std::size_t>(cropStart + y) * synthesisSize
                    + static_cast<std::size_t>(cropStart + x);
                stamp[stampPosition] = inverseWorkspace.value(realizationPosition).real();
            }
        }
        return true;
    }

    void smoothGrid33(std::vector<float>& f) {
        static const Eigen::Matrix<double, 6, 6> matx_inv = []() {
            Eigen::Matrix<double, 6, 6> mat = Eigen::Matrix<double, 6, 6>::Zero();
            std::array<double, 3> coords = {-1.0, 0.0, 1.0};
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    double x = coords[i];
                    double y = coords[j];
                    Eigen::Matrix<double, 6, 1> vec;
                    vec << 1.0, x, y, x*x, x*y, y*y;
                    mat += vec * vec.transpose();
                }
            }
            return mat.inverse().eval();
        }();

        Eigen::Matrix<double, 6, 1> vec = Eigen::Matrix<double, 6, 1>::Zero();
        std::array<double, 3> coords = {-1.0, 0.0, 1.0};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double x = coords[i];
                double y = coords[j];
                double val = f[i * 3 + j];
                vec[0] += val;
                vec[1] += val * x;
                vec[2] += val * y;
                vec[3] += val * x * x;
                vec[4] += val * x * y;
                vec[5] += val * y * y;
            }
        }

        Eigen::Matrix<double, 6, 1> a = matx_inv * vec;

        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double x = coords[i];
                double y = coords[j];
                f[i * 3 + j] = static_cast<float>(a[0] + a[1]*x + a[2]*y + a[3]*x*x + a[4]*x*y + a[5]*y*y);
            }
        }
    }

    void smoothImage33(int nx, int ny, std::vector<float>& map) {
        std::vector<float> temp(nx * ny, 0.0f);
        std::vector<float> f(9);

        for (int i = 1; i < nx - 1; ++i) {
            for (int j = 1; j < ny - 1; ++j) {
                for (int u = 0; u < 3; ++u) {
                    for (int v = 0; v < 3; ++v) {
                        f[u * 3 + v] = map[(j + v - 1) * nx + (i + u - 1)];
                    }
                }
                smoothGrid33(f);

                temp[j * nx + i] = f[1 * 3 + 1];
                if (i == 1) {
                    temp[j * nx + 0] = f[0 * 3 + 1];
                }
                if (i == nx - 2) {
                    temp[j * nx + (nx - 1)] = f[2 * 3 + 1];
                }
                if (j == 1) {
                    temp[0 * nx + i] = f[1 * 3 + 0];
                }
                if (j == ny - 2) {
                    temp[(ny - 1) * nx + i] = f[1 * 3 + 2];
                }
                if (i == 1 && j == 1) {
                    temp[0 * nx + 0] = f[0 * 3 + 0];
                }
                if (i == 1 && j == ny - 2) {
                    temp[(ny - 1) * nx + 0] = f[0 * 3 + 2];
                }
                if (i == nx - 2 && j == 1) {
                    temp[0 * nx + (nx - 1)] = f[2 * 3 + 0];
                }
                if (i == nx - 2 && j == ny - 2) {
                    temp[(ny - 1) * nx + (nx - 1)] = f[2 * 3 + 2];
                }
            }
        }

        map = std::move(temp);
    }

    // ==========================================
    // Function: Share the original 5x5 quadratic normal matrix inverse
    // Method: Construct the six-term basis in the same order for all fits.
    // ==========================================
    static const Eigen::Matrix<double, 6, 6>& quadraticInverse55() {
        static const Eigen::Matrix<double, 6, 6> matx_inv = []() {
            Eigen::Matrix<double, 6, 6> mat = Eigen::Matrix<double, 6, 6>::Zero();
            std::array<double, 5> coords = {-2.0, -1.0, 0.0, 1.0, 2.0};
            for (int i = 0; i < 5; ++i) {
                for (int j = 0; j < 5; ++j) {
                    double x = coords[i];
                    double y = coords[j];
                    Eigen::Matrix<double, 6, 1> vec;
                    vec << 1.0, x, y, x*x, x*y, y*y;
                    mat += vec * vec.transpose();
                }
            }
            return mat.inverse().eval();
        }();
        return matx_inv;
    }

    // ==========================================
    // Function: Fit and evaluate a quadratic 5x5 smoothing patch
    // Method: Preserve moment and coefficient arithmetic while evaluating only
    //         the center when the image caller has no boundary outputs to use.
    // ==========================================
    static void smoothGrid55Impl(std::vector<float>& f, bool center_only) {
        const auto& matx_inv = quadraticInverse55();
        Eigen::Matrix<double, 6, 1> vec = Eigen::Matrix<double, 6, 1>::Zero();
        std::array<double, 5> coords = {-2.0, -1.0, 0.0, 1.0, 2.0};
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                double x = coords[i];
                double y = coords[j];
                double val = f[i * 5 + j];
                vec[0] += val;
                vec[1] += val * x;
                vec[2] += val * y;
                vec[3] += val * x * x;
                vec[4] += val * x * y;
                vec[5] += val * y * y;
            }
        }

        Eigen::Matrix<double, 6, 1> a = matx_inv * vec;

        if (center_only) {
            const double x = 0.0;
            const double y = 0.0;
            f[12] = static_cast<float>(
                a[0] + a[1]*x + a[2]*y + a[3]*x*x + a[4]*x*y + a[5]*y*y);
            return;
        }
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                double x = coords[i];
                double y = coords[j];
                f[i * 5 + j] = static_cast<float>(a[0] + a[1]*x + a[2]*y + a[3]*x*x + a[4]*x*y + a[5]*y*y);
            }
        }
    }

    // ==========================================
    // Function: Smooth every output of a quadratic 5x5 patch
    // Method: Retain the public full-patch contract through the shared fitter.
    // ==========================================
    void smoothGrid55(std::vector<float>& f) {
        smoothGrid55Impl(f, false);
    }

    // ==========================================
    // Function: Fit and evaluate a cubic 5x5 smoothing patch
    // Method: Retain the original ten-term arithmetic and restrict evaluation
    //         to the center for interior image patches.
    // ==========================================
    static void smoothGrid55ThirdOrderImpl(std::vector<float>& f, bool center_only) {
        static const Eigen::Matrix<double, 10, 10> matx_inv = []() {
            Eigen::Matrix<double, 10, 10> mat = Eigen::Matrix<double, 10, 10>::Zero();
            std::array<double, 5> coords = {-2.0, -1.0, 0.0, 1.0, 2.0};
            for (int i = 0; i < 5; ++i) {
                for (int j = 0; j < 5; ++j) {
                    double x = coords[i];
                    double y = coords[j];
                    Eigen::Matrix<double, 10, 1> v;
                    v << 1.0, x, y, x*x, x*y, y*y, x*x*x, x*x*y, x*y*y, y*y*y;
                    mat += v * v.transpose();
                }
            }
            return mat.inverse().eval();
        }();

        Eigen::Matrix<double, 10, 1> vec = Eigen::Matrix<double, 10, 1>::Zero();
        std::array<double, 5> coords = {-2.0, -1.0, 0.0, 1.0, 2.0};
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                double x = coords[i];
                double y = coords[j];
                double val = f[i * 5 + j];
                vec[0] += val;
                vec[1] += val * x;
                vec[2] += val * y;
                vec[3] += val * x * x;
                vec[4] += val * x * y;
                vec[5] += val * y * y;
                vec[6] += val * x * x * x;
                vec[7] += val * x * x * y;
                vec[8] += val * x * y * y;
                vec[9] += val * y * y * y;
            }
        }

        Eigen::Matrix<double, 10, 1> a = matx_inv * vec;

        if (center_only) {
            const double x = 0.0;
            const double y = 0.0;
            f[12] = static_cast<float>(
                a[0] + a[1]*x + a[2]*y + a[3]*x*x + a[4]*x*y + a[5]*y*y +
                a[6]*x*x*x + a[7]*x*x*y + a[8]*x*y*y + a[9]*y*y*y);
            return;
        }
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                double x = coords[i];
                double y = coords[j];
                f[i * 5 + j] = static_cast<float>(
                    a[0] + a[1]*x + a[2]*y + a[3]*x*x + a[4]*x*y + a[5]*y*y +
                    a[6]*x*x*x + a[7]*x*x*y + a[8]*x*y*y + a[9]*y*y*y
                );
            }
        }
    }

    // ==========================================
    // Function: Smooth every output of a cubic 5x5 patch
    // Method: Retain the public full-patch contract through the shared fitter.
    // ==========================================
    void smoothGrid55_3rd_order(std::vector<float>& f) {
        smoothGrid55ThirdOrderImpl(f, false);
    }

    // ==========================================
    // Function: Fit consecutive interior quadratic centers
    // Method: Vectorize across pixels, keeping each pixel's x-then-y summation
    //         order. By reflection symmetry the center has zero coefficients
    //         for x, y and xy. Use the same Eigen product for the other terms.
    // ==========================================
    static constexpr int centerBatch = 32;
    static void quadraticCenters55(const float* topLeft, int nx, float* output) {
        std::array<double, centerBatch> sum{}, xx{}, yy{};
        for (int u = 0; u < 5; ++u) {
            const double x2 = (u - 2) * (u - 2);
            for (int v = 0; v < 5; ++v) {
                const double y2 = (v - 2) * (v - 2);
                const float* row = topLeft + v * nx + u;
                for (int k = 0; k < centerBatch; ++k) {
                    const double value = row[k];
                    sum[k] += value;
                    xx[k] += value * x2;
                    yy[k] += value * y2;
                }
            }
        }
        const auto& inverse = quadraticInverse55();
        for (int k = 0; k < centerBatch; ++k) {
            Eigen::Matrix<double, 6, 1> vec;
            vec << sum[k], 0.0, 0.0, xx[k], 0.0, yy[k];
            const Eigen::Matrix<double, 6, 1> a = inverse * vec;
            output[k] = static_cast<float>(a[0]);
        }
    }

    // ==========================================
    // Function: Smooth an image with overlapping ordinary 5x5 fits
    // Method: Visit centers in row-major order, evaluate one interior output,
    //         and retain the complete original edge and corner scatter.
    // ==========================================
    void smoothImage55(int nx, int ny, const std::vector<float>& map, int ord,
                       std::vector<float>& temp) {
        if (&map == &temp) {
            smoothImage55(nx, ny, temp, ord);
            return;
        }
        temp.assign(static_cast<std::size_t>(nx) * ny, 0.0f);
        std::vector<float> f(25);
        const bool batched = ord == 1 && nx >= centerBatch + 6
            && std::all_of(map.begin(), map.end(), [](float v) { return std::isfinite(v); });

        for (int j = 2; j < ny - 2; ++j) {
            for (int i = 2; i < nx - 2; ++i) {
                if (batched && j > 2 && j < ny - 3 && i > 2 && i <= nx - 3 - centerBatch) {
                    quadraticCenters55(map.data() + (j - 2) * nx + i - 2, nx,
                                       temp.data() + j * nx + i);
                    i += centerBatch - 1;
                    continue;
                }
                for (int u = 0; u < 5; ++u) {
                    for (int v = 0; v < 5; ++v) {
                        f[u * 5 + v] = map[(j + v - 2) * nx + (i + u - 2)];
                    }
                }

                const bool center_only =
                    i > 2 && i < nx - 3 && j > 2 && j < ny - 3;
                if (ord == 1) {
                    smoothGrid55Impl(f, center_only);
                } else {
                    smoothGrid55ThirdOrderImpl(f, center_only);
                }

                temp[j * nx + i] = f[2 * 5 + 2];
                if (i == 2) {
                    temp[j * nx + 0] = f[0 * 5 + 2];
                    temp[j * nx + 1] = f[1 * 5 + 2];
                }
                if (i == nx - 3) {
                    temp[j * nx + (nx - 1)] = f[4 * 5 + 2];
                    temp[j * nx + (nx - 2)] = f[3 * 5 + 2];
                }
                if (j == 2) {
                    temp[0 * nx + i] = f[2 * 5 + 0];
                    temp[1 * nx + i] = f[2 * 5 + 1];
                }
                if (j == ny - 3) {
                    temp[(ny - 1) * nx + i] = f[2 * 5 + 4];
                    temp[(ny - 2) * nx + i] = f[2 * 5 + 3];
                }
                if (i == 2 && j == 2) {
                    temp[0 * nx + 0] = f[0 * 5 + 0];
                    temp[1 * nx + 0] = f[0 * 5 + 1];
                    temp[0 * nx + 1] = f[1 * 5 + 0];
                    temp[1 * nx + 1] = f[1 * 5 + 1];
                }
                if (i == 2 && j == ny - 3) {
                    temp[(ny - 1) * nx + 0] = f[0 * 5 + 4];
                    temp[(ny - 2) * nx + 0] = f[0 * 5 + 3];
                    temp[(ny - 1) * nx + 1] = f[1 * 5 + 4];
                    temp[(ny - 2) * nx + 1] = f[1 * 5 + 3];
                }
                if (i == nx - 3 && j == 2) {
                    temp[0 * nx + (nx - 1)] = f[4 * 5 + 0];
                    temp[0 * nx + (nx - 2)] = f[3 * 5 + 0];
                    temp[1 * nx + (nx - 1)] = f[4 * 5 + 1];
                    temp[1 * nx + (nx - 2)] = f[3 * 5 + 1];
                }
                if (i == nx - 3 && j == ny - 3) {
                    temp[(ny - 1) * nx + (nx - 1)] = f[4 * 5 + 4];
                    temp[(ny - 1) * nx + (nx - 2)] = f[3 * 5 + 4];
                    temp[(ny - 2) * nx + (nx - 1)] = f[4 * 5 + 3];
                    temp[(ny - 2) * nx + (nx - 2)] = f[3 * 5 + 3];
                }
            }
        }
    }

    // ==========================================
    // Function: Replace a map by its overlapping 5x5 fit
    // Method: Keep the input intact until the out-of-place pass completes.
    // ==========================================
    void smoothImage55(int nx, int ny, std::vector<float>& map, int ord) {
        std::vector<float> temp;
        smoothImage55(nx, ny, map, ord, temp);
        map = std::move(temp);
    }

    void smoothGrid55WithHole(const std::vector<float>& f, int xh, int yh, float& fc) {
        std::vector<std::pair<int, int>> valid_points;
        for (int i = -2; i <= 2; ++i) {
            for (int j = -2; j <= 2; ++j) {
                if (std::abs(i) == 2 && std::abs(j) == 2) continue;
                if (i == xh && j == yh) continue;
                valid_points.push_back({i, j});
            }
        }

        int n_pts = valid_points.size();
        Eigen::MatrixXd X(n_pts, 6);
        Eigen::VectorXd Z(n_pts);

        for (int k = 0; k < n_pts; ++k) {
            double x = valid_points[k].first;
            double y = valid_points[k].second;
            int grid_i = valid_points[k].first + 2;
            int grid_j = valid_points[k].second + 2;
            Z[k] = f[grid_i * 5 + grid_j];

            X(k, 0) = 1.0;
            X(k, 1) = x;
            X(k, 2) = y;
            X(k, 3) = x * x;
            X(k, 4) = x * y;
            X(k, 5) = y * y;
        }

        Eigen::VectorXd a = X.colPivHouseholderQr().solve(Z);
        fc = static_cast<float>(a[0]);
    }

    // ==========================================
    // Function: Prepare hole weights and optional fixed-grid neighborhoods
    // Method: Preserve the pivoted QR responses and resolve each pixel's
    //         periodic samples in the original x/y ordering once per grid.
    // ==========================================
    HoleSmoothingWeights::HoleSmoothingWeights(int width, int height) : nx(width), ny(height) {
        for (int xh = -2; xh <= 2; ++xh) {
            for (int yh = -2; yh <= 2; ++yh) {
                auto& kernel = kernels[(xh + 2) * 5 + yh + 2];
                for (int x = -2; x <= 2; ++x) {
                    for (int y = -2; y <= 2; ++y) {
                        if (std::abs(x) == 2 && std::abs(y) == 2) continue;
                        if (x == xh && y == yh) continue;
                        kernel.indices[kernel.count++] = (x + 2) * 5 + y + 2;
                    }
                }
                Eigen::MatrixXd design(kernel.count, 6);
                for (int sample = 0; sample < kernel.count; ++sample) {
                    const double x = kernel.indices[sample] / 5 - 2;
                    const double y = kernel.indices[sample] % 5 - 2;
                    design.row(sample) << 1.0, x, y, x*x, x*y, y*y;
                }
                const Eigen::MatrixXd response = design.colPivHouseholderQr().solve(
                    Eigen::MatrixXd::Identity(kernel.count, kernel.count));
                for (int sample = 0; sample < kernel.count; ++sample)
                    kernel.weights[sample] = response(0, sample);
            }
        }
        if (nx == 0 && ny == 0) return;
        const std::size_t elements = static_cast<std::size_t>(nx) * ny;
        if (nx <= 0 || ny <= 0
            || elements > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            throw std::invalid_argument("invalid smoothing neighborhood dimensions");
        }
        sample_indices.resize(elements);
        kernel_indices.resize(elements);
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                int xh = nx / 2 - x;
                int yh = ny / 2 - y;
                if (std::abs(xh) > 2 || std::abs(yh) > 2) xh = yh = 2;
                const int key = (xh + 2) * 5 + yh + 2;
                const int pixel = y * nx + x;
                kernel_indices[pixel] = static_cast<unsigned char>(key);
                const auto& kernel = kernels[key];
                for (int sample = 0; sample < kernel.count; ++sample) {
                    const int dx = kernel.indices[sample] / 5 - 2;
                    const int dy = kernel.indices[sample] % 5 - 2;
                    const int map_x = periodicIndex(static_cast<std::int64_t>(x) + dx, nx);
                    const int map_y = periodicIndex(static_cast<std::int64_t>(y) + dy, ny);
                    sample_indices[pixel][sample] = map_y * nx + map_x;
                }
            }
        }
    }

    // ==========================================
    // Function: Smooth a periodic image while excluding a local hole
    // Method: Reuse exposure-owned weights and periodic sample indices while
    //         retaining the original double dot-product order at every pixel.
    // ==========================================
    void smoothImage55Hole(int nx, int ny, std::vector<float>& map,
                           const HoleSmoothingWeights* weights) {
        if (nx == 0 || ny == 0) {
            map.clear();
            return;
        }
        std::optional<HoleSmoothingWeights> local_weights;
        if (weights == nullptr) {
            local_weights.emplace(nx, ny);
            weights = &*local_weights;
        }
        std::vector<float> temp(nx * ny, 0.0f);
        if (weights->nx == nx && weights->ny == ny) {
            for (std::size_t pixel = 0; pixel < temp.size(); ++pixel) {
                const auto& kernel = weights->kernels[weights->kernel_indices[pixel]];
                double value = 0.0;
                for (int sample = 0; sample < kernel.count; ++sample) {
                    value += kernel.weights[sample]
                        * map[weights->sample_indices[pixel][sample]];
                }
                temp[pixel] = static_cast<float>(value);
            }
            map = std::move(temp);
            return;
        }
        int cx = nx / 2;
        int cy = ny / 2;
        std::array<float, 25> f;

        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                for (int u = -2; u <= 2; ++u) {
                    for (int v = -2; v <= 2; ++v) {
                        int map_i = periodicIndex(static_cast<std::int64_t>(i) + u, nx);
                        int map_j = periodicIndex(static_cast<std::int64_t>(j) + v, ny);
                        f[(u + 2) * 5 + (v + 2)] = map[map_j * nx + map_i];
                    }
                }

                int xh = cx - i;
                int yh = cy - j;
                if (std::abs(xh) > 2 || std::abs(yh) > 2) {
                    xh = 2;
                    yh = 2;
                }

                const auto& kernel = weights->kernels[(xh + 2) * 5 + yh + 2];
                double value = 0.0;
                for (int sample = 0; sample < kernel.count; ++sample)
                    value += kernel.weights[sample] * f[kernel.indices[sample]];
                temp[j * nx + i] = static_cast<float>(value);
            }
        }

        map = std::move(temp);
    }

    // ==========================================
    // Function: Smooth a signed power map in logarithmic space
    // Method: Use the shared signed-safe offset, smooth a temporary log map,
    //         and commit after the original inverse-transform validation.
    // ==========================================
    void smoothImage55HoleLn(int nx, int ny, std::vector<float>& map,
                             const HoleSmoothingWeights* weights) {
        if (nx <= 0 || ny <= 0
            || map.size() != static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)
            || map.empty()) {
            return;
        }

        double offset = 0.0;
        if (!logarithmicPowerOffset(map, offset)) return;

        std::vector<float> transformed(map.size(), 0.0f);
        for (std::size_t i = 0; i < map.size(); ++i) {
            const double argument = static_cast<double>(map[i]) + offset;
            if (!(argument > 0.0) || !std::isfinite(argument)) return;
            const double logged = std::log(argument);
            if (!std::isfinite(logged)) return;
            transformed[i] = static_cast<float>(logged);
        }

        smoothImage55Hole(nx, ny, transformed, weights);

        for (float& value : transformed) {
            const double restored = std::exp(static_cast<double>(value)) - offset;
            if (!std::isfinite(restored)) return;
            value = static_cast<float>(restored);
        }
        map = std::move(transformed);
    }

    // ==========================================
    // Function: Evaluate the logarithmically smoothed central power pixel
    // Method: Validate the complete input and retain the offset, float log
    //         storage, double dot product, float prediction, and inverse order.
    //         Fixed QR kernels have L1 norm below two, so finite float inputs
    //         keep every smoothed log within the finite double-exp range.
    // ==========================================
    float logSmoothedPowerCenter(int nx, int ny, const std::vector<float>& map,
                                 const HoleSmoothingWeights* weights) {
        if (nx <= 0 || ny <= 0
            || map.size() != static_cast<std::size_t>(nx) * ny) {
            return std::numeric_limits<float>::quiet_NaN();
        }
        const std::size_t center = static_cast<std::size_t>(ny / 2) * nx + nx / 2;
        double offset = 0.0;
        if (!logarithmicPowerOffset(map, offset)) return map[center];
        std::optional<HoleSmoothingWeights> local_weights;
        if (weights == nullptr) {
            local_weights.emplace();
            weights = &*local_weights;
        }
        const auto& kernel = weights->kernels[12];
        const bool prepared = weights->nx == nx && weights->ny == ny;
        double value = 0.0;
        for (int sample = 0; sample < kernel.count; ++sample) {
            std::size_t index;
            if (prepared) {
                index = static_cast<std::size_t>(weights->sample_indices[center][sample]);
            } else {
                const int dx = kernel.indices[sample] / 5 - 2;
                const int dy = kernel.indices[sample] % 5 - 2;
                const int x = periodicIndex(static_cast<std::int64_t>(nx / 2) + dx, nx);
                const int y = periodicIndex(static_cast<std::int64_t>(ny / 2) + dy, ny);
                index = static_cast<std::size_t>(y) * nx + x;
            }
            const float logged = static_cast<float>(
                std::log(static_cast<double>(map[index]) + offset));
            value += kernel.weights[sample] * logged;
        }
        const float prediction = static_cast<float>(value);
        return static_cast<float>(std::exp(static_cast<double>(prediction)) - offset);
    }

    // ==========================================
    // Function: Subtract stored noise power from raw source power
    // Method: Apply one element-wise linear subtraction after validating matching square grids.
    // ==========================================
    void subtractNoisePower(int n, std::vector<float>& sourcePower,
                            const std::vector<float>& noisePower) {
        if (n <= 0) return;
        const std::size_t elements = static_cast<std::size_t>(n)
                                   * static_cast<std::size_t>(n);
        if (sourcePower.size() != elements || noisePower.size() != elements) return;
        for (std::size_t i = 0; i < elements; ++i) {
            sourcePower[i] -= noisePower[i];
        }
    }

    // ==========================================
    // Function: Apply configured smoothing to corrected power
    // Method: Dispatch mode 1 to linear hole smoothing, mode 2 to signed-safe log smoothing, and
    //         leave mode 0 or unsupported values unchanged.
    // ==========================================
    void smoothPower(int nx, int ny, std::vector<float>& power, int smoothMode,
                     const HoleSmoothingWeights* weights) {
        if (smoothMode == 1) {
            smoothImage55Hole(nx, ny, power, weights);
        } else if (smoothMode == 2) {
            smoothImage55HoleLn(nx, ny, power, weights);
        }
    }

    // ==========================================
    // Function: Remove the outer-edge mean from corrected power
    // Method: Average the four boundary sides without double-counting corners and subtract the
    //         resulting floor from every Fourier pixel.
    // ==========================================
    void subtractPowerEdgeMean(int n, std::vector<float>& power) {
        if (n < 3 || power.size() != static_cast<std::size_t>(n) * n) return;
        double edgeMean = 0.0;
        for (int i = 1; i < n - 1; ++i) {
            edgeMean += power[static_cast<std::size_t>(i) * n]
                      + power[static_cast<std::size_t>(i) * n + (n - 1)]
                      + power[i]
                      + power[static_cast<std::size_t>(n - 1) * n + i];
        }
        edgeMean /= 4.0 * static_cast<double>(n - 2);
        for (float& value : power) {
            value -= static_cast<float>(edgeMean);
        }
    }

    // ==========================================
    // Function: Convert the configured Stage-3 noise product to Fourier power
    // Method: Transform Type 1/2 real-space stamps and validate/copy Type 3 stored power.
    // ==========================================
    bool prepareNoisePower(int n,
                           const std::vector<float>& noiseProduct,
                           int nstampType,
                           std::vector<float>& noisePower) {
        if (n <= 0
            || noiseProduct.size() != static_cast<std::size_t>(n) * n) {
            return false;
        }

        if (nstampType == 1 || nstampType == 2) {
            double noisePc = 0.0;
            getPower(n, n, noiseProduct, noisePower, 0, noisePc);
        } else if (nstampType == 3) {
            noisePower = noiseProduct;
        } else {
            return false;
        }

        return std::all_of(
            noisePower.begin(), noisePower.end(),
            [](float value) { return std::isfinite(value); });
    }

    // ==========================================
    // Function: Build one noise-corrected source power spectrum
    // Method: Compute raw source power once and delegate its noise correction
    //         to the shared already-transformed-power entry point.
    // ==========================================
    bool buildCorrectedPower(int nx, int ny,
                             const std::vector<float>& sourceStamp,
                             const std::vector<float>& noisePower,
                             int smoothMode,
                             std::vector<float>& correctedPower,
                             double& pc,
                             const HoleSmoothingWeights* weights) {
        if (nx <= 0 || ny <= 0 || nx != ny || smoothMode < 0) {
            return false;
        }
        const std::size_t elements = static_cast<std::size_t>(nx)
                                   * static_cast<std::size_t>(ny);
        if (sourceStamp.size() != elements || noisePower.size() != elements) {
            return false;
        }
        getPower(nx, ny, sourceStamp, correctedPower, 0, pc);
        return correctPower(nx, correctedPower, noisePower, smoothMode, correctedPower, weights);
    }

    // ==========================================
    // Function: Correct an already-computed source power spectrum
    // Method: Copy the raw grid, subtract noise, smooth, and remove the edge
    //         mean in the established order. The output may alias rawPower.
    // ==========================================
    bool correctPower(int n, const std::vector<float>& rawPower,
                      const std::vector<float>& noisePower, int smoothMode,
                      std::vector<float>& correctedPower,
                      const HoleSmoothingWeights* weights) {
        if (n <= 0 || smoothMode < 0) return false;
        const std::size_t elements = static_cast<std::size_t>(n) * n;
        if (rawPower.size() != elements || noisePower.size() != elements) return false;
        correctedPower = rawPower;
        subtractNoisePower(n, correctedPower, noisePower);
        smoothPower(n, n, correctedPower, smoothMode, weights);
        subtractPowerEdgeMean(n, correctedPower);
        return std::all_of(correctedPower.begin(), correctedPower.end(),
                           [](float value) { return std::isfinite(value); });
    }

    // ==========================================
    // Function: Normalize a two-dimensional power spectrum.
    // Method: Preserve F77 center/neighbour coordinates in row-major storage.
    // ==========================================
    void regularizePower(int nx, int ny, std::vector<float>& power, int star_smooth) {
        int cx = nx / 2;
        int cy = ny / 2;

        if (star_smooth >= 1) {
            double temp = 1.0 / power[cy * nx + cx];
            for (float& val : power) {
                val = static_cast<float>(val * temp);
            }
        } else {
            double temp = 4.0 / (power[cy * nx + (cx + 1)] +
                                 power[cy * nx + (cx - 1)] +
                                 power[(cy + 1) * nx + cx] +
                                 power[(cy - 1) * nx + cx]);
            for (float& val : power) {
                val = static_cast<float>(val * temp);
            }
            power[cy * nx + cx] = 1.0f;
        }
    }

    // ==========================================
    // Function: Measure thresholded power-spectrum ellipticity.
    // Method: Preserve F77 x/y flood-fill coordinates in row-major storage.
    // ==========================================
    void getPowerShape(int nx, int ny, const std::vector<float>& power, double& e, double thresh_ratio) {
        int cx = nx / 2;
        int cy = ny / 2;
        double thresh = power[cy * nx + cx] * thresh_ratio;

        double e1 = 0.0;
        double e2 = 0.0;
        double norm = 0.0;

        std::vector<int> mark(nx * ny, 0);
        mark[cy * nx + cx] = 1;

        std::vector<std::pair<int, int>> stack;
        stack.reserve(nx * ny);
        stack.push_back({cx, cy});

        size_t area0 = 0;
        while (stack.size() > area0) {
            size_t tempi = stack.size();
            for (size_t k = area0; k < tempi; ++k) {
                int x = stack[k].first;
                int y = stack[k].second;

                for (int u = std::max(x - 1, 0); u <= std::min(x + 1, nx - 1); ++u) {
                    for (int v = std::max(y - 1, 0); v <= std::min(y + 1, ny - 1); ++v) {
                        int idx = v * nx + u;
                        if (mark[idx] == 0 && power[idx] >= thresh) {
                            mark[idx] = 1;
                            stack.push_back({u, v});

                            double kx = u - cx;
                            double ky = v - cy;
                            e1 += (kx * kx - ky * ky);
                            e2 += 2.0 * kx * ky;
                            norm += (kx * kx + ky * ky);
                        }
                    }
                }
            }
            area0 = tempi;
        }

        if (norm > 0.0) {
            e1 /= norm;
            e2 /= norm;
            e = e1 * e1 + e2 * e2;
        } else {
            e = 0.0;
        }
    }

    // ==========================================
    // Function: Estimate detector and entropy quantiles reproducibly
    // Method: Use stratified four-way mirrored samples, omit non-finite
    //         pixels and take complementary quantiles. The physical row
    //         stride can exceed the number of valid horizontal gradients.
    // ==========================================
    void getSigMed(int nx, int ny, const std::vector<float>& image, float& sig, float& med, int stride) {
        sig = med = 0.0f;
        if (!stride) stride = nx;
        if (nx <= 0 || ny <= 0 || stride < nx ||
            image.size() < static_cast<std::size_t>(ny - 1) * stride + nx) return;
        constexpr std::size_t limit = 8192;
        const int half = (nx + 1) / 2;
        const auto count = static_cast<std::size_t>(half) * ((ny + 1) / 2);
        const auto samples = std::min(count, limit);
        std::vector<float> pixels;
        pixels.reserve(4 * samples);
        for (std::size_t i = 0; i < samples; ++i) {
            const auto begin = i * count / samples;
            const auto end = (i + 1) * count / samples;
            const std::uint32_t offset = static_cast<std::uint32_t>(i) * 2654435769U;
            const auto index = begin + ((std::uint64_t(offset) * (end - begin)) >> 32);
            const int x = index % half, y = index / half;
            const int mx = nx - 1 - x, my = ny - 1 - y;
            const auto add = [&](int xx, int yy) {
                const float value = image[yy * stride + xx];
                if (std::isfinite(value)) pixels.push_back(value);
            };
            add(x, y);
            if (x != mx) add(mx, y);
            if (y != my) add(x, my);
            if (x != mx && y != my) add(mx, my);
        }
        if (pixels.empty()) return;
        std::sort(pixels.begin(), pixels.end());
        const auto n = pixels.size();
        sig = 0.5f * (pixels[n - 1 - n / 6] - pixels[n / 6]);
        med = 0.5f * (pixels[n / 2] + pixels[(n - 1) / 2]);
    }

    // ==========================================
    // Function: Compute periodic five-bin local entropy
    // Method: Classify each input once, slide exact integer column histograms,
    //         and sum cached count*log(count) terms in the original bin order.
    // ==========================================
    void getEntropy(int nx, int ny, const std::vector<float>& image, double sig, double med, int r, std::vector<float>& entropy) {
        entropy.assign(nx > 0 && ny > 0 ? static_cast<std::size_t>(nx) * ny : 0, 0.0f);
        if (entropy.empty() || r < 0) return;
        const std::array<double, 5> edges = {
            0.25 * sig, 0.52 * sig, 0.85 * sig, 1.28 * sig, 100.0 * sig};
        std::vector<unsigned char> bins(entropy.size());
        for (std::size_t index = 0; index < bins.size(); ++index) {
            const double value = std::abs(image[index] - med);
            unsigned char bin = 0;
            while (bin < 4 && value > edges[bin]) ++bin;
            bins[index] = bin;
        }

        const std::size_t side = 2 * static_cast<std::size_t>(r) + 1;
        const std::size_t area = side * side;
        std::vector<double> entropy_terms(area + 1, 0.0);
        for (std::size_t count = 1; count <= area; ++count) {
            const double value = static_cast<double>(count);
            entropy_terms[count] = value * std::log(value);
        }
        const auto wrap = [](std::int64_t coordinate, int limit) {
            const int remainder = static_cast<int>(coordinate % limit);
            return remainder < 0 ? remainder + limit : remainder;
        };

        const int firstLeaving = wrap(-static_cast<std::int64_t>(r), nx);
        const int firstEntering = wrap(static_cast<std::int64_t>(r) + 1, nx);
        using Histogram = std::array<std::size_t, 5>;
        std::vector<Histogram> columns(static_cast<std::size_t>(nx));
        for (int x = 0; x < nx; ++x) {
            for (std::int64_t y = -static_cast<std::int64_t>(r); y <= r; ++y) {
                ++columns[x][bins[static_cast<std::size_t>(wrap(y, ny)) * nx + x]];
            }
        }

        for (int y = 0; y < ny; ++y) {
            int leavingX = firstLeaving;
            int enteringX = firstEntering;
            Histogram counts{};
            for (std::int64_t x = -static_cast<std::int64_t>(r); x <= r; ++x) {
                const Histogram& column = columns[wrap(x, nx)];
                for (int bin = 0; bin < 5; ++bin) counts[bin] += column[bin];
            }
            for (int x = 0; x < nx; ++x) {
                double value = 0.0;
                for (int bin = 0; bin < 5; ++bin) {
                    value += entropy_terms[counts[bin]];
                }
                entropy[static_cast<std::size_t>(y) * nx + x] = static_cast<float>(value);
                const Histogram& leaving = columns[leavingX];
                const Histogram& entering = columns[enteringX];
                if (++leavingX == nx) leavingX = 0;
                if (++enteringX == nx) enteringX = 0;
                for (int bin = 0; bin < 5; ++bin) {
                    counts[bin] -= leaving[bin];
                    counts[bin] += entering[bin];
                }
            }
            const std::size_t leaving =
                static_cast<std::size_t>(wrap(static_cast<std::int64_t>(y) - r, ny)) * nx;
            const std::size_t entering =
                static_cast<std::size_t>(wrap(static_cast<std::int64_t>(y) + r + 1, ny)) * nx;
            for (int x = 0; x < nx; ++x) {
                --columns[x][bins[leaving + x]];
                ++columns[x][bins[entering + x]];
            }
        }
    }

    // ==========================================
    // Function: Remove a smooth continuous image component
    // Method: Transform the active rectangle through func, smooth a compact
    //         work image, then subtract through the caller-supplied map stride.
    // ==========================================
    void removeContinuous(int nx, int ny, int map_stride, std::vector<float>& map,
                          const std::function<double(double, int)>& func, int ord) {
        std::vector<float> maps(nx * ny, 0.0f);
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                maps[j * nx + i] = static_cast<float>(
                    func(map[j * map_stride + i], 1));
            }
        }

        if (ord == 5) {
            smoothImage55(nx, ny, maps, 2);
        } else if (ord == 4) {
            smoothImage55(nx, ny, maps, 1);
        } else {
            smoothImage33(nx, ny, maps);
        }

        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                float val = static_cast<float>(func(maps[j * nx + i], -1));
                map[j * map_stride + i] -= val;
            }
        }
    }

    // ==========================================
    // Function: Perform F77-equivalent 2D complex FFT
    // Method: Reuse the fixed-buffer plan and copy the normalized result back
    //         into the caller's existing complex-vector representation.
    // ==========================================
    void FFT2D(int n1, int n2, std::vector<std::complex<float>>& arr, int direction) {
        const std::size_t count = static_cast<std::size_t>(n1) * n2;
        if (n1 <= 0 || n2 <= 0 || arr.size() < count)
            throw std::invalid_argument("complex FFT dimensions do not match its input");
        const int fftw_direction = direction == 1 ? FFTW_FORWARD : FFTW_BACKWARD;
        auto& workspace = complexFFTWorkspace(n1, n2, fftw_direction);
        for (std::size_t index = 0; index < count; ++index) {
            workspace.value(index) = arr[index];
        }
        workspace.execute();
        for (std::size_t index = 0; index < count; ++index) {
            arr[index] = workspace.value(index);
        }
        if (direction == 1) {
            const float norm = 1.0f / static_cast<float>(count);
            for (std::size_t index = count; index < arr.size(); ++index) arr[index] *= norm;
        }
    }

    // ==========================================
    // Function: Compute F77-equivalent shifted FFT power spectrum
    // Method: Fill the cached forward workspace directly, then apply the
    //         established normalization, power, fftshift, and smoothing.
    // ==========================================
    void getPower(int n1, int n2, const std::vector<float>& map, std::vector<float>& power, int smooth, double& pc) {
        const std::size_t count = static_cast<std::size_t>(n1) * n2;
        if (n1 <= 0 || n2 <= 0 || map.size() < count)
            throw std::invalid_argument("power FFT dimensions do not match its input");
        int n1_2 = n1 / 2;
        int n2_2 = n2 / 2;

        auto& workspace = complexFFTWorkspace(n1, n2, FFTW_FORWARD);
        for (std::size_t index = 0; index < count; ++index) {
            workspace.value(index) = {map[index], 0.0f};
        }
        workspace.execute();

        power.resize(n1 * n2);
        for (int i = 0; i < n1; ++i) {
            int ii = (i + n1_2) % n1;
            for (int j = 0; j < n2; ++j) {
                int jj = (j + n2_2) % n2;
                float val = std::abs(workspace.value(static_cast<std::size_t>(j) * n1 + i));
                power[jj * n1 + ii] = static_cast<float>(val * val);
            }
        }

        pc = power[n2_2 * n1 + n1_2];

        if (smooth == 1) {
            smoothImage55Hole(n1, n2, power);
        } else if (smooth == 2) {
            smoothImage55HoleLn(n1, n2, power);
        }
    }

    // ==========================================
    // Function: Transform a contiguous real-stamp range to full shifted power
    // Method: Validate the input range, execute a retained r2c batch plan, and
    //         reconstruct normalized full images with optional DC outputs.
    // ==========================================
    void getPowerBatch(int nx, int ny, const std::vector<float>& maps,
                       std::size_t first_stamp, int stamp_count,
                       std::vector<float>& power,
                       std::vector<double>* center_power) {
        if (nx <= 0 || ny <= 0 || stamp_count < 0) {
            throw std::invalid_argument("invalid real FFT batch dimensions");
        }
        const std::size_t elements = static_cast<std::size_t>(nx) * ny;
        const std::size_t available = maps.size() / elements;
        if (first_stamp > available
            || static_cast<std::size_t>(stamp_count) > available - first_stamp) {
            throw std::invalid_argument("real FFT batch exceeds its input range");
        }
        if (stamp_count == 0) {
            power.clear();
            if (center_power != nullptr) center_power->clear();
            return;
        }
        auto& workspace = realPowerFFTWorkspace(nx, ny, stamp_count);
        workspace.transform(maps.data() + first_stamp * elements);
        if (center_power != nullptr) center_power->reserve(stamp_count);
        power.resize(elements * stamp_count);
        if (center_power != nullptr) center_power->resize(stamp_count);
        workspace.writePower(power.data(), center_power == nullptr ? nullptr : center_power->data());
    }

    // ==========================================
    // Function: Draw a filled dot at a one-based image coordinate.
    // Method: Map F77 map(x,y) to row-major map[(y-1)*nx+(x-1)].
    // ==========================================
    void drawDot(int nx, int ny, std::vector<float>& map, double x, double y, double intensity, double thickness) {
        int ix = static_cast<int>(x + 0.5);
        int iy = static_cast<int>(y + 0.5);

        int i_start = static_cast<int>(ix - thickness + 0.5);
        int i_end = static_cast<int>(ix + thickness + 0.5);
        int j_start = static_cast<int>(iy - thickness + 0.5);
        int j_end = static_cast<int>(iy + thickness + 0.5);

        for (int i = i_start; i <= i_end; ++i) {
            for (int j = j_start; j <= j_end; ++j) {
                if (i >= 1 && i <= nx && j >= 1 && j <= ny) {
                    map[(j - 1) * nx + (i - 1)] = static_cast<float>(intensity);
                }
            }
        }
    }

    void drawLine(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity, double thickness) {
        double r = std::sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
        if (r > 0.0) {
            double cosx = (x2 - x1) / r;
            double cosy = (y2 - y1) / r;
            int ndots = static_cast<int>(r);
            if (ndots > 0) {
                double dr = r / ndots;
                double x = x1;
                double y = y1;
                drawDot(nx, ny, map, x, y, intensity, thickness);
                for (int i = 0; i < ndots; ++i) {
                    x += dr * cosx;
                    y += dr * cosy;
                    drawDot(nx, ny, map, x, y, intensity, thickness);
                }
            } else {
                drawDot(nx, ny, map, x1, y1, intensity, thickness);
            }
        }
    }

    void drawRectangle(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity, double thickness) {
        drawLine(nx, ny, map, x1, y1, x1, y2, intensity, thickness);
        drawLine(nx, ny, map, x2, y1, x2, y2, intensity, thickness);
        drawLine(nx, ny, map, x1, y1, x2, y1, intensity, thickness);
        drawLine(nx, ny, map, x1, y2, x2, y2, intensity, thickness);
    }

    // ==========================================
    // Function: Draw a filled axis-aligned box.
    // Method: Map F77 map(x,y) to row-major map[(y-1)*nx+(x-1)].
    // ==========================================
    void drawBoxFill(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity) {
        int ix1 = std::max(1, static_cast<int>(x1 + 0.5));
        int ix2 = std::min(nx, static_cast<int>(x2 + 0.5));
        int iy1 = std::max(1, static_cast<int>(y1 + 0.5));
        int iy2 = std::min(ny, static_cast<int>(y2 + 0.5));

        for (int i = ix1; i <= ix2; ++i) {
            for (int j = iy1; j <= iy2; ++j) {
                map[(j - 1) * nx + (i - 1)] = static_cast<float>(intensity);
            }
        }
    }

    void reverseColor(int nx, int ny, std::vector<float>& map) {
        for (float& val : map) {
            val = 255.0f - val;
        }
    }

    void drawShearExpo(int n, std::vector<float>& map, 
                       const std::vector<std::array<double, 4>>& pc, 
                       const std::vector<std::array<double, 5>>& sk, 
                       double intensity, double thickness) {
        map.assign(n * n, 0.0f);
        double xmin = 1e10;
        double xmax = -1e10;
        double ymin = 1e10;
        double ymax = -1e10;
        std::vector<std::array<double, 4>> valid_pc;
        valid_pc.reserve(pc.size());
        for (const auto& chip : pc) {
            if (chip[0] == 0.0 && chip[1] == 0.0 && chip[2] == 0.0 && chip[3] == 0.0) {
                continue;
            }
            valid_pc.push_back(chip);
            xmin = std::min({chip[0], chip[2], xmin});
            xmax = std::max({chip[0], chip[2], xmax});
            ymin = std::min({chip[1], chip[3], ymin});
            ymax = std::max({chip[1], chip[3], ymax});
        }

        int nc = static_cast<int>(valid_pc.size());
        if (nc == 0) {
            reverseColor(n, n, map);
            return;
        }

        double margin_val = 0.05;
        double dx = (xmax - xmin) * margin_val;
        double dy = (ymax - ymin) * margin_val;
        xmin -= dx;
        xmax += dx;
        ymin -= dy;
        ymax += dy;
        double ratiox = (n - 1.0) / (xmax - xmin);
        double ratioy = (n - 1.0) / (ymax - ymin);

        for (int i = 0; i < nc; ++i) {
            double x1 = (valid_pc[i][0] - xmin) * ratiox + 1.0;
            double x2 = (valid_pc[i][2] - xmin) * ratiox + 1.0;
            double y1 = (valid_pc[i][1] - ymin) * ratioy + 1.0;
            double y2 = (valid_pc[i][3] - ymin) * ratioy + 1.0;
            drawRectangle(n, n, map, x1, y1, x2, y2, intensity, thickness);
        }

        int ns = sk.size();
        if (ns == 0) {
            reverseColor(n, n, map);
            return;
        }

        auto sk_local = sk;
        for (int i = 0; i < ns; ++i) {
            sk_local[i][0] = (sk[i][0] - xmin) * ratiox + 1.0;
            sk_local[i][1] = (sk[i][1] - ymin) * ratioy + 1.0;
        }

        double tmp = ns;
        double dd = n / std::sqrt(tmp) * 0.25;

        double kmin = 10000.0;
        double kmax = -kmin;
        std::vector<double> e(ns);
        std::vector<double> tt(ns);

        for (int i = 0; i < ns; ++i) {
            kmin = std::min(kmin, sk_local[i][2]);
            kmax = std::max(kmax, sk_local[i][2]);
            e[i] = std::sqrt(sk_local[i][3] * sk_local[i][3] + sk_local[i][4] * sk_local[i][4]);
            tt[i] = e[i];
        }

        std::sort(tt.begin(), tt.end());
        tmp = std::max(std::abs(kmax), std::abs(kmin)) * 0.01;
        double ratio = intensity * 0.7 / (kmax - kmin + tmp);

        for (int i = 0; i < ns; ++i) {
            double tmp_val = (sk_local[i][2] - kmin) * ratio + 1.0;
            drawBoxFill(n, n, map, sk_local[i][0] - dd, sk_local[i][1] - dd, sk_local[i][0] + dd, sk_local[i][1] + dd, tmp_val);
        }

        ratio = dd / tt[std::max(0, ns * 3 / 4 - 1)];
        for (int i = 0; i < ns; ++i) {
            if (e[i] <= 0.0) continue;
            double cos2t = sk_local[i][3] / e[i];
            double cost = std::sqrt((1.0 + cos2t) * 0.5);
            double sint = std::sqrt((1.0 - cos2t) * 0.5);
            if (sk_local[i][4] > 0.0) {
                sint = -sint;
            }
            double x1 = sk_local[i][0] - e[i] * ratio * cost;
            double x2 = sk_local[i][0] + e[i] * ratio * cost;
            double y1 = sk_local[i][1] - e[i] * ratio * sint;
            double y2 = sk_local[i][1] + e[i] * ratio * sint;
            drawLine(n, n, map, x1, y1, x2, y2, intensity, 0.0);
        }

        reverseColor(n, n, map);
    }
}
