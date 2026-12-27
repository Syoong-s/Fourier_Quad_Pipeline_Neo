#ifndef IMAGE_PROCESSING_HPP
#define IMAGE_PROCESSING_HPP

#include <vector>
#include <array>
#include <complex>
#include <functional>
#include <cstddef>

namespace ImageProcessing {
    // ==========================================
    // Function: Specify the source to associate with the current stamp
    // Method: Measure subpixel offsets from its centre pixel and keep the
    //         original policy for legacy and fixed-centre photometry callers.
    // ==========================================
    struct SourceAnchor {
        enum Mode { NearestCore, BlindPeak, Projected } mode = NearestCore;
        double dx = 0.0, dy = 0.0;
        double tolerance = 0.0;
        // Optional width for projected association thresholds in science units.
        // Zero uses the catalogue width. Photometry always uses the catalogue width.
        double projectedSigma = 0.0;
    };

    // Source detection & masking
    void markSource(int n, const std::vector<float>& stamp, std::vector<int>& weight, double sig, 
                    double source_thresh, double core_thresh, int boundx[2], int boundy[2], 
                    double& total_flux, int& total_area, double& peak, double& half_light_flux, 
                    int& half_light_area, int& flag, double& radius, int& xp, int& yp,
                    SourceAnchor anchor = {});

    void markNoise(int n, const std::vector<float>& stamp, std::vector<int>& weight, double sig,
                   double source_thresh, double core_thresh);

    // Plane coefficients in the outer stamp's one-based pixel grid and the
    // upper triangle of their OLS covariance (aa, ab, ac, bb, bc, cc).
    struct StampPlane {
        std::array<double, 3> coefficients{};
        std::array<double, 6> covariance{};
    };

    // Stamp flattening
    void flattenStamp2D(int ns, int nl, std::vector<float>& stamp,
                        const std::vector<int>& weight, int& ierror, StampPlane* plane = nullptr);
    void flattenStampNew(int ns, int nl, std::vector<float>& stamp,
                         const std::vector<int>& weight, int& ierror);

    // Grid decorating (replacing masked pixels with noise)
    void decorateStamp(int ns, double sig, const std::vector<int>& weights, std::vector<float>& stamp);
    // ==========================================
    // Function: Fill masked source pixels from one dynamic correlated-noise realization
    // Method: Clip/normalize transient synthesis power, inverse transform on G, and central-crop.
    // ==========================================
    bool decorateStampCorrelated(int stampSize,
                                 int synthesisSize,
                                 const std::vector<float>& synthesisPower,
                                 double zeroLagCovariance,
                                 const std::vector<int>& weights,
                                 std::vector<float>& stamp);

    // Image smoothing (3x3 grid)
    void smoothGrid33(std::vector<float>& f);
    void smoothImage33(int nx, int ny, std::vector<float>& map);

    // Image smoothing (5x5 grid)
    void smoothGrid55(std::vector<float>& f);
    void smoothGrid55_3rd_order(std::vector<float>& f);
    void smoothImage55(int nx, int ny, std::vector<float>& map, int ord);
    void smoothImage55(int nx, int ny, const std::vector<float>& map, int ord,
                       std::vector<float>& output);

    // ==========================================
    // Structure: Own fixed-neighborhood smoothing weights for one exposure
    // Method: Retain valid sample indices and double-precision center weights
    //         for each possible hole position in the 5x5 neighborhood.
    // ==========================================
    struct HoleSmoothingWeights {
        struct Kernel {
            std::array<int, 21> indices{};
            std::array<double, 21> weights{};
            int count = 0;
        };

        std::array<Kernel, 25> kernels{};
        int nx = 0;
        int ny = 0;
        std::vector<std::array<int, 21>> sample_indices;
        std::vector<unsigned char> kernel_indices;

        // ==========================================
        // Function: Prepare hole weights and optional fixed-grid neighborhoods
        // Method: Solve the pivoted QR responses and retain periodic sample
        //         indices when positive grid dimensions are supplied.
        // ==========================================
        explicit HoleSmoothingWeights(int nx = 0, int ny = 0);
    };

    // Image smoothing with holes (excludes central pixel)
    void smoothGrid55WithHole(const std::vector<float>& f, int xh, int yh, float& fc);
    void smoothImage55Hole(int nx, int ny, std::vector<float>& map,
                           const HoleSmoothingWeights* weights = nullptr);
    void smoothImage55HoleLn(int nx, int ny, std::vector<float>& map,
                             const HoleSmoothingWeights* weights = nullptr);

    // ==========================================
    // Function: Evaluate the logarithmically smoothed central power pixel
    // Method: Preserve the global offset and float intermediates while
    //         evaluating the center's original hole kernel.
    // ==========================================
    float logSmoothedPowerCenter(int nx, int ny, const std::vector<float>& map,
                                 const HoleSmoothingWeights* weights = nullptr);

    // Power spectrum utilities
    void subtractNoisePower(int n, std::vector<float>& sourcePower,
                            const std::vector<float>& noisePower);
    void smoothPower(int nx, int ny, std::vector<float>& power, int smoothMode,
                     const HoleSmoothingWeights* weights = nullptr);
    void subtractPowerEdgeMean(int n, std::vector<float>& power);
    bool prepareNoisePower(int n,
                           const std::vector<float>& noiseProduct,
                           int nstampType,
                           std::vector<float>& noisePower);
    bool buildCorrectedPower(int nx, int ny,
                             const std::vector<float>& sourceStamp,
                             const std::vector<float>& noisePower,
                             int smoothMode,
                             std::vector<float>& correctedPower,
                             double& pc,
                             const HoleSmoothingWeights* weights = nullptr);
    // ==========================================
    // Function: Correct a source spectrum already available to the caller
    // Method: Apply noise subtraction, smoothing, and edge subtraction in order.
    // ==========================================
    bool correctPower(int n, const std::vector<float>& rawPower,
                      const std::vector<float>& noisePower, int smoothMode,
                      std::vector<float>& correctedPower,
                      const HoleSmoothingWeights* weights = nullptr);
    void regularizePower(int nx, int ny, std::vector<float>& power, int star_smooth);
    void getPowerShape(int nx, int ny, const std::vector<float>& power, double& e, double thresh_ratio);

    // Background statistics
    void getSigMed(int nx, int ny, const std::vector<float>& image, float& sig, float& med, int stride = 0);
    void getEntropy(int nx, int ny, const std::vector<float>& image, double sig, double med, int r, std::vector<float>& entropy);

    // Background continuous removal
    void removeContinuous(int nx, int ny, int map_stride, std::vector<float>& map,
                          const std::function<double(double, int)>& func, int ord);

    // 2D FFT wrappers using FFTW3
    void FFT2D(int n1, int n2, std::vector<std::complex<float>>& arr, int direction);
    void getPower(int n1, int n2, const std::vector<float>& map, std::vector<float>& power, int smooth, double& pc);

    // Bound the Stage-4/6 temporary power arrays to one batch of stamps.
    inline constexpr int power_fft_batch_size = 64;

    // ==========================================
    // Function: Transform a contiguous range of real stamps to shifted power
    // Method: Reuse an aligned batched r2c plan, reconstruct the full grid,
    //         and optionally return each normalized DC power.
    // ==========================================
    void getPowerBatch(int nx, int ny, const std::vector<float>& maps,
                       std::size_t first_stamp, int stamp_count,
                       std::vector<float>& power,
                       std::vector<double>* center_power = nullptr);

    // Drawing utilities for diagnostic shape catalogs
    void drawDot(int nx, int ny, std::vector<float>& map, double x, double y, double intensity, double thickness);
    void drawLine(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity, double thickness);
    void drawRectangle(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity, double thickness);
    void drawBoxFill(int nx, int ny, std::vector<float>& map, double x1, double y1, double x2, double y2, double intensity);
    void reverseColor(int nx, int ny, std::vector<float>& map);
    void drawShearExpo(int n, std::vector<float>& map, 
                       const std::vector<std::array<double, 4>>& pc, 
                       const std::vector<std::array<double, 5>>& sk, 
                       double intensity, double thickness);
}

#endif // IMAGE_PROCESSING_HPP
