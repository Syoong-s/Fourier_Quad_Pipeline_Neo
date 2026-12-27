#ifndef PCA_IMAGE_LAYOUT_HPP
#define PCA_IMAGE_LAYOUT_HPP

#include <algorithm>
#include <array>
#include <cstddef>

namespace PCAImageLayout {

// ==========================================
// Function: Accumulate a block's first and second moments in sample order
// Method: Update adjacent covariance columns together. Each lane sums the
//         samples in the original order before adding the block total. Use
//         symmetry only for the product of the two finite residual pixels.
// ==========================================
inline void accumulateBlock(int samples, int pixels, const double* block,
                            double* sum, double* sumProducts) {
    for (int i = 0; i < samples; ++i) {
        const auto* row = block + static_cast<std::size_t>(i) * pixels;
        for (int j = 0; j < pixels; ++j) sum[j] += row[j];
    }

    constexpr int width = 64;
    for (int j = 0; j < pixels; ++j) {
        for (int first = j; first < pixels; first += width) {
            const int count = std::min(width, pixels - first);
            std::array<double, width> products{};
            for (int i = 0; i < samples; ++i) {
                const auto* row = block + static_cast<std::size_t>(i) * pixels;
                const double left = row[j];
                for (int lane = 0; lane < count; ++lane) {
                    products[lane] += left * row[first + lane];
                }
            }
            for (int lane = 0; lane < count; ++lane) {
                const int k = first + lane;
                sumProducts[static_cast<std::size_t>(j) * pixels + k] += products[lane];
                if (j != k) sumProducts[static_cast<std::size_t>(k) * pixels + j] += products[lane];
            }
        }
    }
}

// ==========================================
// Function: Copy one residual stamp into a PCA sample row
// Method: Preserve the image's contiguous row-major pixel order exactly.
// ==========================================
inline void copySampleRowMajor(const float* source, int pixelCount,
                               double* destination) {
    std::transform(source, source + pixelCount, destination,
                   [](float value) { return static_cast<double>(value); });
}

// ==========================================
// Function: Center one residual stamp for PCA projection
// Method: Subtract the matching row-major PCA mean from each image pixel.
// ==========================================
inline void centerSampleRowMajor(const float* source, const double* mean,
                                 int pixelCount, double* centered) {
    for (int pixel = 0; pixel < pixelCount; ++pixel) {
        centered[pixel] = static_cast<double>(source[pixel]) - mean[pixel];
    }
}

// ==========================================
// Function: Reconstruct one row-major residual image from PCA coefficients
// Method: Store components as [pixel][mode] and apply every retained mode
//         to the mean at the same image pixel.
// ==========================================
inline void reconstructRowMajor(const double* mean, const double* components,
                                int pixelCount, int modeCount,
                                const float* coefficients, float* output) {
    for (int pixel = 0; pixel < pixelCount; ++pixel) {
        double value = mean[pixel];
        for (int mode = 0; mode < modeCount; ++mode) {
            const std::size_t componentIndex =
                static_cast<std::size_t>(pixel) * modeCount + mode;
            value += components[componentIndex]
                * coefficients[mode];
        }
        output[pixel] = static_cast<float>(value);
    }
}

}  // namespace PCAImageLayout

#endif  // PCA_IMAGE_LAYOUT_HPP
