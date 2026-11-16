#include "process_main/ImageProcessing.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace {

// ==========================================
// Function: Stop on a failed numerical invariant
// Method: Identify the affected smoothing or real FFT batch contract.
// ==========================================
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

// ==========================================
// Function: Compare complete float representations
// Method: Preserve signed zeros and non-finite values in exact kernel checks.
// ==========================================
void requireSame(const std::vector<float>& first, const std::vector<float>& second) {
    require(first.size() == second.size(), "exact comparison changed size");
    require(first.empty() || std::memcmp(first.data(), second.data(), first.size() * sizeof(float)) == 0,
            "prepared smoothing or center prediction changed a float representation");
}

// ==========================================
// Function: Verify prepared neighborhoods and the selective central smoother
// Method: Compare the runtime neighborhood traversal and full-image log result
//         over small, odd, rectangular, signed, extreme and non-finite inputs.
// ==========================================
void testPreparedSmoothing() {
    const ImageProcessing::HoleSmoothingWeights runtime_weights;
    std::mt19937 generator(7311);
    std::normal_distribution<float> normal;
    for (const auto shape : {std::pair<int, int>{1, 1}, {2, 3}, {7, 9}, {31, 33}, {64, 64}}) {
        const int nx = shape.first;
        const int ny = shape.second;
        const ImageProcessing::HoleSmoothingWeights prepared(nx, ny);
        for (int kind = 0; kind < 12; ++kind) {
            std::vector<float> image(nx * ny);
            for (float& pixel : image) {
                const float value = normal(generator);
                if (kind == 0) pixel = 0.0f;
                else if (kind == 1) pixel = std::abs(value);
                else if (kind == 2) pixel = value;
                else if (kind == 3) pixel = value * 1.0e36f;
                else if (kind == 4) pixel = value * 1.0e-36f;
                else if (kind == 5) pixel = value < 0.0f
                    ? -std::numeric_limits<float>::max() : std::numeric_limits<float>::max();
                else if (kind == 6) pixel = value < 0.0f ? -0.0f : 0.0f;
                else if (kind == 7) pixel = value < 0.0f ? 0.0f : std::numeric_limits<float>::denorm_min();
                else pixel = value;
            }
            const std::size_t center = static_cast<std::size_t>(ny / 2) * nx + nx / 2;
            if (kind == 8) image.front() = std::numeric_limits<float>::quiet_NaN();
            if (kind == 9) image.front() = std::numeric_limits<float>::infinity();
            if (kind == 10) image[center] = std::numeric_limits<float>::quiet_NaN();
            if (kind == 11) image[center] = -std::numeric_limits<float>::infinity();
            auto expected = image;
            auto actual = image;
            ImageProcessing::smoothImage55Hole(nx, ny, expected, &runtime_weights);
            ImageProcessing::smoothImage55Hole(nx, ny, actual, &prepared);
            requireSame(expected, actual);
            expected = image;
            actual = image;
            ImageProcessing::smoothImage55HoleLn(nx, ny, expected, &runtime_weights);
            ImageProcessing::smoothImage55HoleLn(nx, ny, actual, &prepared);
            requireSame(expected, actual);
            requireSame({expected[center]}, {ImageProcessing::logSmoothedPowerCenter(nx, ny, image, &prepared)});
            requireSame({expected[center]}, {ImageProcessing::logSmoothedPowerCenter(nx, ny, image, &runtime_weights)});
        }
    }
    std::vector<float> empty;
    ImageProcessing::smoothImage55Hole(0, 0, empty);
    require(empty.empty(), "empty smoothing must remain empty");
    require(std::isnan(ImageProcessing::logSmoothedPowerCenter(0, 0, empty)),
            "invalid center geometry must be identifiable");
}

// ==========================================
// Function: Verify arbitrary real FFT batch shapes and ranges
// Method: Compare the unchanged complex FFT entry point with single, complete,
//         partial and multi-block real batches using per-stamp peak scaling.
// ==========================================
void testRealBatches() {
    double maximum_scaled_error = 0.0;
    std::mt19937 generator(9117);
    std::normal_distribution<float> normal;
    for (const auto shape : {std::pair<int, int>{1, 1}, {2, 3}, {7, 9}, {16, 16}, {31, 33}, {64, 64}}) {
        const int nx = shape.first;
        const int ny = shape.second;
        const std::size_t area = static_cast<std::size_t>(nx) * ny;
        double shape_error = 0.0;
        constexpr int total = 132;
        std::vector<float> maps(area * total);
        for (int stamp = 0; stamp < total; ++stamp) {
            for (std::size_t pixel = 0; pixel < area; ++pixel) {
                float value = normal(generator);
                if (stamp % 5 == 0) value = 0.0f;
                if (stamp % 5 == 1) value = 3.0f;
                if (stamp % 5 == 2) value = pixel == area / 2 ? 2.0f : 0.0f;
                maps[static_cast<std::size_t>(stamp) * area + pixel] = value;
            }
        }
        for (int count : {0, 1, 2, 7, 63, 64, 65, 129}) {
            constexpr std::size_t first = 2;
            std::vector<float> actual;
            std::vector<double> centers;
            ImageProcessing::getPowerBatch(nx, ny, maps, first, count, actual, &centers);
            require(actual.size() == area * count && centers.size() == static_cast<std::size_t>(count),
                    "real FFT batch dimensions changed");
            for (int stamp = 0; stamp < count; ++stamp) {
                std::vector<float> input(maps.begin() + (first + stamp) * area,
                                         maps.begin() + (first + stamp + 1) * area);
                std::vector<float> expected;
                double center = 0.0;
                ImageProcessing::getPower(nx, ny, input, expected, 0, center);
                const double scale = std::max(1.0e-30,
                    static_cast<double>(*std::max_element(expected.begin(), expected.end())));
                for (std::size_t pixel = 0; pixel < area; ++pixel) {
                    const double error = std::abs(static_cast<double>(expected[pixel])
                        - actual[static_cast<std::size_t>(stamp) * area + pixel]) / scale;
                    maximum_scaled_error = std::max(maximum_scaled_error, error);
                    shape_error = std::max(shape_error, error);
                    require(error < 5.0e-6, "real FFT batch differs from the complex reference");
                }
                const std::size_t dc = static_cast<std::size_t>(stamp) * area
                    + static_cast<std::size_t>(ny / 2) * nx + nx / 2;
                require(centers[stamp] == actual[dc], "real FFT batch DC index changed");
                require(std::abs(center - centers[stamp]) / scale < 5.0e-6,
                        "real FFT batch DC differs from the complex reference");
            }
        }
        auto aliased = maps;
        std::vector<float> expected;
        ImageProcessing::getPowerBatch(nx, ny, maps, 3, 7, expected);
        ImageProcessing::getPowerBatch(nx, ny, aliased, 3, 7, aliased);
        requireSame(expected, aliased);
        std::vector<float> untouched(3, 17.0f);
        bool rejected = false;
        try {
            ImageProcessing::getPowerBatch(nx, ny, maps, total, 1, untouched);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        require(rejected && untouched == std::vector<float>(3, 17.0f),
                "invalid batch range must preserve existing output");
        std::cout << "real FFT " << nx << 'x' << ny
                  << " maximum peak-scaled error " << shape_error << '\n';
    }
    std::cout << "real FFT maximum peak-scaled error " << maximum_scaled_error << '\n';
}

// ==========================================
// Function: Verify independent FFTs and stored-power noise semantics
// Method: Compare every correction mode and isolate a non-finite stamp within
//         a batch so adjacent valid spectra retain their own numerical results.
// ==========================================
void testNoiseAndIsolation() {
    constexpr int n = 16;
    constexpr std::size_t area = n * n;
    std::vector<float> maps(3 * area);
    std::vector<float> noise(3 * area);
    for (std::size_t index = 0; index < maps.size(); ++index) {
        maps[index] = static_cast<float>(0.2 * std::sin(0.31 * index) + 2.0);
        noise[index] = static_cast<float>(0.001 * std::cos(0.17 * index));
    }
    std::vector<float> raw_batch, noise_batch;
    ImageProcessing::getPowerBatch(n, n, maps, 0, 3, raw_batch);
    ImageProcessing::getPowerBatch(n, n, noise, 0, 3, noise_batch);
    const ImageProcessing::HoleSmoothingWeights weights(n, n);
    for (int stamp = 0; stamp < 3; ++stamp) {
        const std::vector<float> input(maps.begin() + stamp * area, maps.begin() + (stamp + 1) * area);
        const std::vector<float> noise_stamp(noise.begin() + stamp * area, noise.begin() + (stamp + 1) * area);
        std::vector<float> expected_raw;
        double dc = 0.0;
        ImageProcessing::getPower(n, n, input, expected_raw, 0, dc);
        const std::vector<float> actual_raw(raw_batch.begin() + stamp * area, raw_batch.begin() + (stamp + 1) * area);
        for (int type : {1, 2, 3}) {
            std::vector<float> expected_noise;
            require(ImageProcessing::prepareNoisePower(n, noise_stamp, type, expected_noise),
                    "reference noise preparation failed");
            const std::vector<float> actual_noise = type == 3 ? noise_stamp
                : std::vector<float>(noise_batch.begin() + stamp * area, noise_batch.begin() + (stamp + 1) * area);
            for (int mode : {0, 1, 2, 3}) {
                std::vector<float> expected, actual;
                require(ImageProcessing::correctPower(n, expected_raw, expected_noise, mode, expected, &weights)
                            && ImageProcessing::correctPower(n, actual_raw, actual_noise, mode, actual, &weights),
                        "noise-corrected power must remain valid");
                const double scale = std::max(1.0e-30,
                    static_cast<double>(*std::max_element(expected.begin(), expected.end())));
                for (std::size_t pixel = 0; pixel < area; ++pixel) {
                    require(std::abs(static_cast<double>(expected[pixel]) - actual[pixel]) / scale < 1.0e-5,
                            "noise or smoothing mode changed corrected power");
                }
            }
        }
    }
    auto contaminated = maps;
    contaminated[area + 7] = std::numeric_limits<float>::quiet_NaN();
    std::vector<float> actual;
    ImageProcessing::getPowerBatch(n, n, contaminated, 0, 3, actual);
    requireSame(std::vector<float>(raw_batch.begin(), raw_batch.begin() + area),
                std::vector<float>(actual.begin(), actual.begin() + area));
    requireSame(std::vector<float>(raw_batch.begin() + 2 * area, raw_batch.end()),
                std::vector<float>(actual.begin() + 2 * area, actual.end()));
}

}  // namespace

// ==========================================
// Function: Run Stage-4/6 numerical regression coverage
// Method: Check exact smoothing, center-only SNR, real FFT error, batch tails,
//         in-place output, noise types, and non-finite stamp isolation.
// ==========================================
int main() {
    testPreparedSmoothing();
    testRealBatches();
    testNoiseAndIsolation();
    std::cout << "Stage-4/6 numerical tests passed\n";
    return EXIT_SUCCESS;
}
