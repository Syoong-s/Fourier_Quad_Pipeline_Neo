#include "process_main/ImageProcessing.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>
#include <complex>
#include <utility>
#include <fftw3.h>

namespace {

    // ==========================================
    // Function: Compare two float power grids within scaled tolerance
    // Method: Apply a mixed absolute/relative bound and report the first differing Fourier pixel.
    // ==========================================
    bool vectorsNear(const std::vector<float>& first,
                     const std::vector<float>& second,
                     double tolerance,
                     const char* label) {
        if (first.size() != second.size()) {
            std::cerr << label << ": size mismatch\n";
            return false;
        }
        for (std::size_t i = 0; i < first.size(); ++i) {
            const double scale = std::max({
                1.0, std::abs(static_cast<double>(first[i])),
                std::abs(static_cast<double>(second[i]))});
            if (std::abs(static_cast<double>(first[i])
                         - static_cast<double>(second[i])) > tolerance * scale) {
                std::cerr << label << ": mismatch at " << i << "\n";
                return false;
            }
        }
        return true;
    }

    // ==========================================
    // Function: Measure the production outer-edge mean
    // Method: Sum four boundary sides without corners and divide by 4*(n-2).
    // ==========================================
    double outerEdgeMean(int n, const std::vector<float>& power) {
        double mean = 0.0;
        for (int i = 1; i < n - 1; ++i) {
            mean += power[static_cast<std::size_t>(i) * n]
                  + power[static_cast<std::size_t>(i) * n + (n - 1)]
                  + power[i]
                  + power[static_cast<std::size_t>(n - 1) * n + i];
        }
        return mean / (4.0 * static_cast<double>(n - 2));
    }

    // ==========================================
    // Function: Reproduce the former positive-only logarithmic smoother
    // Method: Use the legacy 1e-4 span offset around the unchanged hole smoother for regression.
    // ==========================================
    void legacyPositiveLogSmooth(int nx, int ny, std::vector<float>& power) {
        const auto extrema = std::minmax_element(power.begin(), power.end());
        const float offset = 1.0e-4f * (*extrema.second - *extrema.first);
        for (float& value : power) {
            value = std::log(value + offset);
        }
        ImageProcessing::smoothImage55Hole(nx, ny, power);
        for (float& value : power) {
            value = std::exp(value) - offset;
        }
    }

    // ==========================================
    // Function: Verify signed-safe and positive-only logarithmic smoothing
    // Method: Require finite output for mixed-sign/zero input and near-legacy output when the old
    //         positive-map offset was already valid.
    // ==========================================
    bool testSignedLogSmoothing() {
        constexpr int n = 8;
        std::vector<float> signedPower(n * n, 0.0f);
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                signedPower[static_cast<std::size_t>(y) * n + x]
                    = static_cast<float>(0.4 * std::sin(0.7 * x)
                                         - 0.6 * std::cos(0.4 * y));
            }
        }
        signedPower[0] = 0.0f;
        ImageProcessing::smoothImage55HoleLn(n, n, signedPower);
        if (!std::all_of(signedPower.begin(), signedPower.end(),
                         [](float value) { return std::isfinite(value); })) {
            return false;
        }

        std::vector<float> positive(n * n, 0.0f);
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                positive[static_cast<std::size_t>(y) * n + x]
                    = static_cast<float>(2.0 + 0.04 * x + 0.03 * y
                                         + 0.02 * std::sin(0.2 * x * y));
            }
        }
        std::vector<float> legacy = positive;
        legacyPositiveLogSmooth(n, n, legacy);
        ImageProcessing::smoothImage55HoleLn(n, n, positive);
        return vectorsNear(positive, legacy, 2.0e-6, "positive log regression");
    }

    // ==========================================
    // Function: Verify corrected-power construction for star and galaxy smoothing modes
    // Method: Compare the unified helper with explicit raw-FFT, subtract, smooth, edge order for
    //         modes 0/1/2, preserve unsupported positive modes, and reject the former order.
    // ==========================================
    bool testCorrectedPowerOrder() {
        constexpr int n = 8;
        std::vector<float> source(n * n, 0.0f);
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                source[static_cast<std::size_t>(y) * n + x]
                    = static_cast<float>(0.2 + 0.03 * x - 0.01 * y
                                         + 0.05 * std::sin(0.5 * x + 0.2 * y));
            }
        }
        source[static_cast<std::size_t>(n / 2) * n + n / 2] += 5.0f;

        std::vector<float> rawPower;
        double rawPc = 0.0;
        ImageProcessing::getPower(n, n, source, rawPower, 0, rawPc);

        std::vector<float> storedNoise(rawPower.size(), 0.0f);
        for (std::size_t i = 0; i < rawPower.size(); ++i) {
            const int signedIndex = static_cast<int>(i % 9U) - 4;
            storedNoise[i] = 0.35f * rawPower[i]
                           + static_cast<float>(signedIndex) * 2.0e-4f;
        }

        std::vector<float> starPower;
        for (int smoothMode = 0; smoothMode <= 3; ++smoothMode) {
            std::vector<float> expected = rawPower;
            ImageProcessing::subtractNoisePower(n, expected, storedNoise);
            ImageProcessing::smoothPower(n, n, expected, smoothMode);
            ImageProcessing::subtractPowerEdgeMean(n, expected);

            std::vector<float> actual;
            double actualPc = 0.0;
            if (!ImageProcessing::buildCorrectedPower(
                    n, n, source, storedNoise, smoothMode, actual, actualPc)
                || std::abs(actualPc - rawPc) > 1.0e-12
                || !vectorsNear(actual, expected, 2.0e-7, "corrected power order")
                || std::abs(outerEdgeMean(n, actual)) > 2.0e-7) {
                return false;
            }

            if (smoothMode == 1 || smoothMode == 2) {
                std::vector<float> wrong = rawPower;
                ImageProcessing::smoothPower(n, n, wrong, smoothMode);
                ImageProcessing::subtractNoisePower(n, wrong, storedNoise);
                ImageProcessing::subtractPowerEdgeMean(n, wrong);
                double maximumDifference = 0.0;
                for (std::size_t i = 0; i < actual.size(); ++i) {
                    maximumDifference = std::max(
                        maximumDifference,
                        std::abs(static_cast<double>(actual[i])
                                 - static_cast<double>(wrong[i])));
                }
                if (maximumDifference <= 1.0e-7) return false;
            }

            if (smoothMode == 2) starPower = actual;
        }

        ImageProcessing::regularizePower(n, n, starPower, 2);
        const float center = starPower[static_cast<std::size_t>(n / 2) * n + n / 2];
        return std::all_of(starPower.begin(), starPower.end(),
                           [](float value) { return std::isfinite(value); })
            && std::abs(center - 1.0f) <= 2.0e-6f;
    }

    // ==========================================
    // Function: Verify equivalence after Type-1 and Type-2 noise-power preparation
    // Method: FFT one fixed real-space noise stamp for Types 1/2, feed that explicit power to
    //         Type 3, and compare corrected products for modes 0/1/2 plus unsupported mode 3.
    // ==========================================
    bool testNoiseProductModeEquivalence() {
        constexpr int n = 8;
        std::vector<float> sourceStamp(n * n, 0.0f);
        std::vector<float> noiseStamp(n * n, 0.0f);
        for (int y = 0; y < n; ++y) {
            for (int x = 0; x < n; ++x) {
                const std::size_t index = static_cast<std::size_t>(y) * n + x;
                sourceStamp[index] = static_cast<float>(
                    0.08 * x - 0.03 * y + 0.04 * std::cos(0.3 * x * y));
                noiseStamp[index] = static_cast<float>(
                    0.12 * std::sin(0.6 * x + 0.2 * y)
                    - 0.07 * std::cos(0.4 * y));
            }
        }
        sourceStamp[static_cast<std::size_t>(n / 2) * n + n / 2] += 4.0f;

        std::vector<float> explicitNoisePower;
        double noisePc = 0.0;
        ImageProcessing::getPower(
            n, n, noiseStamp, explicitNoisePower, 0, noisePc);

        std::vector<float> type1NoisePower;
        std::vector<float> type2NoisePower;
        std::vector<float> type3NoisePower;
        if (!ImageProcessing::prepareNoisePower(
                n, noiseStamp, 1, type1NoisePower)
            || !ImageProcessing::prepareNoisePower(
                n, noiseStamp, 2, type2NoisePower)
            || !vectorsNear(type1NoisePower, type2NoisePower, 2.0e-7,
                            "prepared real-space noise mode equivalence")
            || !ImageProcessing::prepareNoisePower(
                n, explicitNoisePower, 3, type3NoisePower)
            || !vectorsNear(type1NoisePower, type3NoisePower, 2.0e-7,
                            "prepared noise mode equivalence")) {
            return false;
        }

        for (int smoothMode = 0; smoothMode <= 3; ++smoothMode) {
            std::vector<float> type1Corrected;
            std::vector<float> type3Corrected;
            double type1Pc = 0.0;
            double type3Pc = 0.0;
            if (!ImageProcessing::buildCorrectedPower(
                    n, n, sourceStamp, type1NoisePower, smoothMode,
                    type1Corrected, type1Pc)
                || !ImageProcessing::buildCorrectedPower(
                    n, n, sourceStamp, type3NoisePower, smoothMode,
                    type3Corrected, type3Pc)
                || std::abs(type1Pc - type3Pc) > 1.0e-12
                || !vectorsNear(type1Corrected, type3Corrected, 2.0e-7,
                                "corrected noise mode equivalence")) {
                return false;
            }
        }

        std::vector<float> rejected;
        return !ImageProcessing::prepareNoisePower(n, noiseStamp, 0, rejected)
            && !ImageProcessing::prepareNoisePower(n, noiseStamp, 4, rejected)
            && !ImageProcessing::prepareNoisePower(n + 1, noiseStamp, 1, rejected);
    }

    // ==========================================
    // Function: Compare cached transforms against a fresh FFTW plan
    // Method: Alternate dimensions and directions, including oversized caller
    //         storage, and check forward normalization plus real-source powers.
    // ==========================================
    bool testCachedTransforms() {
        for (int repeat = 0; repeat < 3; ++repeat) {
            for (const auto shape : {std::pair<int, int>{8, 8}, {7, 5}, {8, 8}, {16, 8}}) {
                const int nx = shape.first;
                const int ny = shape.second;
                const std::size_t count = static_cast<std::size_t>(nx) * ny;
                for (int direction : {1, -1}) {
                    std::vector<std::complex<float>> expected(count + 2);
                    for (std::size_t i = 0; i < expected.size(); ++i)
                        expected[i] = {static_cast<float>(std::sin(i * 0.31)),
                                       static_cast<float>(std::cos(i * 0.17))};
                    auto actual = expected;
                    auto* data = reinterpret_cast<fftwf_complex*>(expected.data());
                    auto plan = fftwf_plan_dft_2d(ny, nx, data, data,
                        direction == 1 ? FFTW_FORWARD : FFTW_BACKWARD, FFTW_ESTIMATE);
                    fftwf_execute(plan);
                    fftwf_destroy_plan(plan);
                    if (direction == 1)
                        for (auto& value : expected) value *= 1.0f / static_cast<float>(count);
                    ImageProcessing::FFT2D(nx, ny, actual, direction);
                    for (std::size_t i = 0; i < actual.size(); ++i)
                        if (std::abs(actual[i] - expected[i])
                            > 2.0e-6f * std::max(1.0f, std::abs(expected[i]))) return false;
                }
                std::vector<float> input(count + 2, 0.0f);
                for (std::size_t i = 0; i < count; ++i) input[i] = std::sin(i * 0.2f);
                std::vector<float> power;
                double pc = 0.0;
                ImageProcessing::getPower(nx, ny, input, power, 0, pc);
                if (power.size() != count || !std::isfinite(pc)) return false;
            }
        }
        return true;
    }

    // ==========================================
    // Function: Verify reuse of one source FFT for SNR and corrected power
    // Method: Compare both diagnostics and all noise/smoothing modes against
    //         the original two-source-transform sequence, including in-place output.
    // ==========================================
    bool testSharedSourceTransform() {
        constexpr int n = 8;
        std::vector<float> source(n * n);
        std::vector<float> noise(n * n);
        for (int i = 0; i < n * n; ++i) {
            source[i] = 0.3f * std::sin(0.7f * i) + 0.1f * i;
            noise[i] = 0.2f * std::cos(0.3f * i);
        }
        std::vector<float> raw;
        double pc = 0.0;
        ImageProcessing::getPower(n, n, source, raw, 0, pc);
        auto snr_power = raw;
        ImageProcessing::smoothImage55HoleLn(n, n, snr_power);
        std::vector<float> old_snr_power;
        double old_pc = 0.0;
        ImageProcessing::getPower(n, n, source, old_snr_power, 2, old_pc);
        if (pc != old_pc || !vectorsNear(snr_power, old_snr_power, 2.0e-7, "shared SNR")) return false;
        for (int type : {1, 2, 3}) {
            std::vector<float> noise_power;
            if (!ImageProcessing::prepareNoisePower(n, noise, type, noise_power)) return false;
            for (int mode : {0, 1, 2, 3}) {
                std::vector<float> expected;
                if (!ImageProcessing::buildCorrectedPower(
                        n, n, source, noise_power, mode, expected, old_pc)) return false;
                std::vector<float> actual;
                if (!ImageProcessing::correctPower(n, raw, noise_power, mode, actual)
                    || !vectorsNear(actual, expected, 2.0e-7, "shared raw power")) return false;
                actual = raw;
                if (!ImageProcessing::correctPower(n, actual, noise_power, mode, actual)
                    || !vectorsNear(actual, expected, 2.0e-7, "in-place raw power")) return false;
            }
        }
        std::vector<float> rejected;
        return !ImageProcessing::correctPower(n, raw, noise, -1, rejected)
            && !ImageProcessing::correctPower(n + 1, raw, noise, 0, rejected);
    }

}

// ==========================================
// Function: Run downstream corrected-power regression tests
// Method: Validate signed log safety, positive-only compatibility, raw source FFT behavior, exact
//         subtract-smooth-edge ordering, all galaxy modes, and final star regularization.
// ==========================================
int main() {
    if (!testSignedLogSmoothing()) {
        std::cerr << "signed-log smoothing tests failed\n";
        return 1;
    }
    if (!testCorrectedPowerOrder()) {
        std::cerr << "corrected-power order tests failed\n";
        return 1;
    }
    if (!testNoiseProductModeEquivalence()) {
        std::cerr << "noise-product mode equivalence tests failed\n";
        return 1;
    }
    if (!testCachedTransforms() || !testSharedSourceTransform()) {
        std::cerr << "cached/shared FFT regression failed\n";
        return 1;
    }
    std::cout << "Power processing tests passed\n";
    return 0;
}
