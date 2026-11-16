#include "../src/process_main/PSFModel.cpp"

#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {

using PSFModel::Internal::ExposurePSFState;
using PSFModel::Internal::MinChiCandidateView;
using PSFModel::Internal::MinChiPairResult;

// ==========================================
// Function: Stop on a failed pair-cache invariant
// Method: Report the affected numerical or traversal contract.
// ==========================================
void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

// ==========================================
// Function: Compare complete floating-point pair samples
// Method: Preserve distance representations and their threshold-sample order.
// ==========================================
void requireSame(const std::vector<float>& expected, const std::vector<float>& actual) {
    require(expected.size() == actual.size(), "pair sample size changed");
    require(expected.empty()
                || std::memcmp(expected.data(), actual.data(),
                               expected.size() * sizeof(float)) == 0,
            "pair sample values or order changed");
}

// ==========================================
// Function: Verify once-per-window minChi validation
// Method: Compare with the original safe pair traversal using empty, non-finite,
//         null, excluded-locus, mixed-shape, and finite signed-flux windows.
// ==========================================
void testMinChiValidation() {
    std::vector<std::vector<float>> windows = {
        {0.3f, 0.4f, 0.3f}, {0.2f, 0.5f, 0.3f}, {},
        {std::numeric_limits<float>::quiet_NaN(), 0.4f, 0.3f},
        {std::numeric_limits<float>::infinity(), 0.4f, 0.3f},
        {-0.3f, -0.4f, -0.3f}, {0.6f, 0.4f}, {0.1f, 0.4f, 0.5f}};
    std::vector<MinChiCandidateView> candidates;
    for (std::size_t index = 0; index < windows.size(); ++index) {
        candidates.push_back({&windows[index], index != 7, index % 2 == 0});
    }
    candidates.push_back({nullptr, true, true});
    MinChiPairResult expected;
    expected.min_chi.assign(candidates.size(), std::numeric_limits<float>::infinity());
    for (std::size_t first = 0; first + 1 < candidates.size(); ++first) {
        if (!candidates[first].in_size_locus || candidates[first].chi_window == nullptr) continue;
        for (std::size_t second = first + 1; second < candidates.size(); ++second) {
            if (!candidates[second].in_size_locus || candidates[second].chi_window == nullptr) continue;
            const float chi = PSFModel::Internal::normalizedChiDistance(
                *candidates[first].chi_window, *candidates[second].chi_window);
            if (!std::isfinite(chi)) continue;
            expected.min_chi[first] = std::min(expected.min_chi[first], chi);
            expected.min_chi[second] = std::min(expected.min_chi[second], chi);
            if (candidates[first].is_reference || candidates[second].is_reference) {
                expected.threshold_pair_chi.push_back(chi);
            }
        }
    }
    const MinChiPairResult actual =
        PSFModel::Internal::computeMinChiAndThresholdPairs(candidates);
    requireSame(expected.min_chi, actual.min_chi);
    requireSame(expected.threshold_pair_chi, actual.threshold_pair_chi);
}

// ==========================================
// Function: Exercise cached Type-4 pair samples and endpoint counters
// Method: Use multiple chips and permuted survivor indices, include invalid
//         distances from finite pixels, and compare cached and fallback paths.
// ==========================================
void testPairCache() {
    ExposurePSFState state(5);
    PSFModel::ActiveIndicesByChip active(5);
    const std::array<int, 5> sizes = {0, 1, 9, 132, 5};
    for (int chip = 0; chip < 5; ++chip) {
        state.chips[chip].stars.resize(sizes[chip]);
        state.chips[chip].selection.resize(sizes[chip]);
        for (int star = 0; star < sizes[chip]; ++star) {
            std::vector<float>& window = state.chips[chip].selection[star].chi_window;
            window.resize(1089);
            for (std::size_t pixel = 0; pixel < window.size(); ++pixel) {
                window[pixel] = static_cast<float>(
                    0.002 + 0.001 * std::sin(0.31 * pixel + 0.17 * star + chip));
            }
            active[chip].push_back(sizes[chip] - 1 - star);
        }
    }
    const float large = std::ldexp(1.0f, 70);
    state.chips[2].selection[0].chi_window = {large, -large, 3.0f, -2.0f};
    state.chips[2].selection[1].chi_window = {large, 0.0f, -large, 1.0f};
    state.chips[2].selection[2].chi_window = {0.0f, 0.0f, 0.0f, 1.0f};
    state.chips[2].selection[3].chi_window = {};
    state.chips[2].selection[4].chi_window = {-1.0f, -1.0f, -1.0f, -1.0f};
    const float maximum = std::numeric_limits<float>::max();
    state.chips[4].selection[0].chi_window = {maximum, -maximum, 1.0f};
    state.chips[4].selection[1].chi_window = {-maximum, maximum, 1.0f};
    state.chips[4].selection[2].chi_window = {0.0f, 0.0f, 1.0f};

    std::vector<float> expected_samples;
    std::vector<bool> expected_validity;
    for (int chip = 0; chip < 5; ++chip) {
        for (std::size_t first = 0; first + 1 < active[chip].size(); ++first) {
            for (std::size_t second = first + 1; second < active[chip].size(); ++second) {
                const float chi = PSFModel::Internal::normalizedChiDistance(
                    state.chips[chip].selection[active[chip][first]].chi_window,
                    state.chips[chip].selection[active[chip][second]].chi_window);
                expected_validity.push_back(std::isfinite(chi));
                if (std::isfinite(chi)) expected_samples.push_back(chi);
            }
        }
    }
    require(!std::isfinite(PSFModel::Internal::normalizedChiDistance(
                state.chips[2].selection[0].chi_window,
                state.chips[2].selection[1].chi_window)),
            "signed-flux test must contain an invalid finite-pixel pair");
    require(!std::isfinite(PSFModel::Internal::normalizedChiDistance(
                state.chips[4].selection[0].chi_window,
                state.chips[4].selection[1].chi_window)),
            "float-overflow test must contain an invalid finite-pixel pair");

    std::vector<bool> validity;
    std::vector<float> samples;
    require(PSFModel::preparePairValidityCache(active, validity), "bitmap allocation failed");
    require(PSFModel::collectAdaptivePairDistances(5, state, active, samples, &validity),
            "pair collection failed");
    require(validity == expected_validity, "pair bitmap traversal changed");
    requireSame(expected_samples, samples);
    std::vector<float> uncached_samples;
    require(PSFModel::collectAdaptivePairDistances(5, state, active, uncached_samples, nullptr),
            "uncached pair collection failed");
    requireSame(expected_samples, uncached_samples);

    for (double cut : {0.0, 0.02, 0.1, 1.0e30}) {
        std::vector<std::vector<std::size_t>> expected_total(5), expected_bad(5);
        std::size_t pair_index = 0;
        std::size_t finite_index = 0;
        for (int chip = 0; chip < 5; ++chip) {
            expected_total[chip].assign(sizes[chip], 0);
            expected_bad[chip].assign(sizes[chip], 0);
            for (std::size_t first = 0; first + 1 < active[chip].size(); ++first) {
                for (std::size_t second = first + 1; second < active[chip].size(); ++second) {
                    if (!expected_validity[pair_index++]) continue;
                    const float chi = expected_samples[finite_index++];
                    const int first_index = active[chip][first];
                    const int second_index = active[chip][second];
                    expected_total[chip][first_index]++;
                    expected_total[chip][second_index]++;
                    if (PSFModel::Internal::isPSFType3BadPair(chi, cut)) {
                        expected_bad[chip][first_index]++;
                        expected_bad[chip][second_index]++;
                    }
                }
            }
        }
        for (bool cached : {false, true}) {
            std::vector<std::vector<std::size_t>> total, bad;
            require(PSFModel::countAdaptivePairs(
                        5, state, active, cut, samples, cached ? &validity : nullptr, total, bad),
                    "pair counting failed");
            require(total == expected_total && bad == expected_bad,
                    "cached or fallback endpoint counts changed");
        }
    }
}

}  // namespace

// ==========================================
// Function: Run PSF validation and distance-cache regression cases
// Method: Compare minChi, finite sample order, bitmap alignment, and pair counts.
// ==========================================
int main() {
    testMinChiValidation();
    testPairCache();
    std::cout << "PSF pair-cache and validation tests passed\n";
    return EXIT_SUCCESS;
}
