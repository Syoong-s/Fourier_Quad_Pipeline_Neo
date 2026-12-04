#include "LensingConfig.hpp"
#include "process_main/PSFMorphology.hpp"
#include "process_main/PSFStarSelection.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
using namespace PSFModel::Internal;
constexpr int width = 1600, height = 3000;

// ==========================================
// Function: Assert one observable selection invariant
// Method: Identify the failed scientific check before exiting the fixture.
// ==========================================
void require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "Type 4 morphology test failed: " << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// ==========================================
// Function: Exercise independent anomalies in a smooth, anisotropic field
// Method: Freeze a regular CCD sample, perturb one orientation and one power
//         spectrum, then repeat the selection in reversed catalogue order.
// ==========================================
void testSpatialSelection() {
    constexpr int side = 9;
    const auto window = getPSFChiWindow(LensingConfig::ns);
    std::vector<std::vector<float>> powers(side * side, std::vector<float>(window.pixelCount()));
    std::vector<MorphologyCandidate> stars;
    for (int i = 0; i < side * side; ++i) {
        const double x = (i % side + 0.5 + 0.18 * std::sin(i * 1.5)) * width / side;
        const double y = (i / side + 0.5 + 0.19 * std::cos(i * 2.3)) * height / side;
        const double e1 = 0.13 + 0.05 * x / width + 0.002 * std::sin(i * 0.7);
        const double e2 = 0.04 - 0.06 * y / height + 0.003 * std::cos(i * 1.3);
        for (int j = 0; j < window.pixelCount(); ++j) {
            const double phase = 0.22 * (j % window.side()) + 0.15 * (j / window.side());
            powers[i][j] = static_cast<float>((1.0 + 0.3 * std::sin(phase)
                + 0.025 * x / width * std::cos(phase)
                + 0.002 * std::cos(i * 0.71 + phase)) / window.pixelCount());
        }
        stars.push_back({x, y, e1, e2, &powers[i]});
    }

    const auto baseline = checkType4Morphology(stars, width, height);
    require(std::none_of(baseline.rejected.begin(), baseline.rejected.end(), [](bool r) { return r; }),
            "a spatially coherent, elliptical population should survive");

    // A patch can be internally coherent while disagreeing with the rest of the CCD.
    auto patch = stars;
    for (int i = 0; i < side * side; ++i) {
        if (i % side < 3 && i / side < 3) {
            patch[i].e1 *= -1;
            patch[i].e2 *= -1;
        }
    }
    const auto patch_result = checkType4Morphology(patch, width, height);
    bool saw_unconfirmed_excess = false;
    for (size_t i = 0; i < patch.size(); ++i) {
        const auto& score = patch_result.scores[i];
        const auto& cut = patch_result.cuts;
        if (score[0] <= cut[0] && score[1] > cut[1] && score[2] <= cut[2]) {
            require(!patch_result.rejected[i], "one discrepant spatial scale may only flag a source");
            saw_unconfirmed_excess = true;
        }
    }
    require(saw_unconfirmed_excess, "the coherent patch should exercise a field-only outlier");

    constexpr int rotated = 20, extended = 60;
    stars[rotated].e1 *= -1;
    stars[rotated].e2 *= -1;
    for (int j = 0; j < window.pixelCount(); ++j) {
        powers[extended][j] *= 1.0f + 0.5f * std::cos(0.3 * (j % window.side()));
    }
    const auto result = checkType4Morphology(stars, width, height);
    require(std::all_of(result.cuts.begin(), result.cuts.end(), [](double c) { return std::isfinite(c); }),
            "both spatial scales should be calibrated for both features");
    require(result.scores[rotated][0] > result.cuts[0] && result.scores[rotated][1] > result.cuts[1],
            "local and held-out ellipticities should detect a rotated source");
    require(result.scores[extended][2] > result.cuts[2] && result.scores[extended][3] > result.cuts[3],
            "a power-spectrum outlier with unchanged ellipticity should be detected");
    require(result.rejected[rotated] && result.rejected[extended] &&
                std::count(result.rejected.begin(), result.rejected.end(), true) == 2,
            "only the two changed sources should be removed");
    std::reverse(stars.begin(), stars.end());
    const auto reversed = checkType4Morphology(stars, width, height);
    require(std::equal(result.rejected.begin(), result.rejected.end(), reversed.rejected.rbegin()),
            "the retained population must be independent of catalogue order");
}

// ==========================================
// Function: Verify conservative behavior on underconstrained CCDs
// Method: Exercise insufficient neighbors, one occupied tile, rank-deficient
//         positions, zero scatter, and missing FITS dimensions.
// ==========================================
void testUnsupportedFields() {
    const auto window = getPSFChiWindow(LensingConfig::ns);
    std::vector<float> power(window.pixelCount(), 1.0f / window.pixelCount());
    std::vector<MorphologyCandidate> stars;
    auto requireRetained = [&](const char* reason, int nx = width) {
        const auto result = checkType4Morphology(stars, nx, height);
        require(result.rejected.size() == stars.size() &&
                    std::count(result.rejected.begin(), result.rejected.end(), true) == 0, reason);
    };
    for (int i = 0; i < 9; ++i) stars.push_back({5.0 + i, 17.0 + i * i, 0.04, 0.08, &power});
    stars.front().e1 = -0.24;
    requireRetained("sparse CCDs must keep the provisional selection");
    for (int i = 9; i < 81; ++i) stars.push_back({5.0 + i, 17.0 + i % 13, 0.04, 0.08, &power});
    requireRetained("one occupied tile cannot supply a held-out prediction");
    for (size_t i = 0; i < stars.size(); ++i) {
        stars[i].x = (i + 0.5) * width / stars.size();
        stars[i].y = stars[i].x * height / width;
        stars[i].e2 += 0.001 * std::sin(i);
    }
    requireRetained("a collinear CCD field cannot constrain a plane");
    for (size_t i = 0; i < stars.size(); ++i) {
        stars[i].x = (i % 9 + 0.5) * width / 9;
        stars[i].y = (i / 9 + 0.5) * height / 9;
        stars[i].e2 = 0.08;
    }
    requireRetained("zero local MAD cannot authorize an outlier cut");
    requireRetained("missing image geometry must keep the provisional selection", 0);
}
} // namespace

// ==========================================
// Function: Run the Type 4 morphology regressions
// Method: Check both successful rejection and insufficient spatial support.
// ==========================================
int main() {
    testSpatialSelection();
    testUnsupportedFields();
    std::cout << "Type 4 morphology tests passed\n";
}
