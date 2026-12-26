#include "LensingConfig.hpp"
#include "process_main/PSFMorphology.hpp"
#include "process_main/PSFStarSelection.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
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
// ==========================================
// Function: Check robust Type 4 minChi calibration
// Method: Include ties, a separated upper tail, invalid distances and a
//         permutation. Require the old estimator for small or flat samples.
// ==========================================
void testNearestCut() {
    std::vector<double> sample;
    for (int i = 0; i < 90; ++i) sample.push_back(0.001 + 0.0001*(i/2));
    sample.insert(sample.end(), 10, 100.);
    sample.push_back(std::numeric_limits<double>::infinity());
    sample.push_back(std::numeric_limits<double>::quiet_NaN());
    sample.push_back(-1.);
    const double cut = type4MinChiCut(sample, 3.);
    require(cut > 0.0054 && cut < 0.01, "upper tail distorted the nearest-distance cut");
    std::reverse(sample.begin(), sample.end());
    require(cut == type4MinChiCut(sample, 3.), "minChi cut depends on input order");
    sample.resize(29);
    require(!std::isfinite(type4MinChiCut(sample, 3.)), "uncalibrated small-sample minChi cut");
    require(!std::isfinite(type4MinChiCut(std::vector<double>(50,0.005), 3.)),
            "zero lower width must request a fallback");
}

// ==========================================
// Function: Separate extended sources from stars on small and large CCDs
// Method: Hold the normalized shape fixed. Change one or both independent
//         size indicators and require local and out-of-tile corroboration.
// ==========================================
void testSizeAndRecovery() {
    const auto n = getPSFChiWindow(LensingConfig::ns).pixelCount();
    std::vector<float> p(n, 1.0f/n), mismatch(p);
    mismatch[0] += 0.04f;
    std::vector<MorphologyCandidate> stars;
    for (int i = 0; i < 16; ++i) {
        stars.push_back({(i%4+0.5)*width/4., (i/4+0.5)*height/4., 0.15, -0.10, &p, 100., 90.});
    }
    stars[0].full_power = 55.;
    stars[1].core_area = 50.;
    stars[2].full_power = 55.;
    stars[2].core_area = 50.;
    auto scores = checkType4Morphology(stars,width,height);
    require(scores.extended[2] && scores.rejected[2] &&
            std::count(scores.rejected.begin(),scores.rejected.end(),true) == 1,
            "joint size veto or sparse-chip support");
    std::vector<bool> selected(16,true);
    std::vector<double> fractions(16,0.25);
    std::fill_n(selected.begin(),4,false);
    require(recoverType4Peers(stars,0.01,selected,fractions) == 1 && selected[3] && !selected[2],
            "recover only an independently supported fraction reject");
    std::fill_n(selected.begin(),5,false);
    require(recoverType4Peers(stars,0.01,selected,fractions) == 0, "eleven peers cannot seed recovery");
    std::fill_n(selected.begin(),5,true);
    selected[4] = selected[5] = false;
    stars[4].chi_window = &mismatch;
    stars[5].e2 += 0.2;
    require(recoverType4Peers(stars,0.01,selected,fractions) == 0, "power or ellipticity mismatch");
    for (auto& star : stars) {
        star.x *= 0.2;
        star.y *= 0.2;
    }
    scores = checkType4Morphology(stars,width,height);
    require(!scores.rejected[2], "one tile cannot establish a field size reference");
}

// ==========================================
// Function: Distinguish a compact asymmetric interloper from ordinary seeing
// Method: Keep area, power and the old shape inputs fixed. Change only the
//         continuous spectrum about the true DC pixel in the shifted window.
// ==========================================
void testWeightedMoments() {
    const auto window = getPSFChiWindow(LensingConfig::ns);
    std::vector<std::vector<float>> powers(36);
    std::vector<MorphologyCandidate> stars;
    for (int i = 0; i < 36; ++i) {
        const double a = i == 0 || i == 2 ? 0.045 : i == 1 ? 0.032 : 0.025;
        const double b = i == 1 ? 0.032 : i == 2 ? 0.010 : 0.025;
        for (int y = window.first; y <= window.last; ++y) {
            for (int x = window.first; x <= window.last; ++x) {
                const int u = x - LensingConfig::ns / 2, v = y - LensingConfig::ns / 2;
                powers[i].push_back(static_cast<float>((i == 3 ? 1.3 : 1.0)
                                  * std::exp(-a * u * u - b * v * v)));
            }
        }
        stars.push_back({(i%6+0.5)*width/6., (i/6+0.5)*height/6., 0., 0., &powers[i], 100., 90.});
    }
    auto result = checkType4Morphology(stars, width, height);
    require(result.compact_outlier[0] && result.rejected[0] && !result.extended[0],
            "resolved asymmetric source bypassed moment veto");
    require(result.moment_ratios[1][0] < 0.96 && result.moment_delta_e[1][0] < 1.e-5
            && !result.compact_outlier[1], "isotropic size alone triggered moment veto");
    require(result.moment_delta_e[2][0] > 0.03 && !result.compact_outlier[2],
            "anisotropy alone triggered moment veto");
    require(std::abs(result.moment_ratios[3][0]-1.0) < 1.e-6 && !result.compact_outlier[3],
            "amplitude changed the radial moment");
    for (auto& star : stars) {
        star.x *= 0.2;
        star.y *= 0.2;
    }
    result = checkType4Morphology(stars, width, height);
    require(std::isnan(result.moment_ratios[0][1]) && !result.compact_outlier[0],
            "unsupported field geometry triggered a veto");
}

// ==========================================
// Function: Prevent a handful of incompatible powers from losing an entire CCD
// Method: Two outliers exceed a tight global fraction for every normal object.
//         Require independent support and refuse a split or missing population.
// ==========================================
void testFractionCollapse() {
    const auto n = getPSFChiWindow(LensingConfig::ns).pixelCount();
    std::vector<float> p(n,1.0f/n), bad(p);
    bad[0] += 0.1f;
    std::vector<MorphologyCandidate> stars;
    std::vector<double> fractions;
    for (int i = 0; i < 42; ++i) {
        stars.push_back({i*20.,i*30.,0.11,-0.02,i < 40 ? &p : &bad,100.,90.});
        fractions.push_back((i < 40 ? 2. : 40.)/41.);
    }
    std::vector<bool> selected(42,false);
    fractions[0] = std::numeric_limits<double>::quiet_NaN();
    require(recoverType4Peers(stars,0.01,selected,fractions) == 39 &&
            !selected[0] && !selected[40] && !selected[41],
            "consistent majority should recover without outliers or missing denominators");
    std::fill(selected.begin(),selected.end(),false);
    std::fill_n(fractions.begin(),21,0.5);
    require(recoverType4Peers(stars,0.01,selected,fractions) == 0,
            "ambiguous populations must not seed recovery");
}
} // namespace

// ==========================================
// Function: Run the Type 4 morphology regressions
// Method: Check distance calibration, independent recovery, rejection and sparse support.
// ==========================================
int main() {
    testSpatialSelection();
    testUnsupportedFields();
    testNearestCut();
    testSizeAndRecovery();
    testWeightedMoments();
    testFractionCollapse();
    std::cout << "Type 4 morphology tests passed\n";
}
