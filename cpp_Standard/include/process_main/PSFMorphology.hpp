#ifndef PSF_MORPHOLOGY_HPP
#define PSF_MORPHOLOGY_HPP

#include <array>
#include <vector>

namespace PSFModel {
namespace Internal {

// ==========================================
// Structure: View one provisional Type 4 candidate on its native CCD
// Method: Borrow the central Fourier window already normalized by full stamp power.
// ==========================================
struct MorphologyCandidate {
    double x, y, e1, e2;
    const std::vector<float>* chi_window;
    double full_power = 0.0;
    double core_area = 0.0;
};

// ==========================================
// Structure: Report one CCD's spatial morphology checks in candidate order
// Method: Each array holds local ellipticity, field ellipticity, local power and
//         field power residuals or cuts in that order. NaN denotes unavailable.
// ==========================================
struct MorphologyResult {
    std::vector<std::array<double, 4>> scores;
    std::array<double, 4> cuts;
    std::vector<bool> rejected;
    const char* status;
    std::vector<std::array<double, 2>> size_ratios;
    std::vector<bool> extended;
    std::vector<std::array<double, 2>> moment_ratios;
    std::vector<std::array<double, 2>> moment_delta_e;
    std::vector<bool> compact_outlier;
};

// ==========================================
// Function: Assign reliability to the final Type 4 stars
// Method: Bound the dynamic range and keep the effective sample size
//         above the local minimum. An empty vector requests equal weights.
// ==========================================
std::vector<double> type4FitWeights(const std::vector<double>& snr);

// ==========================================
// Function: Recheck Type 4 candidates rejected by the bad-pair fraction
// Method: Keep a fixed peer set. If the global fraction cut leaves no majority,
//         use only a well-supported CCD consensus and exclude self comparisons.
//         Missing finite pair denominators must be marked with a NaN fraction.
// ==========================================
std::size_t recoverType4Peers(const std::vector<MorphologyCandidate>& candidates,
                             double pair_cut, std::vector<bool>& selected,
                             const std::vector<double>& fractions);

// ==========================================
// Function: Confirm local Type 4 shape outliers against held-out CCD tiles
// Method: Freeze the input population and require local and field evidence on
//         the same feature before rejecting a star. All cuts are CCD-specific.
// ==========================================
MorphologyResult checkType4Morphology(
    const std::vector<MorphologyCandidate>& candidates,
    double ccd_width, double ccd_height);

} // namespace Internal
} // namespace PSFModel

#endif
