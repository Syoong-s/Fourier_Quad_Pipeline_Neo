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
};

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
