#ifndef POFK_INFERENCE_HPP
#define POFK_INFERENCE_HPP

#include <array>
#include <limits>

namespace pofk {

struct Estimate {
    bool valid = false;
    double flux = std::numeric_limits<double>::quiet_NaN();
    double error = std::numeric_limits<double>::quiet_NaN();
    double lo68 = std::numeric_limits<double>::quiet_NaN();
    double hi68 = std::numeric_limits<double>::quiet_NaN();
};

// ==========================================
// Function: Estimate signed total flux for the production sky plus Poisson noise model.
// Method: Supply six ordered readings divided by the CCD noise unit and the row-major
//         lower triangular covariance divided by that unit squared. Multiply all four
//         outputs by the noise unit to restore the calibrated flux units.
// ==========================================
Estimate infer(const std::array<double, 6>& readings,
               const std::array<double, 21>& covariance);

} // namespace pofk

#endif
