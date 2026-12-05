#ifndef EMPIRICAL_PSF_HPP
#define EMPIRICAL_PSF_HPP

#include <array>
#include <string>
#include <vector>

namespace EmpiricalPSF {

constexpr int side = 55;
constexpr int terms = 10;

struct Candidate {
    int plane;       // Original 0-based plane in the Stage-3 star-candidate cube.
    double x, y;     // One-based CCD pixel coordinates.
};

struct Fit {
    std::vector<double> coefficients;  // [dy+27,dx+27,term], x contiguous within y.
    std::vector<std::array<double,2>> support;  // FITS positions of usable star planes.
    std::string status;
};

// Fit native pixel-integrated measurements at their moment-determined subpixel offsets.
Fit fit(const std::vector<float>& pixels, int nx, int ny,
        const std::vector<Candidate>& selected);

}  // namespace EmpiricalPSF
#endif
