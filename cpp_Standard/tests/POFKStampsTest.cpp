#include "process_main/POFKStamps.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iostream>

namespace {

// ==========================================
// Function: Verify the new outer ring, its absolute coordinates and the fixed crop
// Method: Check a full ring and a ring clipped by the CCD left edge. An even
// checkerboard's dot products with every plane column vanish on both shapes.
// ==========================================
bool checkPhotometryStamp(int centerX) {
    constexpr int chip = 176, ns = LensingConfig::ns;
    constexpr int nl = 112, border = 8;
    constexpr int centerY = chip / 2;
    const int left = centerX - nl / 2, top = centerY - nl / 2;
    const POFKStamps::Target target{17, centerX + 1.2, centerY + 1.1, 1.0};
    std::vector<float> image(chip * chip, 0);
    std::vector<int> weight(chip * chip, 1);
    Eigen::Matrix3d gram = Eigen::Matrix3d::Zero();
    std::vector<int> sky;
    for (int y = 0; y < nl; ++y) {
        for (int x = std::max(0, -left); x < nl; ++x) {
            const bool ring = x < border || y < border || x >= nl - border || y >= nl - border;
            const int idx = (top + y) * chip + left + x;
            const Eigen::Vector3d basis(1.0, x + 1.0, y + 1.0);
            image[idx] = static_cast<float>(100.0 + 0.25 * basis[1] - 0.125 * basis[2]);
            if (ring) {
                image[idx] += (x + y) % 2 ? -1.f : 1.f;
                gram += basis * basis.transpose();
                sky.push_back(idx);
            } else if (x < (nl - ns)/2 || x >= (nl + ns)/2 ||
                       y < (nl - ns)/2 || y >= (nl + ns)/2) {
                // Diffuse light between the 64-pixel stamp and the 96-pixel
                // inner square is excluded from the ring.
                image[idx] += 0.75f;
            }
        }
    }
    const int peak = (centerY + 3) * chip + centerX + 2;
    image[peak] += 70.0f;
    weight[(centerY - 18) * chip + centerX - 20] = 0;
    std::vector<float> first(ns * ns), repeat(ns * ns);
    ImageProcessing::StampPlane plane;
    int nfill = 0;
    if (!POFKStamps::makeStamp(chip, chip, image, weight, target, first, plane, nfill)
        || nfill == 0 || first[(ns / 2 + 3) * ns + ns / 2 + 2] != 70.0f) return false;
    if (first[(ns / 2 - 18) * ns + ns / 2 - 20] != POFKStamps::maskedPixelValue
        || std::count(first.begin(), first.end(), POFKStamps::maskedPixelValue) != nfill)
        return false;
    if (std::abs(plane.coefficients[0] - 100) > 1e-10
        || std::abs(plane.coefficients[1] - 0.25) > 1e-12
        || std::abs(plane.coefficients[2] + 0.125) > 1e-12) return false;

    const double samples = static_cast<double>(sky.size());
    const Eigen::Matrix3d covariance = gram.inverse() * (samples / (samples - 3));
    int k = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            if (std::abs(covariance(i, j) - plane.covariance[k++]) > 1e-14) return false;
        }
    }
    int next_fill = 0;
    if (!POFKStamps::makeStamp(chip, chip, image, weight, target, repeat, plane, next_fill)
        || repeat != first || next_fill != nfill) return false;
    weight[peak + 1] = 0;
    if (POFKStamps::makeStamp(chip, chip, image, weight, target, repeat, plane, next_fill))
        return false;
    weight[peak + 1] = 1;
    // More than 30% of the nominal 3,328 sky pixels is required, including at chip edges.
    for (std::size_t i = 999; i < sky.size(); ++i) weight[sky[i]] = 0;
    if (!POFKStamps::makeStamp(chip, chip, image, weight, target, repeat, plane, next_fill))
        return false;
    weight[sky[998]] = 0;
    return !POFKStamps::makeStamp(chip, chip, image, weight, target, repeat, plane, next_fill);
}
}

// ==========================================
// Function: Run the Stage 3 real-space photometry regression
// Method: Fail when geometry, fixed-center data, covariance, or source protection changes.
// ==========================================
int main() {
    if (!checkPhotometryStamp(88) || !checkPhotometryStamp(52)) {
        std::cerr << "POFK photometry stamp regression failed\n";
        return 1;
    }
    return 0;
}
