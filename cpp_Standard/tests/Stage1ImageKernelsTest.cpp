#include "process_main/ImageProcessing.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

// ==========================================
// Function: Compare image results including floating-point representations
// Method: Check every pixel bit, preserving signed zero and non-finite outputs.
// ==========================================
void requireSame(const std::vector<float>& expected, const std::vector<float>& actual,
                 const std::string& context) {
    if (expected.size() != actual.size()
        || (!expected.empty() && std::memcmp(expected.data(), actual.data(),
                                             expected.size() * sizeof(float)) != 0)) {
        throw std::runtime_error("Stage-1 image kernel changed a pixel representation in " + context);
    }
}

// ==========================================
// Function: Retain the original local-entropy calculation as a reference
// Method: Rebuild the periodic histogram independently at every image pixel.
// ==========================================
void referenceEntropy(int nx, int ny, const std::vector<float>& image,
                      double sig, double med, int r, std::vector<float>& entropy) {
    entropy.assign(nx * ny, 0.0f);
    std::array<double, 5> a = {0.25 * sig, 0.52 * sig, 0.85 * sig, 1.28 * sig, 100.0 * sig};

    auto wrap = [](int val, int limit) {
        int res = val % limit;
        return res < 0 ? res + limit : res;
    };

    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            std::array<double, 5> p = {0.0, 0.0, 0.0, 0.0, 0.0};

            for (int ii = i - r; ii <= i + r; ++ii) {
                int ix = wrap(ii, nx);
                for (int jj = j - r; jj <= j + r; ++jj) {
                    int iy = wrap(jj, ny);
                    double val = std::abs(image[iy * nx + ix] - med);
                    int k = 0;
                    while (k < 4 && val > a[k]) {
                        k++;
                    }
                    p[k] += 1.0;
                }
            }

            double ent = 0.0;
            for (int k = 0; k < 5; ++k) {
                if (p[k] > 0.0) {
                    ent += p[k] * std::log(p[k]);
                }
            }
            entropy[j * nx + i] = static_cast<float>(ent);
        }
    }
}

// ==========================================
// Function: Retain the original ordinary smoothing image traversal
// Method: Evaluate complete patches and scatter the original boundary outputs.
// ==========================================
void referenceSmoothImage55(int nx, int ny, std::vector<float>& map, int ord) {
    std::vector<float> temp(nx * ny, 0.0f);
    std::vector<float> f(25);

    for (int i = 2; i < nx - 2; ++i) {
        for (int j = 2; j < ny - 2; ++j) {
            for (int u = 0; u < 5; ++u) {
                for (int v = 0; v < 5; ++v) {
                    f[u * 5 + v] = map[(j + v - 2) * nx + (i + u - 2)];
                }
            }

            if (ord == 1) {
                ImageProcessing::smoothGrid55(f);
            } else {
                ImageProcessing::smoothGrid55_3rd_order(f);
            }

            temp[j * nx + i] = f[2 * 5 + 2];
            if (i == 2) {
                temp[j * nx + 0] = f[0 * 5 + 2];
                temp[j * nx + 1] = f[1 * 5 + 2];
            }
            if (i == nx - 3) {
                temp[j * nx + (nx - 1)] = f[4 * 5 + 2];
                temp[j * nx + (nx - 2)] = f[3 * 5 + 2];
            }
            if (j == 2) {
                temp[0 * nx + i] = f[2 * 5 + 0];
                temp[1 * nx + i] = f[2 * 5 + 1];
            }
            if (j == ny - 3) {
                temp[(ny - 1) * nx + i] = f[2 * 5 + 4];
                temp[(ny - 2) * nx + i] = f[2 * 5 + 3];
            }
            if (i == 2 && j == 2) {
                temp[0 * nx + 0] = f[0 * 5 + 0];
                temp[1 * nx + 0] = f[0 * 5 + 1];
                temp[0 * nx + 1] = f[1 * 5 + 0];
                temp[1 * nx + 1] = f[1 * 5 + 1];
            }
            if (i == 2 && j == ny - 3) {
                temp[(ny - 1) * nx + 0] = f[0 * 5 + 4];
                temp[(ny - 2) * nx + 0] = f[0 * 5 + 3];
                temp[(ny - 1) * nx + 1] = f[1 * 5 + 4];
                temp[(ny - 2) * nx + 1] = f[1 * 5 + 3];
            }
            if (i == nx - 3 && j == 2) {
                temp[0 * nx + (nx - 1)] = f[4 * 5 + 0];
                temp[0 * nx + (nx - 2)] = f[3 * 5 + 0];
                temp[1 * nx + (nx - 1)] = f[4 * 5 + 1];
                temp[1 * nx + (nx - 2)] = f[3 * 5 + 1];
            }
            if (i == nx - 3 && j == ny - 3) {
                temp[(ny - 1) * nx + (nx - 1)] = f[4 * 5 + 4];
                temp[(ny - 1) * nx + (nx - 2)] = f[3 * 5 + 4];
                temp[(ny - 2) * nx + (nx - 1)] = f[4 * 5 + 3];
                temp[(ny - 2) * nx + (nx - 2)] = f[3 * 5 + 3];
            }
        }
    }

    map = std::move(temp);
}

// ==========================================
// Function: Build deterministic image samples for kernel regressions
// Method: Include ordinary structure, bin boundaries, signed zero, and extremes.
// ==========================================
std::vector<float> makeImage(int nx, int ny, int kind) {
    std::vector<float> image(static_cast<std::size_t>(nx) * ny);
    const std::array<float, 12> boundaries = {
        0.0f, -0.0f, 0.25f, std::nextafter(0.25f, 1.0f),
        0.52f, std::nextafter(0.52f, 1.0f), 0.85f,
        std::nextafter(0.85f, 1.0f), 1.28f, std::nextafter(1.28f, 2.0f),
        -2.0f, 100.0f};
    for (std::size_t index = 0; index < image.size(); ++index) {
        image[index] = static_cast<float>(
            2.0 * std::sin(0.37 * index) + std::cos(0.11 * index));
        if (kind == 1) image[index] = boundaries[index % boundaries.size()];
        if (kind == 2) image[index] = (index % 2 == 0) ? 0.0f : -0.0f;
    }
    if (kind == 3 && !image.empty()) {
        image[0] = std::numeric_limits<float>::quiet_NaN();
        if (image.size() > 1) image[1] = std::numeric_limits<float>::infinity();
        if (image.size() > 2) image[2] = -std::numeric_limits<float>::infinity();
    }
    if (kind == 4) {
        for (std::size_t index = 0; index < image.size(); ++index) {
            image[index] = index % 2 == 0
                ? std::numeric_limits<float>::max()
                : -std::numeric_limits<float>::max();
        }
    }
    return image;
}

// ==========================================
// Function: Verify rolling entropy against the original definition
// Method: Exercise empty and tiny images, repeated periodic samples, radii,
//         exact threshold crossings, and finite/non-finite scale parameters.
// ==========================================
void testEntropy() {
    const std::array<std::pair<int, int>, 7> shapes = {
        std::pair<int, int>{0, 0}, {1, 1}, {2, 3}, {5, 7}, {7, 5}, {9, 11}, {63, 65}};
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::array<std::pair<double, double>, 7> scales = {
        std::pair<double, double>{1.0, 0.13}, {1.0, 0.0}, {0.0, 0.0},
        {-1.0, 0.13}, {infinity, 0.0}, {1.0, infinity}, {nan, nan}};
    for (const auto& shape : shapes) {
        for (int kind = 0; kind < 5; ++kind) {
            const std::vector<float> image = makeImage(shape.first, shape.second, kind);
            for (int radius : {-1, 0, 1, 2, 4, 10}) {
                for (const auto& scale : scales) {
                    std::vector<float> expected;
                    std::vector<float> actual;
                    referenceEntropy(shape.first, shape.second, image,
                                     scale.first, scale.second, radius, expected);
                    ImageProcessing::getEntropy(shape.first, shape.second, image,
                                                scale.first, scale.second, radius, actual);
                    requireSame(expected, actual, "entropy shape=" + std::to_string(shape.first)
                        + "x" + std::to_string(shape.second) + " kind=" + std::to_string(kind)
                        + " radius=" + std::to_string(radius) + " sigma=" + std::to_string(scale.first)
                        + " median=" + std::to_string(scale.second));
                }
            }
        }
    }
}

// ==========================================
// Function: Verify complete ordinary 5x5 smoothed images
// Method: Compare both fit orders, interior-only evaluation, all borders and
//         corners, small rectangles, and exceptional floating-point samples.
// ==========================================
void testSmoothing() {
    const std::array<std::pair<int, int>, 16> shapes = {
        std::pair<int, int>{0, 0}, {1, 1}, {2, 3}, {4, 9}, {5, 5}, {5, 7},
        {7, 5}, {6, 6}, {7, 9}, {9, 7}, {63, 65}, {37, 9}, {38, 7}, {39, 11},
        {70, 9}, {2051, 15}};
    for (const auto& shape : shapes) {
        for (int kind = 0; kind < 5; ++kind) {
            for (int order : {1, 2, -1}) {
                std::vector<float> expected = makeImage(shape.first, shape.second, kind);
                std::vector<float> actual = expected;
                std::vector<float> separate;
                ImageProcessing::smoothImage55(shape.first, shape.second, actual, order, separate);
                referenceSmoothImage55(shape.first, shape.second, expected, order);
                requireSame(expected, separate, "separate output");
                ImageProcessing::smoothImage55(shape.first, shape.second, actual, order);
                requireSame(expected, actual, "smoothing shape=" + std::to_string(shape.first)
                    + "x" + std::to_string(shape.second) + " kind=" + std::to_string(kind)
                    + " order=" + std::to_string(order));
            }
        }
    }
}

}  // namespace

// ==========================================
// Function: Run Stage-1 image-kernel equivalence regressions
// Method: Reject any entropy or ordinary smoothing representation difference.
// ==========================================
int main() {
    testEntropy();
    testSmoothing();
    std::cout << "Stage-1 entropy and ordinary smoothing are bit-identical\n";
    return EXIT_SUCCESS;
}
