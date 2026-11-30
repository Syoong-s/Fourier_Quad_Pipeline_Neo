#include "general/NumericalRecipes.hpp"
#include "process_main/PreProcess.hpp"

#include <algorithm>
#include <iostream>
#include <vector>

int main() {
    constexpr int width = 100;
    constexpr int height = 100;
    constexpr float bins[] = {0.1f, 0.4f, 0.7f, 1.0f, 2.0f};
    std::vector<float> diffX(width * height), diffY(width * height);
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            diffX[y * width + x] = bins[x % 5];
            diffY[y * width + x] = bins[y % 5];
        }
    }
    // Every background 5x5 window has equal bin counts. Constant patches
    // produce outliers in just one difference direction each.
    for (int y = 27; y <= 37; ++y) {
        std::fill_n(diffX.begin() + y * width + 27, 11, 0.1f);
        std::fill_n(diffY.begin() + y * width + 57, 11, 0.1f);
    }
    for (int y = 60; y <= 70; ++y) {
        std::fill_n(diffX.begin() + y * width + 13, 12, 0.1f);
        std::fill_n(diffY.begin() + y * width + 29, 12, 0.1f);
    }
    const auto index = [](int x, int y) { return y * width + x; };
    std::vector<int> weight(width * height, 0);

    weight[index(29, 29)] = 2;  // The first X outlier touches the source diagonally.
    weight[index(30, 30)] = 1;
    weight[index(29, 30)] = 1;
    weight[index(60, 30)] = 2;  // The Y component extends one pixel beyond the rim.
    weight[index(61, 31)] = 1;
    weight[index(62, 32)] = 1;
    weight[index(35, 35)] = 1;  // Isolated entropy outlier away from either source.
    weight[index(75, 50)] = 1;  // Ordinary background outside both patches.
    weight[index(25, 65)] = 2;
    weight[index(26, 65)] = 1;  // X outlier on the rim connects to a Y outlier beyond it.
    weight[index(27, 66)] = 1;

    auto expected = weight;
    expected[index(61, 31)] = 0;
    expected[index(62, 32)] = 0;
    expected[index(35, 35)] = 0;
    expected[index(26, 65)] = 0;
    expected[index(27, 66)] = 0;
    NumericalRecipes::seedRandom(123);
    PreProcess::detectArtificialStripes(width, height, weight, diffX, diffY,
                                       1.0f, 1.0f, 0.0f, 0.0f);
    if (weight != expected) {
        std::cerr << "Entropy masks must preserve confined source rims and reject extended outliers\n";
        return 1;
    }
    return 0;
}
