#ifndef PROCESS_MAIN_POFK_STAMPS_HPP
#define PROCESS_MAIN_POFK_STAMPS_HPP

#include "LensingConfig.hpp"
#include "process_main/ImageProcessing.hpp"
#include <random>
#include <string>
#include <vector>

namespace POFKStamps {

constexpr int outerSide = 112;
constexpr int innerSide = 96;

struct Target {
    long long id{};
    double x{}, y{}, sigma{};
};

// Implemented in Stage 3 (SourceExtractor.cpp).
bool makeStamp(int nx, int ny, const std::vector<float>& image, const std::vector<int>& weight,
               const Target& target, std::mt19937& rng, std::vector<float>& stamp,
               ImageProcessing::StampPlane& plane, int& nfill);
void writeChip(const std::string& root, const std::string& prefix, const std::string& science,
               int nx, int ny, const std::vector<float>& image, const std::vector<int>& weight,
               bool invalid = false);

} // namespace POFKStamps
#endif
