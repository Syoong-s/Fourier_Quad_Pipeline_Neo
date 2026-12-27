#include "ProcessRearrConfig.hpp"
#include "process_rearr/CatalogRearranger.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

namespace {
using namespace ProcessRearr;

// ==========================================
// Function: Verify boundary tiles and weighted recursive splits
// Method: Cover wrap, both poles, crossed sort dimensions and the tie rule
//         at a split halfway between two possible cumulative weights.
// ==========================================
bool partitions() {
    std::string error;
    const int width = ProcessRearrConfig::RA_BIN_COUNT;
    const int end = static_cast<int>(ProcessRearrConfig::SKY_TILE_COUNT);
    std::size_t tile = 0;
    if (!skyTileIndex(360.0, -90.0, tile, error) || tile != 0
        || !skyTileIndex(-0.01, 90.0, tile, error) || tile != static_cast<std::size_t>(end - 1)
        || !skyTileIndex(std::numeric_limits<double>::max(), 90.0, tile, error)
        || tile != static_cast<std::size_t>(end - 1)
        || skyTileIndex(0, std::numeric_limits<double>::infinity(), tile, error)) return false;
    const auto target = ProcessRearrConfig::TARGET_SUBCAT_ROWS;
    if (partitionCount(0) != 1 || partitionCount(target) != 1 || partitionCount(target + 1) != 2)
        return false;

    std::vector<int> result;
    const std::vector<int> ids{0, 1, width, width + 1, 2 * width, 2 * width + 1, 3 * width, 3 * width + 1};
    return buildTilePartitions(ids, std::vector<std::uint64_t>(ids.size(), 1), 4, result, error)
        && result == std::vector<int>({1, 2, 1, 2, 3, 4, 3, 4})
        && buildTilePartitions({63, 64, end - 1}, {1, 4, 1}, 2, result, error)
        && result == std::vector<int>({1, 1, 2})
        && buildTilePartitions({0}, {17}, 5, result, error) && result == std::vector<int>({1})
        && buildTilePartitions({}, {}, 1, result, error) && result.empty()
        && !buildTilePartitions({1}, {1}, 0, result, error)
        && !buildTilePartitions({1, 1}, {2, 3}, 2, result, error)
        && !buildTilePartitions({end}, {1}, 1, result, error)
        && !buildTilePartitions({1}, {0}, 1, result, error)
        && !buildTilePartitions({4}, {}, 2, result, error);
}

// ==========================================
// Function: Check paged input and contiguous received values
// Method: Sort repeated positions against independent keys across two page
//         boundaries. Release consumed pages and check the remaining tail.
// ==========================================
bool rows() {
    constexpr auto page = CatalogRows::pageRows;
    constexpr auto n = 2 * page + 3;
    CatalogRows local(3), received(3);
    double* packed = received.prepareReceive(n);
    std::vector<std::uint64_t> exposure, line;
    std::vector<std::size_t> expected(n);
    std::iota(expected.begin(), expected.end(), 0);
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<double> entry{double(i % 9), double(i % 7), double(i)};
        local.append(entry);
        std::copy(entry.begin(), entry.end(), packed + 3 * i);
        exposure.push_back(i % 5);
        line.push_back(i % 17);
    }
    auto key = [](std::size_t i) { return std::make_tuple(i % 7, i % 9, i % 5, i % 17, i); };
    std::sort(expected.begin(), expected.end(), [&](auto a, auto b) { return key(a) < key(b); });
    for (const auto* input : {&local, &received}) {
        if (input->size() != n || input->columns() != 3) return false;
        std::vector<std::size_t> order(n);
        std::iota(order.rbegin(), order.rend(), 0);
        sortRowIndices(*input, 0, 1, exposure, line, order);
        if (order != expected) return false;
        for (auto i : order) if ((*input)[i][2] != static_cast<double>(i)) return false;
    }
    local.releaseBefore(page - 1);
    if (local[page - 1][2] != page - 1) return false;
    local.releaseBefore(page + 1);
    if (local[page + 1][2] != page + 1) return false;
    local.releaseBefore(n - 1);
    if (local[n - 1][2] != n - 1) return false;
    local.releaseBefore(n);
    return received.prepareReceive(0) == nullptr && received.size() == 0;
}
}  // namespace

// ==========================================
// Function: Exercise rearrangement independently of the MPI launcher
// Method: Require both spatial assignments and source ordering to agree.
// ==========================================
int main() {
    if (!partitions() || !rows()) {
        std::cerr << "Spatial partition or row storage mismatch\n";
        return 1;
    }
    std::cout << "Spatial partition and catalog row tests passed\n";
    return 0;
}
