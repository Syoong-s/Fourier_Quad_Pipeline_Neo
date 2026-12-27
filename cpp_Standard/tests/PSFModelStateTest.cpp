#include "process_main/PSFModel.hpp"
#include "process_main/PSFModelState.hpp"

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {

// ==========================================
// Function: Stop the PSF-state test when one invariant fails
// Method: Print a focused diagnostic and return a nonzero process status.
// ==========================================
void require(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "PSFModelState test failed: " << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// ==========================================
// Function: Verify one actual candidate count and linear selection-state dimension
// Method: Append all rows, align explicit metadata, and cache bounded window/KNN data.
// ==========================================
void testChipSize(int star_count) {
    PSFModel::Internal::ExposurePSFState state(1);
    auto& chip = state.chips[0];
    chip.stars.reserve(LensingConfig::nstar_max);
    for (int star = 0; star < star_count; ++star) {
        PSFModel::Internal::ChipPSFState::StarRow row{};
        row[0] = star;
        chip.stars.push_back(row);
    }
    chip.selection.resize(static_cast<std::size_t>(star_count));
    for (int star = 0; star < star_count; ++star) {
        chip.selection[star].chi_window.push_back(static_cast<float>(star));
        chip.selection[star].knn.push_back({star, 0.0f});
    }

    require(state.getNStar(0) == star_count,
            "candidate count must follow dynamic storage");
    require(chip.selection.size() == static_cast<std::size_t>(star_count),
            "selection metadata must align one-to-one with candidate rows");
    if (star_count > 0) {
        require(chip.selection.back().chi_window.size() == 1
                    && chip.selection.back().knn.size() == 1
                    && chip.selection.back().bad_pair_fraction == 0.0,
                "last candidate must own bounded caches and reset Type-3 state");
    }
}

// ==========================================
// Function: Run focused Stage-5 dynamic-state regression cases
// Method: Exercise zero, ordinary, boundary, and above-reservation star counts
//         without allocating any candidate-count-squared matrix.
// ==========================================
void testDynamicChipSizes() {
    const int counts[] = {0, 10, 1999, 2000, 2001, 2301};
    for (int count : counts) {
        testChipSize(count);
    }
}

// ==========================================
// Function: Verify failed PRESS refits preserve the cached first fit
// Method: Attempt an invalid transactional commit and compare every original
//         fit field before also checking a valid replacement can be committed.
// ==========================================
void testPressRefitTransaction() {
    PSFModel::Internal::ChipPSFFitState fit;
    fit.valid = true;
    fit.press_removed_any = false;
    fit.initial_star_count = 3;
    fit.star_indices = {1, 2, 3};
    fit.coefficients = {10.0, 20.0};
    fit.leverage = {0.1, 0.2, 0.3};
    require(!fit.tryCommitPressRefit(false, {1, 3}, {30.0, 40.0}, {0.15, 0.25}),
            "failed PRESS refit must not commit");
    require(fit.valid && !fit.press_removed_any && fit.initial_star_count == 3
                && fit.star_indices == std::vector<int>({1, 2, 3})
                && fit.coefficients == std::vector<double>({10.0, 20.0})
                && fit.leverage == std::vector<double>({0.1, 0.2, 0.3}),
            "failed PRESS refit must preserve all first-fit cache fields");
    require(fit.tryCommitPressRefit(true, {1, 3}, {30.0, 40.0}, {0.15, 0.25}),
            "valid PRESS refit must commit");
    require(fit.valid && fit.press_removed_any && fit.initial_star_count == 3
                && fit.star_indices == std::vector<int>({1, 3})
                && fit.coefficients == std::vector<double>({30.0, 40.0})
                && fit.leverage == std::vector<double>({0.15, 0.25}),
            "successful PRESS refit must retain the original first-fit count");
}

// ==========================================
// Function: Check PCA block indexing and cache ownership across detector changes
// Method: Walk two complete configured grids and check a large offset and final release.
// ==========================================
void testPcaGrid() {
    using namespace LensingConfig;
    std::size_t offset = 0;
    for (int chip = 0; chip < 2; ++chip) {
        for (int bx = 0; bx < nblocks; ++bx) {
            for (int by = 0; by < nblocks; ++by) {
                require(PSFModel::getPolyIndex(chip, bx, by, 0, 0) == offset,
                        "each PCA block must begin after its predecessor");
                offset += static_cast<std::size_t>(n_pcs) * npp6th;
                require(PSFModel::getPolyIndex(chip, bx, by, n_pcs - 1, npp6th - 1)
                            == offset - 1,
                        "last mode and coefficient must fit the configured block");
            }
        }
    }
    require(PSFModel::getCompIndex(6000, 0, 0) == std::size_t{6000} * nsns * n_pcs,
            "PCA offset must use address-sized arithmetic");
    require(PSFModel::pcaBlockSuffix(1, 1) == (nblocks > 9 ? "1_1" : "11"),
            "PCA filenames must distinguish multi-digit indices");
    PSFModel::PcaCacheState cache;
    cache.detector_slots = {-1, 0};
    cache.poly_coefs.resize(4);
    cache.components.resize(3);
    cache.mean_psf.resize(2);
    cache.data_loaded = true;
    cache.clear();
    require(!cache.data_loaded && cache.detector_slots.capacity() == 0 && cache.components.capacity() == 0
                && cache.mean_psf.capacity() == 0 && cache.poly_coefs.capacity() == 0,
            "releasing the PCA model must free all detector storage");
}

}  // namespace

// ==========================================
// Function: Run the PSF-state test suite
// Method: Execute all live-size cases and report one success line.
// ==========================================
int main() {
    testDynamicChipSizes();
    testPressRefitTransaction();
    testPcaGrid();
    std::cout << "PSFModelState tests passed\n";
    return EXIT_SUCCESS;
}
