#include "FDConfig.hpp"
#include "general/MPIScheduler.hpp"
#include "general/NumericalRecipes.hpp"
#include "process_fd/FDData.hpp"
#include "process_fd/FDMeasurement.hpp"
#include "process_fd/KMeansClusterer.hpp"
#include "process_fd/SignHistogram.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>

namespace {

// ==========================================
// Function: Check the four-bin prefix implementation against direct counts
// Method: Cross and repeat trial boundaries, include signed zeros and exact
//         threshold values, and compare all signed and unsigned bin totals.
// ==========================================
bool histogram() {
    std::mt19937 generator(7435);
    std::uniform_real_distribution<float> draw(-2.f, 2.f);
    std::vector<float> x{0.f, -0.f, 1.f, -1.f, .5f, -.5f, 2.f, -2.f};
    std::vector<float> de(x.size(), 0.f);
    for (int i = 0; i < 507; ++i) {
        x.push_back(draw(generator));
        de.push_back(draw(generator));
    }
    for (int k = 0; k < 100; ++k) {
        std::array<float, 3> edges{draw(generator), draw(generator), draw(generator)};
        if (k % 3 == 0) edges = {.5f, 1.f, 2.f};
        if (k % 3 == 1) edges = {1.f, .5f, .5f};
        const float trial = draw(generator);
        std::array<float, 4> counts{}, signs{}, measured{}, diff{};
        const int n = k ? static_cast<int>(x.size()) : 0;
        for (int i = 0; i < n; ++i) {
            const float y = x[i] - trial * de[i];
            int bin = 0;
            if (std::fabs(y) > edges.back()) bin = 3;
            else while (bin < 2 && std::fabs(y) > edges[bin]) ++bin;
            counts[bin] += 1.f;
            signs[bin] += (y > 0.f) - (y < 0.f);
        }
        FDHistogram::countFourBins(n, x.data(), de.data(), trial, edges.data(),
                                   diff.data(), measured.data());
        if (measured != counts || diff != signs) return false;
    }
    return true;
}

// ==========================================
// Function: Check growth and release of mode-dependent source buffers
// Method: Cross multiple allocation boundaries and test an exhausted bound
//         without allocating an actual full-rank catalog.
// ==========================================
bool storage() {
    FDData data;
    if (!data.x1.empty() || !data.labels.empty()) return false;
    const int rows = std::min(4097, FDConfig::nmax_per_core);
    for (int i = 0; i < rows; ++i) {
        if (!data.ensureRow()) return false;
        data.x1[data.ng++] = static_cast<float>(i);
    }
    if (data.x1.size() != data.y2.size() || data.x1.size() < static_cast<std::size_t>(rows)
        || data.iexpo.empty() == FDConfig::FD_PER_EXPOSURE_STAR_BAR
        || data.rra.empty() == FDConfig::FD_USE_JACKKNIFE
        || data.ww.empty() == FDConfig::FD_USE_SWSE_DATA) return false;
    data.finishSelection();
    if (!data.star_mag.empty() || !data.sizerel.empty() || !data.ww.empty()) return false;
    for (int i = 0; i < rows; ++i) if (data.x1[i] != i) return false;
    data.ng = FDConfig::nmax_per_core;
    return !data.ensureRow();
}

// ==========================================
// Function: Measure a known signal with one populated rank
// Method: Put symmetric pairs around an offset, leave the outer spatial bins
//         empty and check the same estimator for one and many MPI ranks.
// ==========================================
bool estimate() {
    const auto& mpi = MPIScheduler::state;
    const int active = mpi.size - 1;
    constexpr int pairs = 4096;
    constexpr float shift = 0.005f;
    std::vector<float> field, galaxy, response;
    std::vector<int> labels;
    if (mpi.rank == active) {
        for (int i = 0; i < pairs; ++i) {
            const float residual = (i + 0.5f) * (0.12f / pairs);
            for (float sign : {-1.0f, 1.0f}) {
                field.push_back(0.0f);
                galaxy.push_back(shift + sign * residual);
                response.push_back(1.0f);
                if constexpr (FDConfig::FD_USE_JACKKNIFE) labels.push_back(i % 4);
            }
        }
    }
    FDMeasurement measure;
    std::vector<float> result(12, 0.0f);
    measure.plotComparison(static_cast<int>(field.size()), FDConfig::PDF_BINS,
                           field, galaxy, response, labels, 3, 4, result);
    const float expected = FDConfig::FD_USE_PDF_STATIS ? shift : 2.0f * shift;
    return result[1] == 0.0f && result[2] == 0.0f && result[9] == 0.0f && result[10] == 0.0f
        && std::abs(result[5] - expected) < 0.0005f && std::isfinite(result[6])
        && (mpi.rank != 0 || (result[3] == 0.0f && result[7] == 2 * pairs && result[11] == 0.0f));
}

// ==========================================
// Function: Keep idle workers out of spherical jackknife sampling
// Method: Test all-empty input, then place every object at the north pole
//         on one rank. A synthetic zero-coordinate sample would be visible.
// ==========================================
bool regions() {
    const auto& mpi = MPIScheduler::state;
    std::vector<float> centers;
    NumericalRecipes::seedRandom(1347);
    KMeansClusterer::runMPI(0, {}, {}, centers);
    bool ok = std::all_of(centers.begin(), centers.end(), [](float x) { return x == 0.0f; });
    const int n = mpi.rank == mpi.size - 1 ? 100 : 0;
    KMeansClusterer::runMPI(n, std::vector<float>(n, 15.0f), std::vector<float>(n, 90.0f), centers);
    for (int k = 0; k < FDConfig::N_jack; ++k) {
        if (!(centers[2 * FDConfig::N_jack + k] > 0.999f)) ok = false;
    }
    // All rows are identical. Only one cluster can be populated, so the
    // remaining centers must be reseeded on every iteration.
    if (mpi.rank == 0) {
        const double next = NumericalRecipes::ran1();
        NumericalRecipes::seedRandom(1347);
        for (int i = 0; i < FDConfig::N_jack + (FDConfig::N_jack - 1) * FDConfig::Km_iter; ++i) {
            NumericalRecipes::ran1();
        }
        if (NumericalRecipes::ran1() != next) ok = false;
    }
    return ok;
}

}  // namespace

// ==========================================
// Function: Run field-distortion storage and MPI regressions
// Method: Execute all collectives even if a local expectation fails.
// ==========================================
int main(int argc, char** argv) {
    MPIScheduler::init(argc, argv);
    const auto& mpi = MPIScheduler::state;
    const bool buffers = storage();
    const bool bins = histogram();
    const bool signal = estimate();
    const bool samples = regions();
    int status = buffers && bins && signal && samples ? 0 : 1;
    if (status) std::cerr << "Rank " << mpi.rank << " storage=" << buffers
                          << " bins=" << bins << " signal=" << signal << " regions=" << samples << '\n';
    MPI_Allreduce(MPI_IN_PLACE, &status, 1, MPI_INT, MPI_MAX, mpi.communicator);
    if (mpi.rank == 0 && !status) std::cout << "FD processing tests passed\n";
    MPIScheduler::finalize();
    return status;
}
