#include "process_fd/KMeansClusterer.hpp"
#include "FDConfig.hpp"
#include "LensingConfig.hpp"
#include "general/NumericalRecipes.hpp"
#include "general/MPIScheduler.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

namespace fc = FDConfig;

namespace {

// ==========================================
// Function: Draw a uniform set of sky positions from one populated rank
// Method: Preserve the sequential reservoir and shared random draw order.
// ==========================================
void randomSelect(int ng, int n_select,
                  const std::vector<float>& ra,
                  const std::vector<float>& dec,
                  std::vector<float>& ras,
                  std::vector<float>& decs) {
    ras.assign(n_select, 0.0);
    decs.assign(n_select, 0.0);
    int i_current = 0;
    for (int i = 0; i < ng; ++i) {
        i_current = i + 1;
        if (i < n_select) {
            ras[i] = ra[i];
            decs[i] = dec[i];
        } else {
            float rand_val = static_cast<float>(NumericalRecipes::ran1());
            if (rand_val < float(n_select) / float(i_current)) {
                int replace = static_cast<int>(NumericalRecipes::ran1() * n_select);
                if (replace >= n_select) replace = n_select - 1;
                ras[replace] = ra[i];
                decs[replace] = dec[i];
            }
        }
    }
}

// ==========================================
// Function: Fit spherical jackknife centers with the original tie rule
// Method: Evaluate independent positions in short blocks. Keep each ordered
//         centroid sum and all empty-cluster reseeds in their original order.
// ==========================================
void simpleKmeans(int n_gal, const std::vector<float>& pos,
                  int n_k, int max_iter,
                  std::vector<float>& centers) {
    const auto reseed = [&](int k) {
        const int idx = std::clamp(static_cast<int>(NumericalRecipes::ran1() * n_gal), 0, n_gal - 1);
        for (int d = 0; d < 3; ++d) centers[d * n_k + k] = pos[d * n_gal + idx];
    };
    for (int k = 0; k < n_k; ++k) reseed(k);

    std::vector<float> sums(3 * n_k);
    std::vector<int> counts(n_k);
    constexpr int width = 32;
    for (int iter = 0; iter < max_iter; ++iter) {
        std::fill(sums.begin(), sums.end(), 0.0f);
        std::fill(counts.begin(), counts.end(), 0);
        for (int start = 0; start < n_gal; start += width) {
            const int size = std::min(width, n_gal - start);
            std::array<float, width> maximum;
            std::array<int, width> label{};
            maximum.fill(-2.0f);
            for (int k = 0; k < n_k; ++k) {
                const float x = centers[k], y = centers[n_k + k], z = centers[2 * n_k + k];
                for (int j = 0; j < size; ++j) {
                    const int i = start + j;
                    const float dot = pos[i] * x + pos[n_gal + i] * y + pos[2 * n_gal + i] * z;
                    const bool better = dot > maximum[j];
                    maximum[j] = better ? dot : maximum[j];
                    label[j] = better ? k : label[j];
                }
            }
            for (int j = 0; j < size; ++j) {
                const int k = label[j];
                for (int d = 0; d < 3; ++d) sums[d * n_k + k] += pos[d * n_gal + start + j];
                ++counts[k];
            }
        }

        bool fixed = true;
        for (int k = 0; k < n_k; ++k) {
            if (counts[k] == 0) {
                reseed(k);
                fixed = false;
                continue;
            }
            float norm = 0.0f;
            for (int d = 0; d < 3; ++d) norm += sums[d * n_k + k] * sums[d * n_k + k];
            norm = std::sqrt(norm);
            if (norm > 0.0f) {
                for (int d = 0; d < 3; ++d) {
                    const int idx = d * n_k + k;
                    const float next = sums[idx] / norm;
                    if (next != centers[idx]) fixed = false;
                    centers[idx] = next;
                }
            }
        }
        // An exactly stationary iteration with no random draws would replay
        // identically. Any empty cluster keeps the full iteration schedule.
        if (fixed) break;
    }
}

}  // namespace

// ==========================================
// Function: runMPI
// Method: Gather random position samples from all ranks, run spherical
//         k-means on rank 0, broadcast the resulting cluster centers.
// ==========================================
void KMeansClusterer::runMPI(int ng, const std::vector<float>& ra,
                            const std::vector<float>& dec,
                            std::vector<float>& centers) {
    const int rank = MPIScheduler::state.rank;
    const int num_procs = MPIScheduler::state.size;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    centers.assign(3 * fc::N_jack, 0.0);

    // Gather per-rank source counts
    std::vector<int> ng_all(num_procs, 0);
    MPI_Allgather(&ng, 1, MPI_INT, ng_all.data(), 1, MPI_INT, communicator);

    // Each populated rank contributes the same sample size. Empty ranks and
    // a dedicated manager must not inject artificial positions at (0, 0).
    const int active = std::count_if(ng_all.begin(), ng_all.end(), [](int n) { return n > 0; });
    if (active == 0) return;
    int n_select = std::max(1, fc::nmax_total / active);
    for (int n : ng_all) if (n > 0) n_select = std::min(n_select, n);
    std::vector<int> counts(num_procs, 0), offsets(num_procs, 0);
    int n_end = 0;
    for (int p = 0; p < num_procs; ++p) {
        offsets[p] = n_end;
        if (ng_all[p] > 0) counts[p] = n_select;
        n_end += counts[p];
    }
    std::vector<float> ra_select, dec_select;
    if (ng > 0) randomSelect(ng, n_select, ra, dec, ra_select, dec_select);

    std::vector<float> ra_tot(rank == 0 ? n_end : 0), dec_tot(ra_tot.size());
    MPI_Gatherv(ra_select.data(), counts[rank], MPI_FLOAT, ra_tot.data(),
                counts.data(), offsets.data(), MPI_FLOAT, 0, communicator);
    MPI_Gatherv(dec_select.data(), counts[rank], MPI_FLOAT, dec_tot.data(),
                counts.data(), offsets.data(), MPI_FLOAT, 0, communicator);

    if (rank == 0) {
        std::vector<float> pos(3 * n_end);
        for (int i = 0; i < n_end; ++i) {
            float ra_rad = ra_tot[i] * LensingConfig::pi / 180.0;
            float dec_rad = dec_tot[i] * LensingConfig::pi / 180.0;
            pos[0 * n_end + i] = std::cos(dec_rad) * std::cos(ra_rad);
            pos[1 * n_end + i] = std::cos(dec_rad) * std::sin(ra_rad);
            pos[2 * n_end + i] = std::sin(dec_rad);
        }
        simpleKmeans(n_end, pos, fc::N_jack, fc::Km_iter, centers);
        std::cout << "simple_kmeans_MPI done!" << std::endl;
    }

    MPI_Bcast(centers.data(), 3 * fc::N_jack, MPI_FLOAT, 0, communicator);
    MPI_Barrier(communicator);
}
