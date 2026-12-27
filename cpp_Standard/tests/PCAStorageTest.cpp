#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "general/MPIScheduler.hpp"
#include "general/MPIUtils.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/PSFRecons.hpp"
#include "process_main/ProcessMainState.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {
namespace fs = std::filesystem;
namespace lc = LensingConfig;

// ==========================================
// Function: Build a gapped detector sequence with a single active block
// Method: Use sentinel rows on CCD 1, skip CCD 2 and leave only the final
//         spatial block of CCD 3 enabled so its compact index must be zero.
// ==========================================
void prepare(const fs::path& root) {
    const auto folder = root / "stamps/dat_Pcs";
    fs::create_directories(folder);
    std::ofstream list(root / "exposure.list");
    list << (root / "science/exp/exp_3.fits").string() << '\n';
    for (int ccd : {1, 3}) {
        const auto id = "0" + std::to_string(ccd);
        std::ofstream image(folder / ("pcs_ccd" + id + ".dat"));
        for (int k = 0; k < lc::nsns; ++k) {
            for (int j = 0; j < lc::n_pcs; ++j) image << (j == 0 ? "0.25 " : "0 ");
            image << "2\n";
        }
        for (int bx = 1; bx <= lc::nblocks; ++bx) {
            for (int by = 1; by <= lc::nblocks; ++by) {
                const auto suffix = PSFModel::pcaBlockSuffix(bx, by);
                std::ofstream poly(folder / ("coeff_ccd" + id + "_" + suffix + ".dat"));
                const bool active = ccd == 3 && bx == lc::nblocks && by == lc::nblocks;
                for (int u = 0; u < (active ? lc::n_pcs : 1); ++u) {
                    poly << (active ? (u == 0 ? "4" : "0") : "-1.0e30");
                    for (int j = 1; j < lc::npp6th; ++j) poly << " 0";
                    poly << '\n';
                }
            }
        }
    }
}

// ==========================================
// Function: Exercise the Stage 7 reload and use every rank's local cache
// Method: Check the lookup, dimensions, sampled values and release after replay.
// ==========================================
bool check(const std::string& root) {
    ProcessMain::state.exposure_files = {root + "/exposure.list"};
    PSFRecons::loadPcaModel();
    const auto& cache = PSFModel::pca_cache;
    const auto& lensing = RuntimeConfigStore::get().lensing;
    if (!cache.data_loaded || cache.detector_slots != std::vector<int>({-1, -1, 0})
        || cache.components.size() != static_cast<std::size_t>(lc::nsns) * lc::n_pcs
        || cache.mean_psf.size() != lc::nsns || cache.poly_coefs.size() !=
            static_cast<std::size_t>(lc::nblocks) * lc::nblocks * lc::n_pcs * lc::npp6th) {
        return false;
    }
    std::vector<double> local(static_cast<std::size_t>(lc::nsns) * (lc::npl + 1));
    std::vector<float> model;
    for (int ccd : {1, 2, 3}) {
        const double f = 1. - .5 / lc::nblocks;
        PSFRecons::getPSFModelHierarchical(ccd, f * lensing.chipnx, f * lensing.chipny,
                                           1.f, local, model);
        if (model.size() != lc::nsns || model[lc::nsns / 2] != (ccd == 3 ? 3.f : 0.f)) return false;
    }
    PSFModel::freePSFMemory();
    return !cache.data_loaded && cache.detector_slots.empty() && cache.components.empty();
}
}  // namespace

// ==========================================
// Function: Verify collective PSF initialization with or without idle workers
// Method: Give all ranks a shared temporary root and combine their outcomes.
// ==========================================
int main(int argc, char** argv) {
    MPIScheduler::init(argc, argv);
    const auto& mpi = MPIScheduler::state;
    auto config = makeDefaultRuntimeConfig();
    config.lensing.psf_ms = 1;
    config.lensing.nmax_chip = 3;
    std::string root, error;
    if (!RuntimeConfigStore::initialize(std::move(config), error)) MPI_Abort(mpi.communicator, 1);
    if (!mpi.rank) {
        root = (fs::temp_directory_path() / "fq-model-XXXXXX").string();
        if (!mkdtemp(root.data())) MPI_Abort(mpi.communicator, 1);
        prepare(root);
    }
    if (!MPIUtils::broadcastString(root, 0, error)) MPI_Abort(mpi.communicator, 1);
    int failed = check(root) ? 0 : 1;
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, mpi.communicator);
    if (!mpi.rank) {
        fs::remove_all(root);
        std::cout << "PCA storage tests " << (failed ? "failed" : "passed") << '\n';
    }
    MPIScheduler::finalize();
    return failed;
}
