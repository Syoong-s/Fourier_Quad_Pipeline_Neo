#include "process_fd/process_fd.hpp"
#include "FDConfig.hpp"
#include "LensingConfig.hpp"
#include "process_fd/FDData.hpp"
#include "process_fd/FDMagnitudeSelector.hpp"
#include "process_fd/ShearCatalogReader.hpp"
#include "process_fd/StarCutCalculator.hpp"
#include "process_fd/KMeansClusterer.hpp"
#include "process_fd/FDMeasurement.hpp"
#include "general/ExposureList.hpp"
#include "general/MPIScheduler.hpp"
#include "general/MPIUtils.hpp"
#include "process_main/OutputFile.hpp"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <vector>

namespace fc = FDConfig;

namespace {

// ==========================================
// Function: Assign consecutive slots to the observed exposure IDs
// Method: Exchange distinct keys once for the per-exposure star cut. Sort the
//         union on every rank and preserve the measurement order within each
//         exposure. Sparse IDs no longer set the size of the 3D histogram.
// ==========================================
bool compactExposureIds(FDData& data) {
    const auto& mpi = MPIScheduler::state;
    std::unordered_map<int, int> slot;
    std::vector<int> local;
    for (int i = 0; i < data.ng; ++i) {
        const int id = data.iexpo[i];
        if (slot.try_emplace(id, 0).second) local.push_back(id);
    }
    const int count = static_cast<int>(local.size());
    std::vector<int> counts(mpi.size), offsets(mpi.size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, mpi.communicator);
    int total = 0;
    for (int i = 0; i < mpi.size; ++i) {
        if (counts[i] > std::numeric_limits<int>::max() - total) {
            if (mpi.rank == 0) std::cerr << "FD exposure key count exceeds MPI capacity\n";
            return false;
        }
        offsets[i] = total;
        total += counts[i];
    }
    std::vector<int> keys(total);
    MPI_Allgatherv(local.data(), count, MPI_INT, keys.data(), counts.data(), offsets.data(),
                   MPI_INT, mpi.communicator);
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    for (int id : local) {
        slot[id] = 1 + static_cast<int>(std::lower_bound(keys.begin(), keys.end(), id) - keys.begin());
    }
    for (int i = 0; i < data.ng; ++i) data.iexpo[i] = slot.at(data.iexpo[i]);
    return true;
}

// ==========================================
// Function: Load the input list on the manager
// Method: Preserve file order and defer the broadcast until validation passes.
// ==========================================
bool loadExposureList(const std::string& path, std::vector<std::string>& files,
                      int rank) {
    files.clear();
    if (rank == 0) {
        std::string error;
        if (!ExposureList::loadPathList(path, files, 0, error)) {
            std::cerr << "EXPO_LIST error: " << error << std::endl;
            return false;
        }
        std::cout << "Total number of EXPOSURE: " << files.size() << std::endl;
    }
    return true;
}

bool broadcastExposureList(std::vector<std::string>& files,
                           std::string& error) {
    return MPIUtils::broadcastStrings(files, 0, error);
}

}  // namespace

// ==========================================
// Function: process_fd
// Method: Run the FD (field-distortion) shear test. Read per-exposure shear
//         catalogs, remove point sources via star-bar fitting (single or
//         per-exposure), recover mean shear per spatial bin (PDF or
//         jackknife), and write FD_test_comb.dat.
// ==========================================
int process_fd(const std::string& exposure_list,
               const RuntimeConfig& runtime_config,
               const std::string& dataset_root,
               const PipelineCatalog::CatalogLayout& layout) {
    const int rank = MPIScheduler::state.rank;
    if (!RuntimeConfigStore::isInitialized()) {
        std::string store_error;
        if (!RuntimeConfigStore::initialize(runtime_config, store_error)) {
            if (rank == 0) {
                std::cerr << "Runtime config error: " << store_error
                          << std::endl;
            }
            return 1;
        }
    }

    // ==========================================
    // Logic: Select one catalog magnitude before any FD file I/O
    // Method: Resolve the same immutable layout on every rank and reduce the
    //         result collectively so no rank enters catalog I/O without a band.
    // ==========================================
    ProcessFD::MagnitudeSelection magnitude_selection;
    std::string magnitude_error;
    const int local_magnitude_ok =
        ProcessFD::selectMagnitude(layout, magnitude_selection,
                                   magnitude_error)
            ? 1
            : 0;
    int global_magnitude_ok = 0;
    MPI_Allreduce(&local_magnitude_ok, &global_magnitude_ok, 1, MPI_INT,
                  MPI_MIN, MPIScheduler::state.communicator);
    if (global_magnitude_ok == 0) {
        if (rank == 0) {
            std::cerr << "FD magnitude selection error: "
                      << (magnitude_error.empty()
                              ? "selection failed on another MPI rank"
                              : magnitude_error)
                      << std::endl;
        }
        return 1;
    }
    if (rank == 0) {
        std::cout << "FD magnitude selection: band="
                  << magnitude_selection.band
                  << " external_column=" << magnitude_selection.column
                  << " (zero-based)" << std::endl;
    }

    // 1. Load and broadcast exposure list
    std::vector<std::string> expo_files;
    bool ok = loadExposureList(exposure_list, expo_files, rank);
    int global_ok = 0;
    int local_ok = ok ? 1 : 0;
    MPI_Allreduce(&local_ok, &global_ok, 1, MPI_INT, MPI_MIN,
                  MPIScheduler::state.communicator);
    if (global_ok == 0) return 1;
    std::string broadcast_error;
    if (!broadcastExposureList(expo_files, broadcast_error)) {
        std::cerr << "FD exposure-list broadcast error on rank " << rank << ": "
                  << broadcast_error << std::endl;
        return 1;
    }
    int n_expo = static_cast<int>(expo_files.size());

    // 2. Allocate data arrays and read catalogs
    FDData data;
    bool read_ok = true;

    if (rank == 0)
        std::cout << "Reading " << n_expo << " shear catalogs..." << std::endl;

    MPIScheduler::distribute(n_expo,
        [&](int iexpo) {
            if (!ShearCatalogReader::readExposure(iexpo, data, expo_files, layout,
                                                   magnitude_selection.column, rank)) {
                read_ok = false;
            }
        },
        "reading FD cat");

    // Finish the scheduler protocol even on failure. Never fit a truncated catalogue.
    local_ok = read_ok ? 1 : 0;
    MPI_Allreduce(&local_ok, &global_ok, 1, MPI_INT, MPI_MIN, MPIScheduler::state.communicator);
    if (!global_ok) return 1;
    if (rank == 0) std::cout << "Catalog reading complete." << std::endl;

    // 3. Calculate star cut
    if constexpr (fc::FD_PER_EXPOSURE_STAR_BAR) {
        if (!compactExposureIds(data)) return 1;
        std::vector<float> S_mean_arr, S_std_arr, S_cut_arr;
        StarCutCalculator::calculateGlobalStarCutAuto(data,
                                                      S_mean_arr, S_std_arr,
                                                      S_cut_arr);
        // Apply advanced cuts (per-exposure star cut + SNR cuts)
        StarCutCalculator::applyAdvancedCuts(data, S_cut_arr);
    } else {
        float S_mean = 0.0, S_std = 0.0, S_cut = 0.0;
        StarCutCalculator::calculateGlobalStarCut(data,
                                                   S_mean, S_std, S_cut);
        StarCutCalculator::applySingleStarCut(data, S_cut);
    }

    data.finishSelection();
    long long local_count = data.ng, global_count = 0;
    MPI_Allreduce(&local_count, &global_count, 1, MPI_LONG_LONG_INT, MPI_SUM,
                  MPIScheduler::state.communicator);
    if (rank == 0) std::cout << "After star cut: global ng=" << global_count << std::endl;

    // 4-5. K-means jackknife region clustering + label assignment
    //      (skipped in PDF_SIGMA mode where jackknife is not used)
    if constexpr (fc::FD_USE_JACKKNIFE) {
        data.labels.resize(data.ng);
        std::vector<float> centers;
        KMeansClusterer::runMPI(data.ng, data.rra, data.ddec, centers);
        MPIScheduler::barrier();

        for (int idx = 0; idx < data.ng; ++idx) {
            float ra_rad = data.rra[idx] * LensingConfig::arc_convert;
            float dec_rad = data.ddec[idx] * LensingConfig::arc_convert;
            float pos[3] = {
                std::cos(dec_rad) * std::cos(ra_rad),
                std::cos(dec_rad) * std::sin(ra_rad),
                std::sin(dec_rad)
            };
            float max_dot = -2.0;
            int best_k = 0;
            for (int k = 0; k < fc::N_jack; ++k) {
                float dot = pos[0] * centers[0 * fc::N_jack + k]
                          + pos[1] * centers[1 * fc::N_jack + k]
                          + pos[2] * centers[2 * fc::N_jack + k];
                if (dot > max_dot) { max_dot = dot; best_k = k; }
            }
            data.labels[idx] = best_k;
        }
    }

    std::vector<float>().swap(data.rra);
    std::vector<float>().swap(data.ddec);

    // 6. Run shear measurement for g1 and g2
    FDMeasurement measurer;
    int nbin = fc::fd_num;

    // g1 component
    std::vector<float> s_arr(nbin * 4, 0.0);
    measurer.plotComparison(data.ng, fc::PDF_BINS, data.x1, data.y1, data.de1,
                            data.labels, nbin, fc::N_jack, s_arr);

    std::vector<float> comb_data(nbin * 8, 0.0);
    if (rank == 0)
        for (int i = 0; i < nbin; ++i) {
            comb_data[i * 8 + 0] = s_arr[i * 4 + 3];  // N1
            comb_data[i * 8 + 1] = s_arr[i * 4 + 0];  // gf1 center
            comb_data[i * 8 + 2] = s_arr[i * 4 + 1];  // g1(GAL)
            comb_data[i * 8 + 3] = s_arr[i * 4 + 2];  // sigma1
        }
    MPIScheduler::barrier();

    // g2 component
    std::fill(s_arr.begin(), s_arr.end(), 0.0);
    measurer.plotComparison(data.ng, fc::PDF_BINS, data.x2, data.y2, data.de2,
                            data.labels, nbin, fc::N_jack, s_arr);
    if (rank == 0)
        for (int i = 0; i < nbin; ++i) {
            comb_data[i * 8 + 4] = s_arr[i * 4 + 3];  // N2
            comb_data[i * 8 + 5] = s_arr[i * 4 + 0];  // gf2 center
            comb_data[i * 8 + 6] = s_arr[i * 4 + 1];  // g2(GAL)
            comb_data[i * 8 + 7] = s_arr[i * 4 + 2];  // sigma2
        }
    MPIScheduler::barrier();

    // 7. Write output
    if (rank == 0) {
        const std::string base_dir_str(
            runtime_config.process.fd_output_base_directory);
        const std::filesystem::path base_dir =
            base_dir_str.empty() ? std::filesystem::path(dataset_root)
                                 : std::filesystem::path(base_dir_str);
        std::filesystem::path configured_output(
            runtime_config.process.fd_output_directory);
        if (configured_output.empty()) {
            configured_output = base_dir;
        } else if (configured_output.is_relative()) {
            configured_output = base_dir / configured_output;
        }
        std::error_code absolute_error;
        const std::filesystem::path absolute_output =
            std::filesystem::absolute(configured_output, absolute_error);
        if (absolute_error) {
            MainIO::failOutput("resolve FD output directory",
                               configured_output.string(),
                               absolute_error.message());
        }

        const std::string output_directory =
            absolute_output.lexically_normal().string();
        std::error_code directory_error;
        std::filesystem::create_directories(output_directory, directory_error);
        if (directory_error) {
            MainIO::failOutput("create FD output directory",
                               output_directory,
                               directory_error.message());
        }

        const std::string filename =
            (std::filesystem::path(output_directory) / "FD_test_comb.dat").string();
        MainIO::OutputFile out(filename, std::ios::out | std::ios::trunc);
        out << "Selected_NUM1  g1(FD)  g1(GAL)  sigma1"
            << "  Selected_NUM2  g2(FD)  g2(GAL)  sigma2\n";
        for (int i = 0; i < nbin; ++i) {
            for (int j = 0; j < 8; ++j)
                out << comb_data[i * 8 + j] << "  ";
            out << "\n";
        }
        out.close();
        std::cout << "FD test results written to: " << filename << std::endl;
    }

    MPIScheduler::barrier();
    return 0;
}
