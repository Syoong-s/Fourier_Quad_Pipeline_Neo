#include "general/MPIUtils.hpp"

#include "general/MPIScheduler.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace MPIUtils {

bool broadcastString(std::string& value,
                     int root,
                     std::string& error) {
    const int rank = MPIScheduler::state.rank;
    const MPI_Comm communicator = MPIScheduler::state.communicator;

    int length = 0;
    if (rank == root) {
        length = value.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
                     ? -1
                     : static_cast<int>(value.size());
    }
    if (MPI_Bcast(&length, 1, MPI_INT, root, communicator) != MPI_SUCCESS) {
        error = "failed to broadcast string length";
        return false;
    }
    if (length < 0) {
        error = "string length exceeds the MPI int range";
        return false;
    }
    if (rank != root) {
        value.resize(static_cast<std::size_t>(length));
    }
    if (length > 0
        && MPI_Bcast(value.data(), length, MPI_CHAR, root, communicator)
               != MPI_SUCCESS) {
        error = "failed to broadcast string payload";
        return false;
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Broadcast an ordered list without a collective per string
// Method: Send lengths in blocks. Pack up to 1 MiB of consecutive bytes,
//         sending a single oversized string directly when necessary.
// ==========================================
bool broadcastStrings(std::vector<std::string>& values,
                      int root,
                      std::string& error) {
    const auto& mpi = MPIScheduler::state;
    const bool sender = mpi.rank == root;
    constexpr std::size_t max_count = std::numeric_limits<int>::max();
    int count = 0;
    if (sender) {
        const bool valid = values.size() <= max_count &&
            std::all_of(values.begin(), values.end(), [](const std::string& s) {
                return s.size() <= max_count;
            });
        count = valid ? static_cast<int>(values.size()) : -1;
    }
    if (MPI_Bcast(&count, 1, MPI_INT, root, mpi.communicator) != MPI_SUCCESS) {
        error = "failed to broadcast string-vector count";
        return false;
    }
    if (count < 0) {
        error = "string-vector count or length exceeds the MPI int range";
        return false;
    }
    if (!sender) values.resize(static_cast<std::size_t>(count));
    error.clear();
    if (mpi.size == 1 || count == 0) return true;

    constexpr int block = 4096;
    constexpr int byte_limit = 1024 * 1024;
    std::array<int, block> lengths;
    std::string bytes;
    for (int start = 0; start < count;) {
        const int n = std::min(block, count - start);
        if (sender) {
            for (int i = 0; i < n; ++i)
                lengths[i] = static_cast<int>(values[start + i].size());
        }
        if (MPI_Bcast(lengths.data(), n, MPI_INT, root, mpi.communicator) != MPI_SUCCESS) {
            error = "failed to broadcast string lengths";
            return false;
        }
        for (int first = 0; first < n;) {
            int end = first + 1;
            int size = lengths[first];
            while (end < n && lengths[end] <= byte_limit - size) size += lengths[end++];
            const bool direct = end == first + 1;
            auto& payload = direct ? values[start + first] : bytes;
            if (!sender) {
                payload.resize(size);
            } else if (!direct) {
                payload.clear();
                payload.reserve(size);
                for (int i = first; i < end; ++i) payload.append(values[start + i]);
            }
            if (size && MPI_Bcast(payload.data(), size, MPI_CHAR, root, mpi.communicator) != MPI_SUCCESS) {
                error = "failed to broadcast string payload";
                return false;
            }
            if (!sender && !direct) {
                int offset = 0;
                for (int i = first; i < end; ++i) {
                    values[start + i].assign(payload.data() + offset, lengths[i]);
                    offset += lengths[i];
                }
            }
            first = end;
        }
        start += n;
    }
    return true;
}

bool allRanksSucceeded(bool local_success,
                       bool& global_success,
                       std::string& error) {
    const int local_value = local_success ? 1 : 0;
    int global_value = 0;
    if (MPI_Allreduce(&local_value, &global_value, 1, MPI_INT, MPI_MIN,
                      MPIScheduler::state.communicator) != MPI_SUCCESS) {
        error = "failed to reduce MPI success flags";
        global_success = false;
        return false;
    }
    global_success = global_value != 0;
    error.clear();
    return true;
}

}  // namespace MPIUtils
