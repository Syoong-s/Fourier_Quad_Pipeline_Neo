#include "process_rearr/process_rearr.hpp"

#include "general/ExposureList.hpp"
#include "general/MPIUtils.hpp"
#include "general/MPIScheduler.hpp"
#include "general/NumericRow.hpp"
#include "general/PathUtils.hpp"
#include "process_rearr/CatalogRearranger.hpp"
#include "ProcessRearrConfig.hpp"

#include <mpi.h>

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

// ==========================================
// Structure: Hold root-prepared input and output paths
// Method: Resolve every exposure catalog once and retain the rank-zero-selected
//         shared header that is broadcast before dynamic catalog reads begin.
// ==========================================
struct PreparedInputs {
    std::vector<std::string> catalog_paths;
    std::string dataset_root;
    std::string output_directory;
    std::string header;
};

// ==========================================
// Structure: Store locally read rows in pages across exposure boundaries
// Method: Keep row-major values plus deterministic source keys while counting
//         skipped files and malformed records for the collective report.
// ==========================================
struct LocalRows {
    explicit LocalRows(std::size_t columns) : values(columns) {}
    ProcessRearr::CatalogRows values;
    std::vector<std::uint64_t> source_exposures;
    std::vector<std::uint64_t> source_rows;
    std::uint64_t missing_catalogs = 0;
    std::uint64_t malformed_rows = 0;
};

// ==========================================
// Class: Express each MPI transfer in whole catalog rows
// Method: Commit contiguous datatypes once for the numeric row and its three
//         integral keys. MPI displacements no longer scale with row width.
// ==========================================
struct RowTypes {
    MPI_Datatype values = MPI_DATATYPE_NULL;
    MPI_Datatype keys = MPI_DATATYPE_NULL;
    RowTypes() = default;
    RowTypes(const RowTypes&) = delete;
    RowTypes& operator=(const RowTypes&) = delete;

    // ==========================================
    // Function: Construct the row types for a collective exchange
    // Method: Commit the numeric payload and the three integer keys separately.
    // ==========================================
    bool create(int columns) {
        return MPI_Type_contiguous(columns, MPI_DOUBLE, &values) == MPI_SUCCESS
            && MPI_Type_commit(&values) == MPI_SUCCESS
            && MPI_Type_contiguous(3, MPI_UINT64_T, &keys) == MPI_SUCCESS
            && MPI_Type_commit(&keys) == MPI_SUCCESS;
    }

    // ==========================================
    // Function: Release both MPI types after the last exchange
    // Method: Free only handles created during setup, including partial failures.
    // ==========================================
    ~RowTypes() {
        if (values != MPI_DATATYPE_NULL) MPI_Type_free(&values);
        if (keys != MPI_DATATYPE_NULL) MPI_Type_free(&keys);
    }
};

// ==========================================
// Structure: Store rows owned by this rank after MPI redistribution
// Method: Retain the numeric table while unpacking partition and stable
//         source keys into parallel arrays used by sorting and output.
// ==========================================
struct ReceivedRows {
    explicit ReceivedRows(std::size_t columns) : values(columns) {}
    ProcessRearr::CatalogRows values;
    std::vector<int> partitions;
    std::vector<std::uint64_t> source_exposures;
    std::vector<std::uint64_t> source_rows;
};

// ==========================================
// Function: Remove leading and trailing ASCII whitespace
// Method: Use unsigned-char ctype calls so non-ASCII path bytes are not passed
//         to std::isspace with undefined signed-char values.
// ==========================================
std::string trimWhitespace(const std::string& value) {
    std::size_t first = 0;
    while (first < value.size()
           && std::isspace(static_cast<unsigned char>(value[first])) != 0) {
        ++first;
    }
    std::size_t last = value.size();
    while (last > first
           && std::isspace(static_cast<unsigned char>(value[last - 1])) != 0) {
        --last;
    }
    return value.substr(first, last - first);
}

// ==========================================
// Function: Remove one matching pair of path quotes
// Method: Accept the quoted path convention already supported by process_main
//         while leaving unquoted and mismatched values untouched.
// ==========================================
std::string stripMatchingQuotes(const std::string& value) {
    if (value.size() >= 2
        && ((value.front() == '"' && value.back() == '"')
            || (value.front() == '\'' && value.back() == '\''))) {
        return value.substr(1, value.size() - 2);
    }
    return value;
}

// ==========================================
// Function: Load the top-level exposure list
// Method: Match process_main's path-and-chip-count records while validating a
//         nonempty, fully parsed input before any catalog discovery begins.
// ==========================================
bool loadExposureList(const std::string& exposure_list,
                      std::vector<std::string>& exposure_paths,
                      std::string& error) {
    std::vector<ExposureList::Entry> entries;
    if (!ExposureList::loadPipelineList(
            exposure_list, entries, 0, error)) {
        error = "process_rearr " + error;
        return false;
    }
    exposure_paths.clear();
    exposure_paths.reserve(entries.size());
    for (const ExposureList::Entry& entry : entries) {
        exposure_paths.push_back(stripMatchingQuotes(entry.path));
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Resolve one exposure _all.cat path via getDir(image, 3)
// Method: Open the per-exposure list, read the first non-empty image line,
//         compute the great-grandparent directory (getDir level 3) as the dataset
//         root for this exposure, and construct the _all.cat path. Called
//         once per exposure, matching process_main's per-exposure derivation.
// ==========================================
bool resolveCatalogPathFromImage(const std::string& exposure_list_path,
                                 fs::path& dataset_root,
                                 fs::path& catalog_path,
                                 std::string& error) {
    std::vector<std::string> images;
    if (!ExposureList::loadImageList(exposure_list_path, images, error, true)) {
        error = "process_rearr " + error;
        return false;
    }
    const auto& line = images.front();
    const fs::path image_path(line);
    fs::path great_grandparent;
    if (!PathUtils::parentAtLevel(
            image_path, 3, great_grandparent, error)) {
        error = "process_rearr image path has fewer than three parent "
                "levels: " + line;
        return false;
    }
    dataset_root = PathUtils::normalizedAbsolute(great_grandparent);
    const std::string basename = image_path.filename().string();
    const std::size_t underscore = basename.find_last_of('_');
    if (underscore == std::string::npos || underscore == 0) {
        error = "process_rearr image basename lacks an exposure suffix: "
                + basename;
        return false;
    }
    const std::string prefix = basename.substr(0, underscore);
    catalog_path = dataset_root / "result" / (prefix + "_all.cat");
    error.clear();
    return true;
}

// ==========================================
// Function: Prepare every catalog path, output path, and shared header on rank zero
// Method: Resolve paths and select the first readable catalog header in exposure-list
//         order before broadcasting the schema and starting dynamic reads.
// ==========================================
bool prepareInputs(const std::string& exposure_list,
                   const RuntimeConfig& runtime_config,
                   PreparedInputs& prepared,
                   std::string& error) {
    std::vector<std::string> exposure_paths;
    if (!loadExposureList(exposure_list, exposure_paths, error)) {
        return false;
    }

    fs::path output_base_root;
    for (const std::string& exposure_path : exposure_paths) {
        fs::path dataset_root;
        fs::path catalog_path;
        if (!resolveCatalogPathFromImage(exposure_path, dataset_root,
                                         catalog_path, error)) {
            return false;
        }
        if (output_base_root.empty()) {
            output_base_root = dataset_root;
        }
        prepared.catalog_paths.push_back(catalog_path.string());
    }

    const ProcessRuntimeConfig& process = runtime_config.process;
    const std::string base_dir_str(process.rearr_output_base_directory);
    const fs::path base_dir =
        base_dir_str.empty() ? output_base_root : fs::path(base_dir_str);
    fs::path configured_output(process.rearr_output_directory);
    if (configured_output.empty()) {
        configured_output = base_dir;
    } else if (configured_output.is_relative()) {
        configured_output = base_dir / configured_output;
    }
    prepared.dataset_root = output_base_root.string();
    prepared.output_directory =
        PathUtils::normalizedAbsolute(configured_output).string();

    for (const std::string& catalog_path : prepared.catalog_paths) {
        std::ifstream input(catalog_path);
        if (!input.is_open()) {
            if (ProcessRearrConfig::SKIP_MISSING_CATALOGS) {
                continue;
            }
            error = "process_rearr cannot open catalog: " + catalog_path;
            return false;
        }
        if (!std::getline(input, prepared.header)) {
            error = "process_rearr catalog has no header: " + catalog_path;
            return false;
        }
        prepared.header = trimWhitespace(prepared.header);
        break;
    }
    if (prepared.header.empty()) {
        error = "process_rearr found no readable catalog header";
        return false;
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Report and combine one rank-local validation result
// Method: Reduce with MPI_MIN and serialize only failing rank diagnostics to
//         keep collective error exits readable and deadlock-free.
// ==========================================
bool collectiveSuccess(bool local_success,
                       const std::string& local_error,
                       const std::string& stage) {
    const int rank = MPIScheduler::state.rank;
    const int world_size = MPIScheduler::state.size;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    const int local_value = local_success ? 1 : 0;
    int global_value = 0;
    MPI_Allreduce(&local_value, &global_value, 1, MPI_INT, MPI_MIN, communicator);
    if (global_value != 0) {
        return true;
    }
    for (int reporting_rank = 0; reporting_rank < world_size; ++reporting_rank) {
        if (rank == reporting_rank && !local_success) {
            std::cerr << "process_rearr [" << stage << "] rank " << rank << ": "
                      << (local_error.empty() ? "unspecified error" : local_error)
                      << std::endl;
        }
        MPI_Barrier(communicator);
    }
    return false;
}

// ==========================================
// Function: Read one dynamically assigned exposure catalog
// Method: Validate and discard its header against the pre-broadcast shared schema,
//         preserve the original exposure index, and accumulate only numeric rows.
// ==========================================
bool readCatalogJob(const PreparedInputs& prepared,
                    const PipelineCatalog::RearrCatalogSchema& schema,
                    std::size_t exposure,
                    LocalRows& rows,
                    std::string& error) {
    if (exposure >= prepared.catalog_paths.size()) {
        error = "dynamic catalog job has an invalid exposure index";
        return false;
    }

    const std::string& catalog_path = prepared.catalog_paths[exposure];
    std::ifstream input(catalog_path);
    if (!input.is_open()) {
        ++rows.missing_catalogs;
        if (ProcessRearrConfig::SKIP_MISSING_CATALOGS) {
            error.clear();
            return true;
        }
        error = "cannot open catalog " + catalog_path;
        return false;
    }

    std::string header;
    if (!std::getline(input, header)) {
        error = "catalog has no header: " + catalog_path;
        return false;
    }
    if (trimWhitespace(header) != prepared.header) {
        error = "catalog header differs from the shared schema: " + catalog_path;
        return false;
    }

    std::string line;
    std::vector<double> parsed;
    std::uint64_t line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.find_first_not_of(" \t\r\n\f\v") == std::string::npos) {
            continue;
        }
        std::string row_error;
        if (!NumericRow::tryDecimal(line, schema.all_columns, parsed)
            && !ProcessRearr::parseCatalogRow(line, schema.all_columns, parsed, row_error)) {
            ++rows.malformed_rows;
            if (ProcessRearrConfig::SKIP_MALFORMED_ROWS) {
                continue;
            }
            error = catalog_path + ":" + std::to_string(line_number)
                    + ": " + row_error;
            return false;
        }
        rows.values.append(parsed);
        rows.source_exposures.push_back(static_cast<std::uint64_t>(exposure));
        rows.source_rows.push_back(line_number);
    }
    if (input.bad()) {
        error = "I/O error while reading catalog: " + catalog_path;
        return false;
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Sum global tile weights without unsigned wraparound
// Method: Check each addition explicitly before deriving the target partition count.
// ==========================================
bool sumTileCounts(const std::vector<std::uint64_t>& counts,
                   std::uint64_t& total,
                   std::string& error) {
    total = 0;
    for (const std::uint64_t count : counts) {
        if (count > std::numeric_limits<std::uint64_t>::max() - total) {
            error = "global catalog row count exceeds uint64 capacity";
            return false;
        }
        total += count;
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Count populated tiles in one word of the sky mask
// Method: Use the compiler's population count where available. The C++17
//         fallback clears one set bit per iteration.
// ==========================================
int population(std::uint64_t bits) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(bits);
#else
    int n = 0;
    for (; bits; bits &= bits - 1) ++n;
    return n;
#endif
}

// ==========================================
// Function: Assign rows to weighted sky partitions on every rank
// Method: Use the union of occupied 0.1 degree bins to construct identical
//         compact indices. Sum only their weights, split on rank zero and
//         broadcast the assignments. A single partition needs no sky grid.
// ==========================================
bool assignRowPartitions(const LocalRows& rows,
                         const PipelineCatalog::RearrCatalogSchema& schema,
                         std::uint64_t total_rows,
                         std::size_t partition_count,
                         std::vector<int>& assignments,
                         std::string& error) {
    const auto comm = MPIScheduler::state.communicator;
    const bool root = MPIScheduler::state.rank == 0;
    const std::size_t n = rows.source_rows.size();
    bool ok = rows.values.size() == n && rows.values.columns() == schema.all_columns
              && schema.ra_column < schema.all_columns && schema.dec_column < schema.all_columns;
    if (!ok) error = "local row buffer has inconsistent dimensions";
    if (!collectiveSuccess(ok, error, "row-dimensions")) return false;
    assignments.assign(n, 1);
    if (partition_count == 1) return true;

    constexpr auto bins = ProcessRearrConfig::SKY_TILE_COUNT;
    std::vector<std::uint64_t> occupied((bins + 63) / 64, 0);
    for (std::size_t i = 0; i < n; ++i) {
        const auto* row = rows.values[i];
        std::size_t tile = 0;
        if (!ProcessRearr::skyTileIndex(row[schema.ra_column], row[schema.dec_column], tile, error)) {
            error = "local row " + std::to_string(i) + ": " + error;
            ok = false;
            break;
        }
        assignments[i] = static_cast<int>(tile);
        occupied[tile / 64] |= std::uint64_t{1} << (tile % 64);
    }
    if (!collectiveSuccess(ok, error, "bin")) return false;
    if (MPI_Allreduce(MPI_IN_PLACE, occupied.data(), static_cast<int>(occupied.size()),
                      MPI_UINT64_T, MPI_BOR, comm) != MPI_SUCCESS) {
        error = "MPI_Allreduce failed for occupied sky tiles";
        return false;
    }

    std::vector<int> offsets(occupied.size());
    int active = 0;
    for (std::size_t word = 0; word < occupied.size(); ++word) {
        offsets[word] = active;
        active += population(occupied[word]);
    }
    std::vector<std::uint64_t> weights(active, 0);
    for (int& tile : assignments) {
        // The prefix and lower bits count exactly the active IDs below this one.
        const std::size_t word = tile / 64;
        const auto lower = (std::uint64_t{1} << (tile % 64)) - 1;
        tile = offsets[word] + population(occupied[word] & lower);
        ++weights[tile];
    }
    if (MPI_Reduce(root ? MPI_IN_PLACE : weights.data(), root ? weights.data() : nullptr,
                   active, MPI_UINT64_T, MPI_SUM, 0, comm) != MPI_SUCCESS) {
        error = "MPI_Reduce failed for sky tile weights";
        return false;
    }

    std::vector<int> partitions(active);
    if (root) {
        std::uint64_t sum = 0;
        ok = sumTileCounts(weights, sum, error);
        if (ok && sum != total_rows) {
            error = "process_rearr row count changed between catalog read and binning";
            ok = false;
        }
        if (ok) {
            std::vector<int> ids;
            ids.reserve(active);
            for (std::size_t word = 0; word < occupied.size(); ++word) {
                if (!occupied[word]) continue;
                for (int bit = 0; bit < 64; ++bit) {
                    if ((occupied[word] >> bit) & 1)
                        ids.push_back(static_cast<int>(word * 64 + bit));
                }
            }
            ok = ProcessRearr::buildTilePartitions(ids, weights, partition_count, partitions, error);
        }
    }
    if (!collectiveSuccess(ok, error, "partition")) return false;
    if (MPI_Bcast(partitions.data(), active, MPI_INT, 0, comm) != MPI_SUCCESS) {
        error = "MPI_Bcast failed for weighted sky partitions";
        return false;
    }
    for (int& index : assignments) {
        index = partitions[index];
        if (index <= 0 || static_cast<std::size_t>(index) > partition_count) {
            error = "row maps to an invalid weighted k-d partition";
            return false;
        }
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Build int-safe displacements for one MPI count vector
// Method: Accumulate in long long and reject any total beyond Alltoallv's
//         standard int count/displacement interface.
// ==========================================
bool buildDisplacements(const std::vector<int>& counts,
                        std::vector<int>& displacements,
                        int& total,
                        std::string& error) {
    displacements.resize(counts.size());
    long long running = 0;
    for (std::size_t index = 0; index < counts.size(); ++index) {
        if (counts[index] < 0
            || running > static_cast<long long>(std::numeric_limits<int>::max())) {
            error = "MPI row counts or displacements exceed int range";
            return false;
        }
        displacements[index] = static_cast<int>(running);
        running += counts[index];
    }
    if (running > static_cast<long long>(std::numeric_limits<int>::max())) {
        error = "MPI total row count exceeds int range";
        return false;
    }
    total = static_cast<int>(running);
    error.clear();
    return true;
}

// ==========================================
// Function: Exchange complete rows and their partition and source keys
// Method: Plan the final receiving ranges once. Send consecutive batches of
//         local rows, advancing each sender's output cursor independently.
//         Ranks with fewer rows participate with empty sends until the end.
// ==========================================
bool exchangeRows(LocalRows& local_rows,
                  std::vector<int>& row_partitions,
                  const PipelineCatalog::RearrCatalogSchema& schema,
                  ReceivedRows& received,
                  std::string& error) {
    const int ranks = MPIScheduler::state.size;
    const auto comm = MPIScheduler::state.communicator;
    const std::size_t local_count = local_rows.source_rows.size();
    const std::size_t columns = schema.all_columns;
    bool ok = local_rows.values.size() == local_count
              && local_rows.source_exposures.size() == local_count
              && row_partitions.size() == local_count;
    if (!ok) error = "inconsistent buffers for catalog transfer";
    if (!collectiveSuccess(ok, error, "transfer-input")) return false;
    if (ranks == 1) {
        received.values = std::move(local_rows.values);
        received.partitions = std::move(row_partitions);
        received.source_exposures = std::move(local_rows.source_exposures);
        received.source_rows = std::move(local_rows.source_rows);
        return true;
    }

    constexpr auto max_count = static_cast<std::size_t>(std::numeric_limits<int>::max());
    RowTypes types;
    ok = columns > 0 && columns <= max_count && local_count <= max_count
         && types.create(static_cast<int>(columns));
    if (!ok) error = "MPI catalog dimensions exceed the supported range or datatype creation failed";
    if (!collectiveSuccess(ok, error, "transfer-types")) return false;

    std::vector<int> send(ranks), expected(ranks), offsets;
    for (const int partition : row_partitions) ++send[(partition - 1) % ranks];
    int receive_count = 0;
    ok = MPI_Alltoall(send.data(), 1, MPI_INT, expected.data(), 1, MPI_INT, comm) == MPI_SUCCESS;
    if (!ok) error = "MPI_Alltoall failed for catalog row counts";
    if (ok) ok = buildDisplacements(expected, offsets, receive_count, error);
    if (!collectiveSuccess(ok, error, "transfer-plan")) return false;

    double* receive_values = received.values.prepareReceive(receive_count);
    std::vector<std::uint64_t> receive_metadata(static_cast<std::size_t>(receive_count) * 3);
    std::vector<int> ends(ranks), take(ranks), starts(ranks), cursor(ranks);
    for (int peer = 0; peer < ranks; ++peer) ends[peer] = offsets[peer] + expected[peer];

    // Bound the numeric send buffer to 8 MiB, or one unusually wide row.
    constexpr std::size_t budget = 8 * 1024 * 1024;
    const std::size_t batch = std::max<std::size_t>(1, budget / sizeof(double) / columns);
    int longest = static_cast<int>(local_count);
    if (MPI_Allreduce(MPI_IN_PLACE, &longest, 1, MPI_INT, MPI_MAX, comm) != MPI_SUCCESS) {
        error = "MPI_Allreduce failed for catalog length";
        return false;
    }
    std::vector<double> send_values(std::min(local_count, batch) * columns);
    std::vector<std::uint64_t> send_metadata(std::min(local_count, batch) * 3);

    for (std::size_t first = 0; first < static_cast<std::size_t>(longest); first += batch) {
        const auto last = std::min(first + batch, local_count);
        std::fill(send.begin(), send.end(), 0);
        for (std::size_t row = first; row < last; ++row) {
            ++send[(row_partitions[row] - 1) % ranks];
        }
        // All prefixes are bounded by the number of rows in this batch.
        std::exclusive_scan(send.begin(), send.end(), starts.begin(), 0);
        cursor = starts;
        for (std::size_t row = first; row < last; ++row) {
            const int partition = row_partitions[row];
            const std::size_t index = cursor[(partition - 1) % ranks]++;
            std::copy_n(local_rows.values[row], columns, send_values.data() + index * columns);
            send_metadata[3 * index] = static_cast<std::uint64_t>(partition);
            send_metadata[3 * index + 1] = local_rows.source_exposures[row];
            send_metadata[3 * index + 2] = local_rows.source_rows[row];
        }
        local_rows.values.releaseBefore(last);
        ok = MPI_Alltoall(send.data(), 1, MPI_INT, take.data(), 1, MPI_INT, comm) == MPI_SUCCESS;
        for (int peer = 0; peer < ranks; ++peer) {
            if (take[peer] < 0 || take[peer] > ends[peer] - offsets[peer]) ok = false;
        }
        if (!ok) error = "invalid catalog receive range";
        if (!collectiveSuccess(ok, error, "transfer-range")) return false;

        const int values_status = MPI_Alltoallv(
            send_values.data(), send.data(), starts.data(), types.values,
            receive_values, take.data(), offsets.data(), types.values, comm);
        const int keys_status = MPI_Alltoallv(
            send_metadata.data(), send.data(), starts.data(), types.keys,
            receive_metadata.data(), take.data(), offsets.data(), types.keys, comm);
        ok = values_status == MPI_SUCCESS && keys_status == MPI_SUCCESS;
        if (!ok) error = "MPI_Alltoallv failed while redistributing catalog rows";
        if (!collectiveSuccess(ok, error, "transfer-data")) return false;
        for (int peer = 0; peer < ranks; ++peer) offsets[peer] += take[peer];
    }
    if (offsets != ends) {
        error = "incomplete receive range after catalog exchange";
        return false;
    }
    std::vector<std::uint64_t>().swap(local_rows.source_exposures);
    std::vector<std::uint64_t>().swap(local_rows.source_rows);
    std::vector<int>().swap(row_partitions);

    received.partitions.resize(receive_count);
    received.source_exposures.resize(receive_count);
    received.source_rows.resize(receive_count);
    for (std::size_t row = 0; row < received.partitions.size(); ++row) {
        if (receive_metadata[row * 3] == 0
            || receive_metadata[row * 3]
                   > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            error = "received partition identifier is outside positive int range";
            return false;
        }
        received.partitions[row] =
            static_cast<int>(receive_metadata[row * 3]);
        received.source_exposures[row] = receive_metadata[row * 3 + 1];
        received.source_rows[row] = receive_metadata[row * 3 + 2];
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Format one six-digit-compatible subcatalog filename
// Method: Preserve the legacy zero-padded partition identifier and allow
//         larger identifiers to expand rather than truncate.
// ==========================================
std::string subcatalogFilename(std::size_t partition) {
    std::ostringstream name;
    name << ProcessRearrConfig::SUBCAT_PREFIX
         << std::setw(ProcessRearrConfig::SUBCAT_ID_WIDTH)
         << std::setfill('0') << partition
         << ProcessRearrConfig::SUBCAT_EXTENSION;
    return name.str();
}

// ==========================================
// Function: Write this rank's owned, coordinate-sorted partitions
// Method: Group received rows by partition, sort Dec then RA, emit the shared
//         header and complete rows, and fill global-summary reduction arrays.
// ==========================================
bool writeLocalPartitions(const ReceivedRows& received,
                          const PipelineCatalog::RearrCatalogSchema& schema,
                          const PreparedInputs& prepared,
                          std::size_t partition_count,
                          int rank,
                          int world_size,
                          std::vector<std::uint64_t>& counts,
                          std::vector<double>& dec_min,
                          std::vector<double>& dec_max,
                          std::vector<double>& ra_min,
                          std::vector<double>& ra_max,
                          std::string& error) {
    const std::size_t row_count = received.partitions.size();
    if (received.values.size() != row_count || received.values.columns() != schema.all_columns
        || received.source_exposures.size() != row_count
        || received.source_rows.size() != row_count) {
        error = "received row buffers have inconsistent dimensions";
        return false;
    }

    std::vector<std::vector<std::size_t>> rows_by_partition(partition_count + 1);
    for (std::size_t row = 0; row < row_count; ++row) {
        const int partition = received.partitions[row];
        if (partition <= 0
            || static_cast<std::size_t>(partition) > partition_count
            || (partition - 1) % world_size != rank) {
            error = "received row belongs to an invalid or foreign partition";
            return false;
        }
        rows_by_partition[static_cast<std::size_t>(partition)].push_back(row);
    }

    counts.assign(partition_count, 0);
    dec_min.assign(partition_count, std::numeric_limits<double>::infinity());
    dec_max.assign(partition_count, -std::numeric_limits<double>::infinity());
    ra_min.assign(partition_count, std::numeric_limits<double>::infinity());
    ra_max.assign(partition_count, -std::numeric_limits<double>::infinity());

    for (std::size_t partition = static_cast<std::size_t>(rank) + 1;
         partition <= partition_count;
         partition += static_cast<std::size_t>(world_size)) {
        std::vector<std::size_t>& indices = rows_by_partition[partition];
        if (indices.empty()) {
            continue;
        }
        ProcessRearr::sortRowIndices(received.values,
                                     schema.ra_column, schema.dec_column,
                                     received.source_exposures,
                                     received.source_rows, indices);

        const fs::path output_path =
            fs::path(prepared.output_directory) / subcatalogFilename(partition);
        std::ofstream output(output_path, std::ios::trunc);
        if (!output.is_open()) {
            error = "cannot write subcatalog: " + output_path.string();
            return false;
        }
        output << prepared.header << '\n';
        output << std::setprecision(ProcessRearrConfig::OUTPUT_PRECISION);

        const std::size_t summary_index = partition - 1;
        counts[summary_index] = static_cast<std::uint64_t>(indices.size());
        std::string formatted;
        for (const std::size_t row : indices) {
            const double* values = received.values[row];
            if (NumericRow::tryFormat(values, schema.all_columns,
                                      ProcessRearrConfig::OUTPUT_PRECISION, formatted)) {
                output << formatted;
            } else {
                for (std::size_t column = 0; column < schema.all_columns; ++column) {
                    if (column != 0) output << ' ';
                    output << values[column];
                }
                output << '\n';
            }

            const double dec = values[schema.dec_column];
            const double ra = values[schema.ra_column];
            dec_min[summary_index] = std::min(dec_min[summary_index], dec);
            dec_max[summary_index] = std::max(dec_max[summary_index], dec);
            ra_min[summary_index] = std::min(ra_min[summary_index], ra);
            ra_max[summary_index] = std::max(ra_max[summary_index], ra);
        }
        output.close();
        if (!output) {
            error = "I/O failure while writing subcatalog: " + output_path.string();
            return false;
        }
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Reduce per-partition summaries and write the ordered root report
// Method: Use SUM for unique-owner counts and MIN/MAX for coordinate bounds,
//         then emit only nonempty partitions in ascending identifier order.
// ==========================================
bool reduceAndWriteSummary(const PreparedInputs& prepared,
                           const std::vector<std::uint64_t>& local_counts,
                           const std::vector<double>& local_dec_min,
                           const std::vector<double>& local_dec_max,
                           const std::vector<double>& local_ra_min,
                           const std::vector<double>& local_ra_max,
                           std::vector<std::string>& catalog_paths,
                           std::string& error) {
    const int rank = MPIScheduler::state.rank;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    if (local_counts.size()
        > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        error = "summary partition count exceeds MPI int range";
        return false;
    }
    const int count = static_cast<int>(local_counts.size());
    std::vector<std::uint64_t> global_counts(rank == 0 ? local_counts.size() : 0);
    std::vector<double> global_dec_min(rank == 0 ? local_counts.size() : 0);
    std::vector<double> global_dec_max(rank == 0 ? local_counts.size() : 0);
    std::vector<double> global_ra_min(rank == 0 ? local_counts.size() : 0);
    std::vector<double> global_ra_max(rank == 0 ? local_counts.size() : 0);

    const int count_status =
        MPI_Reduce(local_counts.data(), global_counts.data(), count, MPI_UINT64_T,
                   MPI_SUM, 0, communicator);
    const int dec_min_status =
        MPI_Reduce(local_dec_min.data(), global_dec_min.data(), count, MPI_DOUBLE,
                   MPI_MIN, 0, communicator);
    const int dec_max_status =
        MPI_Reduce(local_dec_max.data(), global_dec_max.data(), count, MPI_DOUBLE,
                   MPI_MAX, 0, communicator);
    const int ra_min_status =
        MPI_Reduce(local_ra_min.data(), global_ra_min.data(), count, MPI_DOUBLE,
                   MPI_MIN, 0, communicator);
    const int ra_max_status =
        MPI_Reduce(local_ra_max.data(), global_ra_max.data(), count, MPI_DOUBLE,
                   MPI_MAX, 0, communicator);
    if (count_status != MPI_SUCCESS || dec_min_status != MPI_SUCCESS
        || dec_max_status != MPI_SUCCESS || ra_min_status != MPI_SUCCESS
        || ra_max_status != MPI_SUCCESS) {
        error = "MPI_Reduce failed for process_rearr summary";
        return false;
    }

    if (rank == 0) {
        const fs::path summary_path =
            fs::path(prepared.output_directory)
            / std::string(ProcessRearrConfig::SUMMARY_FILENAME);
        std::ofstream output(summary_path, std::ios::trunc);
        if (!output.is_open()) {
            error = "cannot write process_rearr summary: " + summary_path.string();
            return false;
        }
        output << "part_id  count  dec_min  dec_max  ra_min   ra_max\n";
        output << std::fixed << std::setprecision(ProcessRearrConfig::SUMMARY_PRECISION);
        for (std::size_t index = 0; index < global_counts.size(); ++index) {
            if (global_counts[index] == 0) {
                continue;
            }
            catalog_paths.push_back(
                (fs::path(prepared.output_directory) / subcatalogFilename(index + 1)).string());
            output << std::setw(6) << index + 1 << "  "
                   << std::setw(8) << global_counts[index] << "  "
                   << std::setw(9) << global_dec_min[index] << "  "
                   << std::setw(9) << global_dec_max[index] << "  "
                   << std::setw(9) << global_ra_min[index] << "  "
                   << std::setw(9) << global_ra_max[index] << '\n';
        }
        output.close();
        if (!output) {
            error = "I/O failure while writing process_rearr summary: "
                    + summary_path.string();
            return false;
        }
    }
    error.clear();
    return true;
}


// ==========================================
// Function: Publish the current run's partition list
// Method: Use only successfully written, nonempty partitions from the global
//         summary. Leave stale and unrelated files in the directory untouched.
// ==========================================
bool generateRearrangedExpoList(std::vector<std::string>& catalog_paths,
                                const std::string& list_file_path,
                                std::string& error) {
    const fs::path list_path(list_file_path);
    std::error_code directory_error;
    fs::create_directories(list_path.parent_path(), directory_error);
    if (directory_error) {
        error = "process_rearr cannot create expo list directory: "
                + list_path.parent_path().string() + ": " + directory_error.message();
        return false;
    }
    std::sort(catalog_paths.begin(), catalog_paths.end());

    std::ofstream output(list_path, std::ios::trunc);
    if (!output.is_open()) {
        error = "process_rearr cannot write rearranged expo list: "
                + list_path.string();
        return false;
    }
    for (const std::string& path : catalog_paths) {
        output << std::quoted(path) << '\n';
    }
    output.close();
    if (!output) {
        error = "process_rearr I/O failure while writing rearranged expo list: "
                + list_path.string();
        return false;
    }
    error.clear();
    return true;
}

}  // namespace

// ==========================================
// Function: Rearrange exposure _all.cat files into spatial subcatalogs
// Method: Broadcast the rank-zero-selected schema, dynamically schedule catalog
//         reads, then build, redistribute, and write the weighted k-d partitions.
// ==========================================
int process_rearr(const std::string& exposure_list,
                  const RuntimeConfig& runtime_config,
                  const PipelineCatalog::RearrCatalogSchema& schema) {
    const int rank = MPIScheduler::state.rank;
    const int world_size = MPIScheduler::state.size;
    const MPI_Comm communicator = MPIScheduler::state.communicator;

    std::string local_error;
    bool local_success = true;

    PreparedInputs prepared;
    int preparation_ok = 1;
    if (rank == 0
        && !prepareInputs(exposure_list, runtime_config, prepared, local_error)) {
        preparation_ok = 0;
    }
    MPI_Bcast(&preparation_ok, 1, MPI_INT, 0, communicator);
    if (preparation_ok == 0) {
        if (rank == 0) {
            std::cerr << "process_rearr [prepare]: " << local_error << std::endl;
        }
        return 1;
    }

    std::string catalog_paths_error;
    std::string dataset_root_error;
    std::string output_directory_error;
    std::string header_error;
    const bool catalog_paths_ok =
        MPIUtils::broadcastStrings(prepared.catalog_paths, 0,
                                   catalog_paths_error);
    const bool dataset_root_ok =
        MPIUtils::broadcastString(prepared.dataset_root, 0,
                                  dataset_root_error);
    const bool output_directory_ok =
        MPIUtils::broadcastString(prepared.output_directory, 0,
                                  output_directory_error);
    const bool header_ok =
        MPIUtils::broadcastString(prepared.header, 0, header_error);
    local_success = catalog_paths_ok && dataset_root_ok
                    && output_directory_ok && header_ok;
    if (!catalog_paths_ok) {
        local_error = catalog_paths_error;
    } else if (!dataset_root_ok) {
        local_error = dataset_root_error;
    } else if (!output_directory_ok) {
        local_error = output_directory_error;
    } else if (!header_ok) {
        local_error = header_error;
    }
    if (!collectiveSuccess(local_success, local_error, "broadcast")) {
        return 1;
    }

    local_success = prepared.catalog_paths.size()
                    <= static_cast<std::size_t>(std::numeric_limits<int>::max());
    local_error = local_success
        ? std::string{}
        : "catalog job count exceeds MPIScheduler int range";
    if (!collectiveSuccess(local_success, local_error, "schedule")) {
        return 1;
    }

    LocalRows local_rows(schema.all_columns);
    bool local_read_success = true;
    std::string local_read_error;
    MPIScheduler::distribute(
        static_cast<int>(prepared.catalog_paths.size()),
        [&](int iexpo) {
            const std::size_t exposure =
                static_cast<std::size_t>(iexpo - 1);
            std::string job_error;
            const bool job_success = readCatalogJob(
                prepared, schema, exposure, local_rows, job_error);
            if (!job_success && local_read_success) {
                local_read_error = job_error;
            }
            local_read_success = local_read_success && job_success;
        },
        "process_rearr catalog read");
    local_success = local_read_success;
    local_error = local_read_error;
    if (!collectiveSuccess(local_success, local_error, "read")) {
        return 1;
    }

    const std::uint64_t local_read_rows =
        static_cast<std::uint64_t>(local_rows.source_rows.size());
    std::uint64_t global_read_rows = 0;
    local_success = MPI_Allreduce(
        &local_read_rows, &global_read_rows, 1, MPI_UINT64_T, MPI_SUM,
        communicator) == MPI_SUCCESS;
    local_error = local_success
        ? std::string{}
        : "MPI_Allreduce failed for process_rearr catalog row count";
    if (!collectiveSuccess(local_success, local_error, "read-count")) {
        return 1;
    }
    if (rank == 0) {
        std::cout << "process_rearr: catalog read completed, rows="
                  << global_read_rows << std::endl;
    }

    const std::uint64_t total_rows = global_read_rows;
    const std::size_t partition_count = ProcessRearr::partitionCount(total_rows);
    std::vector<int> row_partitions;
    local_success = assignRowPartitions(local_rows, schema, total_rows, partition_count,
                                         row_partitions, local_error);
    if (!collectiveSuccess(local_success, local_error, "map")) return 1;

    if (rank == 0) {
        std::cout << "process_rearr: redistributing rows" << std::endl;
    }
    ReceivedRows received(schema.all_columns);
    local_success = exchangeRows(local_rows, row_partitions, schema,
                                 received, local_error);
    if (!collectiveSuccess(local_success, local_error, "redistribute")) {
        return 1;
    }
    const std::uint64_t local_missing = local_rows.missing_catalogs;
    const std::uint64_t local_malformed = local_rows.malformed_rows;

    local_success = true;
    if (rank == 0) {
        std::error_code filesystem_error;
        fs::create_directories(prepared.output_directory, filesystem_error);
        if (filesystem_error
            || !fs::is_directory(prepared.output_directory, filesystem_error)) {
            local_success = false;
            local_error = "cannot create output directory "
                          + prepared.output_directory + ": "
                          + filesystem_error.message();
        }
    }
    if (!collectiveSuccess(local_success, local_error, "output-directory")) {
        return 1;
    }
    MPI_Barrier(communicator);

    if (rank == 0) {
        std::cout << "process_rearr: writing partitions" << std::endl;
    }
    std::vector<std::uint64_t> local_summary_counts;
    std::vector<double> local_dec_min;
    std::vector<double> local_dec_max;
    std::vector<double> local_ra_min;
    std::vector<double> local_ra_max;
    local_success = writeLocalPartitions(
        received, schema, prepared, partition_count, rank, world_size,
        local_summary_counts, local_dec_min, local_dec_max,
        local_ra_min, local_ra_max, local_error);
    if (!collectiveSuccess(local_success, local_error, "write")) {
        return 1;
    }

    std::vector<std::string> catalog_paths;
    local_success = reduceAndWriteSummary(
        prepared, local_summary_counts, local_dec_min, local_dec_max,
        local_ra_min, local_ra_max, catalog_paths, local_error);
    if (!collectiveSuccess(local_success, local_error, "summary")) {
        return 1;
    }

    std::uint64_t global_missing = 0;
    std::uint64_t global_malformed = 0;
    const int missing_status =
        MPI_Reduce(&local_missing, &global_missing, 1, MPI_UINT64_T,
                   MPI_SUM, 0, communicator);
    const int malformed_status =
        MPI_Reduce(&local_malformed, &global_malformed, 1, MPI_UINT64_T,
                   MPI_SUM, 0, communicator);
    local_success = missing_status == MPI_SUCCESS
                    && malformed_status == MPI_SUCCESS;
    local_error = local_success
                      ? std::string{}
                      : "MPI_Reduce failed for process_rearr skip counters";
    if (!collectiveSuccess(local_success, local_error, "report")) {
        return 1;
    }
    MPI_Barrier(communicator);

    // Generate the rearranged expo list for downstream processing.
    local_success = true;
    std::string rearranged_list_path;
    if (rank == 0) {
        const std::string& configured_list_dir(
            runtime_config.process.rearranged_expo_list_directory);
        const fs::path list_dir = configured_list_dir.empty()
            ? fs::path(exposure_list).parent_path()
            : fs::path(configured_list_dir);
        rearranged_list_path =
            fs::absolute(list_dir
                         / runtime_config.process.rearranged_expo_list_filename)
                .lexically_normal().string();
        if (!generateRearrangedExpoList(catalog_paths,
                                        rearranged_list_path,
                                        local_error)) {
            local_success = false;
        }
    }
    if (!collectiveSuccess(local_success, local_error, "expo-list")) {
        return 1;
    }

    if (rank == 0) {
        std::cout << "process_rearr completed: rows=" << total_rows << "\n"
                  << " partitions=" << partition_count << "\n"
                  << " missing_catalogs=" << global_missing << "\n"
                  << " malformed_rows=" << global_malformed << "\n"
                  << " output=" << prepared.output_directory << "\n"
                  << " expo_list=" << rearranged_list_path << std::endl;
    }
    return 0;
}
