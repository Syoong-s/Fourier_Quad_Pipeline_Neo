#include "general/CatalogTilePipeline.hpp"

#include "general/CatalogTileNaming.hpp"
#include "general/MPIUtils.hpp"
#include "general/MPIScheduler.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <unistd.h>
#include <utility>

namespace CatalogTilePipeline {
namespace {

namespace fs = std::filesystem;
constexpr int kRaTileCount = 360;
constexpr int kDecTileCount = 180;
constexpr int kTileCount = kRaTileCount * kDecTileCount;

// ==========================================
// Structure: Identify a staged row by its input-order ordinal
// Method: Carry the two original double coordinates through the Gaia sorter.
// ==========================================
struct Record {
    double ra;
    double dec;
    std::uint64_t ordinal;
};

// ==========================================
// Structure: Describe a half-open catalog byte interval
// Method: Store the boundaries used by the byte-range strategy.
// ==========================================
struct ByteRange {
    std::uint64_t begin = 0;
    std::uint64_t end = 0;
};

// ==========================================
// Structure: Describe one deterministic catalog read task
// Method: Identify the file and optionally restrict it to one byte range.
// ==========================================
struct Task {
    std::uint64_t id = 0;
    std::size_t file_index = 0;
    std::optional<ByteRange> range;
};

// ==========================================
// Structure: Accumulate task-level row counters
// Method: Separate accepted and policy-skipped malformed records for MPI reduction.
// ==========================================
struct TaskStats {
    std::uint64_t accepted_rows = 0;
    std::uint64_t malformed_rows = 0;
};

// ==========================================
// Function: Broadcast one dynamically sized string
// Method: Send an integer byte count followed by the contiguous character payload.
// ==========================================
void broadcastString(std::string& value, int root_rank) {
    std::string error;
    if (!MPIUtils::broadcastString(value, root_rank, error)) {
        throw std::runtime_error(error);
    }
}

// ==========================================
// Function: Share the input locations and byte-range planning data
// Method: Broadcast the same ordered files and offsets for either catalog
//         adapter, including file sizes only for the byte-range strategy.
// ==========================================
void broadcastInputs(std::vector<InputFile>& inputs, std::vector<std::uint64_t>& file_sizes,
                     ReadStrategy strategy) {
    const auto& mpi = MPIScheduler::state;
    int count = static_cast<int>(inputs.size());
    MPI_Bcast(&count, 1, MPI_INT, 0, mpi.communicator);
    inputs.resize(static_cast<std::size_t>(count));
    constexpr int block = 4096;
    for (int first = 0; first < count;) {
        const int n = std::min(block, count - first);
        std::vector<std::string> paths;
        std::vector<std::uint64_t> positions(2 * n);
        if (mpi.rank == 0) {
            paths.reserve(n);
            for (int i = 0; i < n; ++i) {
                const auto& input = inputs[first + i];
                paths.push_back(input.path.string());
                positions[2 * i] = input.data_offset;
                positions[2 * i + 1] = input.data_line;
            }
        }
        std::string error;
        if (!MPIUtils::broadcastStrings(paths, 0, error)) throw std::runtime_error(error);
        MPI_Bcast(positions.data(), 2 * n, MPI_UINT64_T, 0, mpi.communicator);
        if (mpi.rank != 0) {
            for (int i = 0; i < n; ++i) {
                auto& input = inputs[first + i];
                input.path = std::move(paths[i]);
                input.data_offset = positions[2 * i];
                input.data_line = positions[2 * i + 1];
            }
        }
        first += n;
    }
    if (strategy == ReadStrategy::ByteRanges) {
        file_sizes.resize(static_cast<std::size_t>(count));
        MPI_Bcast(file_sizes.data(), count, MPI_UINT64_T, 0, mpi.communicator);
    }
}

// ==========================================
// Function: Build deterministic read tasks for all input catalogs
// Method: Number whole files in input order, or size byte ranges to expose
//         approximately balanced work to each MPI rank.
// ==========================================
std::vector<Task> buildTasks(const std::vector<InputFile>& metadata,
                             const std::vector<std::uint64_t>& file_sizes,
                             const Options& config,
                             int world_size) {
    std::vector<Task> tasks;
    if (config.read_strategy == ReadStrategy::WholeFiles) {
        tasks.reserve(metadata.size());
        for (std::size_t index = 0; index < metadata.size(); ++index) {
            tasks.push_back({static_cast<std::uint64_t>(index), index, std::nullopt});
        }
        return tasks;
    }

    std::uint64_t total_bytes = 0;
    for (std::size_t index = 0; index < metadata.size(); ++index) {
        const auto& file = metadata[index];
        if (file_sizes[index] < file.data_offset) {
            throw std::runtime_error("catalog ends before its data offset: " + file.path.string());
        }
        const std::uint64_t data_bytes = file_sizes[index] - file.data_offset;
        if (data_bytes > std::numeric_limits<std::uint64_t>::max() - total_bytes) {
            throw std::runtime_error("total catalog byte count exceeds uint64 range");
        }
        total_bytes += data_bytes;
    }
    if (total_bytes == 0) return tasks;

    const auto rank_count = static_cast<std::uint64_t>(world_size);
    const std::uint64_t balanced_bytes = 1 + (total_bytes - 1) / rank_count;
    const std::uint64_t chunk_bytes = std::max<std::uint64_t>(
        1, std::min(config.chunk_bytes, balanced_bytes));

    for (std::size_t file_index = 0; file_index < metadata.size(); ++file_index) {
        const auto end = file_sizes[file_index];
        std::uint64_t begin = metadata[file_index].data_offset;
        while (begin < end) {
            const std::uint64_t remaining = end - begin;
            const std::uint64_t length = std::min(chunk_bytes, remaining);
            tasks.push_back({static_cast<std::uint64_t>(tasks.size()), file_index,
                             ByteRange{begin, begin + length}});
            begin += length;
        }
    }
    return tasks;
}

// ==========================================
// Function: Build one zero-padded per-task staging directory
// Method: Encode the deterministic task identifier so lexical and processing order agree.
// ==========================================
fs::path taskDirectory(const fs::path& staging_directory, std::uint64_t task_id) {
    std::ostringstream name;
    name << "task_" << std::setw(12) << std::setfill('0') << task_id;
    return staging_directory / "shards" / name.str();
}

// ==========================================
// Function: List existing generated tiles in deterministic order
// Method: Inspect only immediate regular files whose basenames match the fixed tile grammar.
// ==========================================
std::vector<fs::path> listExistingTiles(const fs::path& output_directory, const std::string& prefix) {
    std::vector<fs::path> paths;
    if (!fs::exists(output_directory)) {
        return paths;
    }
    for (const fs::directory_entry& entry : fs::directory_iterator(output_directory)) {
        if (entry.is_regular_file()
            && CatalogTileNaming::isTileFilename(entry.path().filename().string(), prefix)) {
            paths.push_back(entry.path());
        }
    }
    std::sort(paths.begin(), paths.end());
    return paths;
}

// ==========================================
// Function: Create one unique staging directory below the output root
// Method: Combine epoch microseconds with the rank-zero process identifier.
// ==========================================
fs::path createStagingDirectory(const Options& options) {
    const auto now = std::chrono::system_clock::now().time_since_epoch();
    const auto microseconds =
        std::chrono::duration_cast<std::chrono::microseconds>(now).count();
    const fs::path staging = options.output_directory
                             / ("." + options.phase + "_staging_"
                                + std::to_string(microseconds) + "_"
                                + std::to_string(getpid()));
    if (!fs::create_directories(staging / "shards")) {
        throw std::runtime_error("cannot create unique staging directory: " + staging.string());
    }
    return staging;
}

// ==========================================
// Function: Publish a complete staged tile set with rollback
// Method: Move old generated tiles into a private backup, atomically rename new files on the
//         same filesystem, and restore the old set if any publication step fails.
// ==========================================
void publishTiles(const fs::path& final_directory,
                  const fs::path& staging_directory,
                  const Options& options) {
    const auto& output_directory = options.output_directory;
    const auto existing = listExistingTiles(output_directory, options.tile_prefix);
    if (!options.overwrite && !existing.empty()) {
        throw std::runtime_error("output directory already contains generated tiles; "
                                 "use --existing overwrite: " + output_directory.string());
    }

    const fs::path backup_directory = staging_directory / "backup";
    std::vector<fs::path> backed_up;
    std::vector<fs::path> published;
    try {
        if (options.overwrite && !existing.empty()) {
            fs::create_directories(backup_directory);
            for (const fs::path& old_path : existing) {
                const fs::path backup_path = backup_directory / old_path.filename();
                fs::rename(old_path, backup_path);
                backed_up.push_back(backup_path);
            }
        }

        std::vector<fs::path> new_tiles;
        for (const fs::directory_entry& entry : fs::directory_iterator(final_directory)) {
            if (entry.is_regular_file()) {
                new_tiles.push_back(entry.path());
            }
        }
        std::sort(new_tiles.begin(), new_tiles.end());
        for (const fs::path& new_path : new_tiles) {
            const fs::path destination = output_directory / new_path.filename();
            if (!options.overwrite && fs::exists(destination)) {
                throw std::runtime_error("output tile appeared during processing: "
                                         + destination.string());
            }
            fs::rename(new_path, destination);
            published.push_back(destination);
        }
    } catch (const std::exception& publication_exception) {
        std::vector<std::string> rollback_errors;
        for (const fs::path& path : published) {
            std::error_code remove_error;
            fs::remove(path, remove_error);
            if (remove_error) {
                rollback_errors.push_back(
                    "cannot remove partially published tile " + path.string()
                    + ": " + remove_error.message());
            }
        }
        for (const fs::path& backup_path : backed_up) {
            std::error_code restore_error;
            fs::rename(backup_path, output_directory / backup_path.filename(), restore_error);
            if (restore_error) {
                rollback_errors.push_back(
                    "cannot restore backup tile " + backup_path.string()
                    + ": " + restore_error.message());
            }
        }
        if (!rollback_errors.empty()) {
            std::ostringstream message;
            message << "publication failed: " << publication_exception.what()
                    << "; rollback was incomplete";
            for (const std::string& rollback_error : rollback_errors) {
                message << "; " << rollback_error;
            }
            throw std::runtime_error(message.str());
        }
        throw;
    }
}

// ==========================================
// Function: Convert one double to a monotonic IEEE-754 key
// Method: Complement negative bit patterns and set the positive sign offset so
//         unsigned key distance equals representable-step distance.
// ==========================================
std::uint64_t orderedDoubleKey(double value) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    constexpr std::uint64_t kSignBit = UINT64_C(1) << 63;
    return (bits & kSignBit) != 0 ? ~bits : bits | kSignBit;
}

// ==========================================
// Function: Measure representable double-key separation
// Method: Subtract monotonic unsigned keys in sorted order without signed
//         overflow or a decimal tolerance.
// ==========================================
std::uint64_t ulpDistance(double first, double second) {
    const std::uint64_t first_key = orderedDoubleKey(first);
    const std::uint64_t second_key = orderedDoubleKey(second);
    return first_key > second_key ? first_key - second_key
                                  : second_key - first_key;
}

// ==========================================
// Function: Test the frozen coordinate duplicate predicate
// Method: Require both RA and Dec to differ by at most one representable
//         double step, including exact equality.
// ==========================================
bool isDuplicate(const Record& first, const Record& second) {
    return ulpDistance(first.ra, second.ra) <= 1
           && ulpDistance(first.dec, second.dec) <= 1;
}

// ==========================================
// Function: Test whether a sorted key group has a one-step neighbor
// Method: Lower-bound the candidate and inspect only that position and its
//         predecessor, which are sufficient for a sorted one-dimensional set.
// ==========================================
bool containsNearKey(const std::vector<std::uint64_t>& keys,
                     std::uint64_t candidate) {
    const auto position = std::lower_bound(keys.begin(), keys.end(), candidate);
    if (position != keys.end()) {
        const std::uint64_t distance =
            *position > candidate ? *position - candidate
                                  : candidate - *position;
        if (distance <= 1) {
            return true;
        }
    }
    if (position != keys.begin()) {
        const std::uint64_t previous = *(position - 1);
        const std::uint64_t distance =
            previous > candidate ? previous - candidate
                                 : candidate - previous;
        return distance <= 1;
    }
    return false;
}

// ==========================================
// Function: Encode one validated pair of lower tile bounds
// Method: Convert RA [0,359] and Dec [-90,89] to the shared Dec-major tile id.
// ==========================================
std::uint32_t tileIdFromLower(int ra_lower, int dec_lower) {
    return static_cast<std::uint32_t>(
        (dec_lower + 90) * kRaTileCount + ra_lower);
}

// ==========================================
// Function: Wrap one RA lower bound into the 360-tile circle
// Method: Apply integer modulo with a positive correction for the 359/0 edge.
// ==========================================
int wrapRaLower(int lower) {
    int wrapped = lower % kRaTileCount;
    if (wrapped < 0) {
        wrapped += kRaTileCount;
    }
    return wrapped;
}

// ==========================================
// Function: Find neighboring tile ids within one coordinate ULP
// Method: Tile nextafter values in both directions, combine changed RA and Dec
//         lower bounds, wrap RA, and return up to three distinct neighbors.
// ==========================================
std::vector<std::uint32_t> neighboringTileIds(const Record& record, std::uint32_t tile_id) {
    const int primary_ra = static_cast<int>(tile_id % kRaTileCount);
    const int primary_dec =
        static_cast<int>(tile_id / kRaTileCount) - 90;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const int ra_below = static_cast<int>(std::floor(std::nextafter(record.ra, -infinity)));
    const int ra_above = static_cast<int>(std::floor(std::nextafter(record.ra, infinity)));
    const int dec_below = std::max(-90, static_cast<int>(std::floor(std::nextafter(record.dec, -infinity))));
    const int dec_above = std::min(89, static_cast<int>(std::floor(std::nextafter(record.dec, infinity))));
    if (primary_ra == ra_below && primary_ra == ra_above
        && primary_dec == dec_below && primary_dec == dec_above) return {};

    std::array<int, 3> ra_lowers{primary_ra, wrapRaLower(ra_below), wrapRaLower(ra_above)};
    std::array<int, 3> dec_lowers{primary_dec, std::min(89, dec_below), dec_above};
    std::sort(ra_lowers.begin(), ra_lowers.end());
    const auto ra_end = std::unique(ra_lowers.begin(), ra_lowers.end());
    std::sort(dec_lowers.begin(), dec_lowers.end());
    const auto dec_end = std::unique(dec_lowers.begin(), dec_lowers.end());

    std::vector<std::uint32_t> neighbors;
    for (auto dec = dec_lowers.begin(); dec != dec_end; ++dec) {
        for (auto ra = ra_lowers.begin(); ra != ra_end; ++ra) {
            const auto candidate = tileIdFromLower(*ra, *dec);
            if (candidate != tile_id && candidate < kTileCount) {
                neighbors.push_back(candidate);
            }
        }
    }
    return neighbors;
}

// ==========================================
// Function: Assign a parsed row to its one-degree tile
// Method: Validate the physical domain, wrap RA=360, and include Dec=90
//         in the last declination band.
// ==========================================
std::uint32_t assignTile(Row& row) {
    if (!(row.ra >= 0.0 && row.ra <= 360.0)) {
        throw std::runtime_error("right ascension is outside [0, 360] degrees: "
                                 + std::to_string(row.ra));
    }
    if (!(row.dec >= -90.0 && row.dec <= 90.0)) {
        throw std::runtime_error("declination is outside [-90, 90] degrees: "
                                 + std::to_string(row.dec));
    }
    if (row.ra == 360.0) row.ra = 0.0;
    const int ra = static_cast<int>(std::floor(row.ra));
    const int dec = std::min(89, static_cast<int>(std::floor(row.dec)));
    return tileIdFromLower(ra, dec);
}

// ==========================================
// Function: Name a tile using the calling phase's output prefix
// Method: Decode the shared Dec-major tile ID into its two degree bounds.
// ==========================================
std::string tileName(const Options& options, std::uint32_t tile) {
    return CatalogTileNaming::tileFilename(options.tile_prefix, tile % kRaTileCount,
                                           static_cast<int>(tile / kRaTileCount) - 90);
}

// ==========================================
// Function: Flush a bounded batch of projected rows to private read shards
// Method: Prefix each text row with its binary coordinate key so projection
//         can omit or reorder the coordinate columns.
// ==========================================
void appendTaskShards(const fs::path& directory, const Options& options,
                      const std::map<std::uint32_t, std::vector<Row>>& grouped_rows) {
    if (grouped_rows.empty()) return;
    fs::create_directories(directory);
    for (const auto& [tile, rows] : grouped_rows) {
        const auto path = directory / (tileName(options, tile) + ".part");
        std::ofstream output(path, std::ios::binary | std::ios::app);
        if (!output) throw std::runtime_error("cannot open shard: " + path.string());
        for (const auto& row : rows) {
            const double coordinates[] = {row.ra, row.dec};
            output.write(reinterpret_cast<const char*>(coordinates), sizeof(coordinates));
            output << row.text << '\n';
        }
        output.close();
        if (!output) throw std::runtime_error("cannot write shard: " + path.string());
    }
}

// ==========================================
// Function: Read one aligned byte range or a whole catalog
// Method: Call the phase's row parser and stream bounded batches into its
//         private staging directory.
// ==========================================
TaskStats processTask(const Task& task, const InputFile& file, const Options& options,
                      const ParseRow& parse_row, const fs::path& staging) {
    std::ifstream input(file.path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open input catalog: " + file.path.string());
    if (task.range && task.range->begin > file.data_offset) {
        input.seekg(static_cast<std::streamoff>(task.range->begin - 1));
        char previous = '\0';
        if (!input.get(previous)) {
            throw std::runtime_error("cannot align byte range in " + file.path.string());
        }
        if (previous != '\n') {
            std::string partial;
            std::getline(input, partial);
            if (input.eof() && !input.bad()) return {};
        }
    } else {
        input.seekg(static_cast<std::streamoff>(file.data_offset));
    }
    if (!input.good()) throw std::runtime_error("cannot seek catalog: " + file.path.string());

    const auto directory = taskDirectory(staging, task.id);
    TaskStats stats;
    std::map<std::uint32_t, std::vector<Row>> grouped_rows;
    std::uint64_t buffered_bytes = 0;
    std::uint64_t next_line = file.data_line;
    std::string line;
    while (true) {
        std::streamoff position = 0;
        if (task.range) {
            position = input.tellg();
            if (position < 0 || static_cast<std::uint64_t>(position) >= task.range->end) break;
        }
        if (!std::getline(input, line)) break;
        const auto line_number = next_line++;
        Row row;
        std::uint32_t tile = 0;
        try {
            if (!parse_row(task.file_index, line_number, line, row)) continue;
            tile = assignTile(row);
        } catch (const std::exception& exception) {
            if (!options.skip_malformed) {
                const std::string location = task.range
                    ? " at byte " + std::to_string(position)
                    : " at line " + std::to_string(line_number);
                throw std::runtime_error(file.path.string() + location + ": " + exception.what());
            }
            ++stats.malformed_rows;
            continue;
        }
        const std::uint64_t row_bytes = 2 * sizeof(double) + row.text.size() + 1;
        grouped_rows[tile].push_back(std::move(row));
        ++stats.accepted_rows;
        if (row_bytes >= options.chunk_bytes - buffered_bytes) {
            appendTaskShards(directory, options, grouped_rows);
            grouped_rows.clear();
            buffered_bytes = 0;
        } else {
            buffered_bytes += row_bytes;
        }
    }
    if (input.bad() || (input.fail() && !input.eof())) {
        throw std::runtime_error("cannot read input catalog: " + file.path.string());
    }
    appendTaskShards(directory, options, grouped_rows);
    return stats;
}

// ==========================================
// Function: Sort and remove duplicates inside one tile
// Method: Apply Gaia's ordered RA and Dec keys and one-ULP lookup. Use input
//         ordinal to resolve identical coordinates with different payloads.
// ==========================================
void deduplicateTile(std::vector<Record>& rows) {
    std::sort(rows.begin(), rows.end(), [](const Record& first, const Record& second) {
        const auto first_ra = orderedDoubleKey(first.ra);
        const auto second_ra = orderedDoubleKey(second.ra);
        if (first_ra != second_ra) return first_ra < second_ra;
        const auto first_dec = orderedDoubleKey(first.dec);
        const auto second_dec = orderedDoubleKey(second.dec);
        if (first_dec != second_dec) return first_dec < second_dec;
        return first.ordinal < second.ordinal;
    });
    if (rows.empty()) return;
    auto current_ra = orderedDoubleKey(rows.front().ra);
    std::vector<std::uint64_t> current_dec_keys;
    std::vector<std::uint64_t> previous_dec_keys;
    std::size_t retained = 0;
    for (const auto& row : rows) {
        const auto ra = orderedDoubleKey(row.ra);
        const auto dec = orderedDoubleKey(row.dec);
        if (ra != current_ra) {
            previous_dec_keys.swap(current_dec_keys);
            current_dec_keys.clear();
            if (ra - current_ra > 1) previous_dec_keys.clear();
            current_ra = ra;
        }
        if (containsNearKey(current_dec_keys, dec)
            || containsNearKey(previous_dec_keys, dec)) continue;
        current_dec_keys.push_back(dec);
        rows[retained++] = row;
    }
    rows.resize(retained);
}

// ==========================================
// Structure: Index read-task shards by tile
// Method: Store compact tile IDs and input-ordered shard IDs with flat offsets.
// ==========================================
struct TilePlan {
    std::vector<std::uint32_t> tiles;
    std::vector<std::uint64_t> offsets{0};
    std::vector<std::uint64_t> task_ids;
};

// ==========================================
// Function: Index all staged tile shards in read order
// Method: Validate the staged names and record only the task IDs contributing
//         to each nonempty tile.
// ==========================================
TilePlan buildTilePlan(const std::vector<Task>& tasks, const fs::path& staging,
                       const Options& options) {
    std::map<std::uint32_t, std::vector<std::uint64_t>> by_tile;
    for (const auto& task : tasks) {
        const auto directory = taskDirectory(staging, task.id);
        if (!fs::exists(directory)) continue;
        for (const auto& entry : fs::directory_iterator(directory)) {
            if (!entry.is_regular_file()) continue;
            const auto path = entry.path().filename();
            const std::string name = path.stem().string();
            if (path.extension() != ".part"
                || !CatalogTileNaming::isTileFilename(name, options.tile_prefix)) {
                throw std::runtime_error("invalid staged shard name: " + path.string());
            }
            const auto suffix = name.substr(options.tile_prefix.size());
            const int ra = std::stoi(suffix.substr(3, 3));
            const int dec = std::stoi(suffix.substr(16, 2)) * (suffix[15] == 'm' ? -1 : 1);
            const auto tile = tileIdFromLower(ra, dec);
            if (ra >= kRaTileCount || dec < -90 || dec >= 90 || name != tileName(options, tile)) {
                throw std::runtime_error("invalid staged tile coordinates: " + path.string());
            }
            by_tile[tile].push_back(task.id);
        }
    }
    if (by_tile.empty() && !options.allow_empty) {
        throw std::runtime_error("no valid catalog rows were available to publish");
    }
    TilePlan plan;
    for (const auto& [tile, ids] : by_tile) {
        plan.tiles.push_back(tile);
        plan.task_ids.insert(plan.task_ids.end(), ids.begin(), ids.end());
        plan.offsets.push_back(plan.task_ids.size());
    }
    return plan;
}

// ==========================================
// Function: Broadcast the merge plan
// Method: Send one compact index for each tile and batch shard IDs within
//         MPI's int element-count limit.
// ==========================================
void broadcastTilePlan(TilePlan& plan) {
    const auto& mpi = MPIScheduler::state;
    int count = static_cast<int>(plan.tiles.size());
    MPI_Bcast(&count, 1, MPI_INT, 0, mpi.communicator);
    plan.tiles.resize(static_cast<std::size_t>(count));
    plan.offsets.resize(static_cast<std::size_t>(count) + 1);
    MPI_Bcast(plan.tiles.data(), count, MPI_UINT32_T, 0, mpi.communicator);
    MPI_Bcast(plan.offsets.data(), count + 1, MPI_UINT64_T, 0, mpi.communicator);
    plan.task_ids.resize(plan.offsets.back());
    const auto max_count = static_cast<std::size_t>(std::numeric_limits<int>::max());
    for (std::size_t offset = 0; offset < plan.task_ids.size();) {
        const auto count = std::min(max_count, plan.task_ids.size() - offset);
        MPI_Bcast(plan.task_ids.data() + offset, static_cast<int>(count), MPI_UINT64_T,
                  0, mpi.communicator);
        offset += count;
    }
}

// ==========================================
// Function: Visit each staged record of one tile in input order
// Method: Read coordinate keys and projected payloads together, assigning the
//         same ordinal during deduplication and final merge.
// ==========================================
template <typename Visit>
void visitTileRows(const TilePlan& plan, std::size_t index, const Options& options,
                   const fs::path& staging, Visit visit) {
    const auto name = tileName(options, plan.tiles[index]) + ".part";
    std::uint64_t ordinal = 0;
    std::string text;
    for (auto entry = plan.offsets[index]; entry < plan.offsets[index + 1]; ++entry) {
        const auto path = taskDirectory(staging, plan.task_ids[entry]) / name;
        std::ifstream input(path, std::ios::binary);
        if (!input) throw std::runtime_error("cannot open shard: " + path.string());
        double coordinates[2];
        while (input.read(reinterpret_cast<char*>(coordinates), sizeof(coordinates))) {
            if (!std::getline(input, text) || input.eof()) {
                throw std::runtime_error("incomplete staged row: " + path.string());
            }
            visit(Record{coordinates[0], coordinates[1], ordinal++}, text);
        }
        if (!input.eof() || input.bad() || input.gcount() != 0) {
            throw std::runtime_error("cannot read complete shard: " + path.string());
        }
    }
}

// ==========================================
// Function: Name the temporary coordinate index for a tile
// Method: Key the index by its numeric tile ID inside this run's staging root.
// ==========================================
fs::path indexPath(const fs::path& staging, std::uint32_t tile) {
    return staging / "index" / std::to_string(tile);
}

// ==========================================
// Function: Read a counted vector of coordinate records
// Method: Require complete data from the worker-written binary index.
// ==========================================
std::vector<Record> readIndexRecords(std::ifstream& input, const fs::path& path,
                                     std::uint64_t count) {
    const auto max_bytes = static_cast<std::uint64_t>(std::numeric_limits<std::streamsize>::max());
    if (count > max_bytes / sizeof(Record) || count > std::vector<Record>().max_size()) {
        throw std::runtime_error("invalid record count in tile index: " + path.string());
    }
    std::vector<Record> records(static_cast<std::size_t>(count));
    if (count != 0 && !input.read(reinterpret_cast<char*>(records.data()),
                                  static_cast<std::streamsize>(count * sizeof(Record)))) {
        throw std::runtime_error("cannot read complete tile index: " + path.string());
    }
    return records;
}

// ==========================================
// Function: Deduplicate one tile and stage its retained coordinate index
// Method: Write boundary coordinates first so neighboring workers read only
//         the portion needed for cross-tile duplicate detection.
// ==========================================
void prepareTile(const TilePlan& plan, std::size_t index, const Options& options,
                 const fs::path& staging) {
    std::vector<Record> rows;
    visitTileRows(plan, index, options, staging,
                  [&](const Record& row, const std::string&) { rows.push_back(row); });
    deduplicateTile(rows);
    const auto tile = plan.tiles[index];
    std::vector<Record> edges;
    for (const auto& row : rows) {
        if (!neighboringTileIds(row, tile).empty()) edges.push_back(row);
    }

    const auto path = indexPath(staging, tile);
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    const std::uint64_t counts[] = {edges.size(), rows.size()};
    output.write(reinterpret_cast<const char*>(counts), sizeof(counts));
    if (!edges.empty()) {
        output.write(reinterpret_cast<const char*>(edges.data()), edges.size() * sizeof(Record));
    }
    if (!rows.empty()) {
        output.write(reinterpret_cast<const char*>(rows.data()), rows.size() * sizeof(Record));
    }
    output.close();
    if (!output) throw std::runtime_error("cannot write tile index: " + path.string());
}

// ==========================================
// Function: Load local survivors or a neighboring tile's edge candidates
// Method: Seek past the boundary section for local rows and read just that
//         section when testing a neighbor.
// ==========================================
std::vector<Record> loadTileIndex(const fs::path& path, bool edges_only) {
    std::ifstream input(path, std::ios::binary);
    std::uint64_t counts[2];
    if (!input.read(reinterpret_cast<char*>(counts), sizeof(counts))) {
        throw std::runtime_error("cannot read tile index header: " + path.string());
    }
    if (edges_only) return readIndexRecords(input, path, counts[0]);
    if (counts[0] > static_cast<std::uint64_t>(std::numeric_limits<std::streamoff>::max())
                     / sizeof(Record)) {
        throw std::runtime_error("invalid boundary count in tile index: " + path.string());
    }
    input.seekg(static_cast<std::streamoff>(counts[0] * sizeof(Record)), std::ios::cur);
    if (!input) throw std::runtime_error("cannot seek tile index: " + path.string());
    return readIndexRecords(input, path, counts[1]);
}

// ==========================================
// Function: Drop rows superseded by canonical coordinates across boundaries
// Method: Compare only prefiltered edge candidates from neighbors, using
//         Gaia's coordinate and tile tie-break order.
// ==========================================
void removeBoundaryDuplicates(const TilePlan& plan, std::uint32_t tile,
                              const fs::path& staging, std::vector<Record>& rows) {
    const int ra = static_cast<int>(tile % kRaTileCount);
    const int dec = static_cast<int>(tile / kRaTileCount) - 90;
    std::vector<bool> removed(rows.size(), false);
    for (int neighbor_dec = std::max(-90, dec - 1); neighbor_dec <= std::min(89, dec + 1);
         ++neighbor_dec) {
        for (int neighbor_ra = ra - 1; neighbor_ra <= ra + 1; ++neighbor_ra) {
            const auto neighbor = tileIdFromLower(wrapRaLower(neighbor_ra), neighbor_dec);
            if (tile == neighbor || !std::binary_search(plan.tiles.begin(), plan.tiles.end(), neighbor)) {
                continue;
            }
            for (const auto& candidate : loadTileIndex(indexPath(staging, neighbor), true)) {
                const auto targets = neighboringTileIds(candidate, neighbor);
                if (!std::binary_search(targets.begin(), targets.end(), tile)) continue;
                const auto ra_key = orderedDoubleKey(candidate.ra);
                auto row = std::lower_bound(rows.begin(), rows.end(), ra_key,
                    [](const Record& row, std::uint64_t key) { return orderedDoubleKey(row.ra) < key; });
                for (; row != rows.end() && orderedDoubleKey(row->ra) - ra_key <= 1; ++row) {
                    if (!isDuplicate(*row, candidate)) continue;
                    const auto candidate_key = std::make_pair(ra_key, orderedDoubleKey(candidate.dec));
                    const auto row_key = std::make_pair(orderedDoubleKey(row->ra), orderedDoubleKey(row->dec));
                    if (candidate_key < row_key || (candidate_key == row_key && neighbor < tile)) {
                        removed[static_cast<std::size_t>(row - rows.begin())] = true;
                    }
                }
            }
        }
    }
    std::size_t retained = 0;
    for (std::size_t index = 0; index < rows.size(); ++index) {
        if (!removed[index]) rows[retained++] = rows[index];
    }
    rows.resize(retained);
}

// ==========================================
// Function: Merge one tile's retained records into its staged output file
// Method: Write Gaia coordinates in coordinate order or projected rows in
//         original input order, preserving the selected full row.
// ==========================================
std::uint64_t mergeTile(const TilePlan& plan, std::size_t index, const Options& options,
                        const fs::path& staging, const std::string& header) {
    const auto tile = plan.tiles[index];
    auto rows = loadTileIndex(indexPath(staging, tile), false);
    removeBoundaryDuplicates(plan, tile, staging, rows);
    if (rows.empty()) return 0;
    const auto path = staging / "final" / tileName(options, tile);
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) throw std::runtime_error("cannot create staged tile: " + path.string());
    output << header << '\n';
    if (options.output_rows == OutputRows::Coordinates) {
        output << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const auto& row : rows) output << row.ra << "    " << row.dec << '\n';
    } else {
        std::sort(rows.begin(), rows.end(), [](const Record& a, const Record& b) {
            return a.ordinal < b.ordinal;
        });
        auto next = rows.begin();
        visitTileRows(plan, index, options, staging, [&](const Record& row, const std::string& text) {
            if (next != rows.end() && row.ordinal == next->ordinal) {
                output << text << '\n';
                ++next;
            }
        });
        if (next != rows.end()) throw std::runtime_error("staged rows changed during merge: " + path.string());
    }
    output.close();
    if (!output) throw std::runtime_error("cannot finalize staged tile: " + path.string());
    return rows.size();
}

// ==========================================
// Function: Run a distributed tile pass with collective error handling
// Method: Finish the scheduler protocol before reporting a worker's failure.
// ==========================================
template <typename Operation>
bool runTileJobs(std::size_t count, const std::string& phase, Operation operation) {
    bool local_ok = true;
    std::string error;
    MPIScheduler::distribute(static_cast<int>(count), [&](int job) {
        if (!local_ok) return;
        try {
            operation(static_cast<std::size_t>(job - 1));
        } catch (const std::exception& exception) {
            local_ok = false;
            error = exception.what();
        }
    }, phase);
    return collectiveSuccess(local_ok, phase, error);
}

}  // namespace

// ==========================================
// Function: Report rank-local failures and agree on the collective outcome
// Method: Reduce success first and gather diagnostics only when needed.
// ==========================================
bool collectiveSuccess(bool local_ok, const std::string& phase, const std::string& local_error) {
    const auto& mpi = MPIScheduler::state;
    bool global_ok = false;
    std::string error;
    if (!MPIUtils::allRanksSucceeded(local_ok, global_ok, error)) {
        if (mpi.rank == 0) std::cerr << phase << ": " << error << '\n';
        return false;
    }
    if (!global_ok) {
        for (int rank = 0; rank < mpi.size; ++rank) {
            std::string message = mpi.rank == rank ? local_error : std::string{};
            broadcastString(message, rank);
            if (mpi.rank == 0 && !message.empty()) {
                std::cerr << phase << " rank " << rank << ": " << message << '\n';
            }
        }
    }
    return global_ok;
}

// ==========================================
// Function: Read, deduplicate, and publish one catalog's sky tiles
// Method: Reuse extcat's read strategies, deterministic shard ordering,
//         dynamic tile jobs and transactional publication for both adapters.
// ==========================================
int run(const Options& options, std::vector<InputFile> inputs, const ParseRow& parse_row) {
    const auto& mpi = MPIScheduler::state;
    std::vector<std::uint64_t> file_sizes;
    bool local_ok = true;
    std::string error;
    try {
        if (options.read_strategy != ReadStrategy::ByteRanges
            && options.read_strategy != ReadStrategy::WholeFiles) {
            throw std::runtime_error("read strategy must be 1 or 2");
        }
        if (options.chunk_bytes == 0) throw std::runtime_error("chunk byte size must be positive");
        if (mpi.rank == 0) {
            if (inputs.empty() || inputs.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
                throw std::runtime_error("input file count must be positive and fit in an MPI int");
            }
            if (!options.overwrite && !listExistingTiles(options.output_directory, options.tile_prefix).empty()) {
                throw std::runtime_error("output directory already contains generated tiles: "
                                         + options.output_directory.string());
            }
            if (options.read_strategy == ReadStrategy::ByteRanges) {
                file_sizes.reserve(inputs.size());
                for (const auto& file : inputs) file_sizes.push_back(fs::file_size(file.path));
            }
        }
    } catch (const std::exception& exception) {
        local_ok = false;
        error = exception.what();
    }
    if (!collectiveSuccess(local_ok, options.phase + " preparation", error)) return 2;

    broadcastInputs(inputs, file_sizes, options.read_strategy);
    std::vector<Task> tasks;
    fs::path staging;
    try {
        tasks = buildTasks(inputs, file_sizes, options, mpi.size);
        if (mpi.rank == 0) staging = createStagingDirectory(options);
    } catch (const std::exception& exception) {
        local_ok = false;
        error = exception.what();
    }
    if (!collectiveSuccess(local_ok, options.phase + " read plan", error)) {
        if (mpi.rank == 0 && !staging.empty()) {
            std::error_code cleanup_error;
            fs::remove_all(staging, cleanup_error);
        }
        return 2;
    }
    std::string staging_text = staging.string();
    broadcastString(staging_text, 0);
    staging = staging_text;

    TaskStats stats;
    const auto read = [&](std::size_t index) {
        if (!local_ok) return;
        try {
            const Task& task = tasks[index];
            const auto result = processTask(task, inputs[task.file_index], options, parse_row, staging);
            stats.accepted_rows += result.accepted_rows;
            stats.malformed_rows += result.malformed_rows;
        } catch (const std::exception& exception) {
            local_ok = false;
            error = exception.what();
        }
    };
    if (options.read_strategy == ReadStrategy::WholeFiles) {
        MPIScheduler::distribute(static_cast<int>(tasks.size()), [&](int job) {
            read(static_cast<std::size_t>(job - 1));
        }, options.phase + " read catalogs");
    } else {
        for (std::size_t index = mpi.rank; index < tasks.size() && local_ok; index += mpi.size) {
            read(index);
        }
    }
    if (!collectiveSuccess(local_ok, options.phase + " read", error)) {
        if (mpi.rank == 0) {
            std::error_code cleanup_error;
            fs::remove_all(staging, cleanup_error);
        }
        return 1;
    }

    TilePlan plan;
    if (mpi.rank == 0) {
        try {
            plan = buildTilePlan(tasks, staging, options);
            fs::create_directories(staging / "index");
            fs::create_directories(staging / "final");
        } catch (const std::exception& exception) {
            local_ok = false;
            error = exception.what();
        }
    }
    const auto merge_failed = [&] {
        if (mpi.rank == 0) {
            std::cerr << options.phase << " merge failed, staging retained at " << staging << '\n';
        }
        return 1;
    };
    if (!collectiveSuccess(local_ok, options.phase + " tile plan", error)) return merge_failed();
    broadcastTilePlan(plan);
    if (!runTileJobs(plan.tiles.size(), options.phase + " deduplicate tiles", [&](std::size_t index) {
            prepareTile(plan, index, options, staging);
        })) return merge_failed();

    std::string header = options.header;
    broadcastString(header, 0);
    std::uint64_t kept = 0, tiles = 0;
    if (!runTileJobs(plan.tiles.size(), options.phase + " merge tiles", [&](std::size_t index) {
            const auto rows = mergeTile(plan, index, options, staging, header);
            kept += rows;
            if (rows != 0) ++tiles;
        })) return merge_failed();

    if (mpi.rank == 0) {
        try {
            publishTiles(staging / "final", staging, options);
            fs::remove_all(staging);
        } catch (const std::exception& exception) {
            local_ok = false;
            error = std::string(exception.what()) + ", staging retained at " + staging.string();
        }
    }
    if (!collectiveSuccess(local_ok, options.phase + " publication", error)) return 1;

    const std::uint64_t counts[] = {stats.accepted_rows, stats.malformed_rows, kept, tiles};
    std::uint64_t totals[4]{};
    MPI_Reduce(counts, totals, 4, MPI_UINT64_T, MPI_SUM, 0, mpi.communicator);
    if (mpi.rank == 0) {
        std::cout << options.phase << " completed: files=" << inputs.size()
                  << " tasks=" << tasks.size()
                  << " read_strategy=" << static_cast<int>(options.read_strategy)
                  << " accepted_rows=" << totals[0]
                  << " skipped_malformed_rows=" << totals[1]
                  << " unique_rows=" << totals[2]
                  << " duplicate_rows=" << totals[0] - totals[2]
                  << " tiles=" << totals[3]
                  << " output=" << options.output_directory << '\n';
    }
    return 0;
}

}  // namespace CatalogTilePipeline
