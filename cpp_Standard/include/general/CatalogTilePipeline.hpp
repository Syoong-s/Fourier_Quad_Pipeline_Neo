#ifndef GENERAL_CATALOG_TILE_PIPELINE_HPP
#define GENERAL_CATALOG_TILE_PIPELINE_HPP

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace CatalogTilePipeline {

enum class ReadStrategy { ByteRanges = 1, WholeFiles = 2 };
enum class OutputRows { Projected, Coordinates };

// ==========================================
// Structure: Locate the first data record in one input file
// Method: Retain the byte and line positions needed by both read strategies.
// ==========================================
struct InputFile {
    std::filesystem::path path;
    std::uint64_t data_offset = 0;
    std::uint64_t data_line = 1;
};

// ==========================================
// Structure: Carry a parsed sky position and its projected output row
// Method: Keep the original projection available after coordinate deduplication.
// ==========================================
struct Row {
    double ra = 0;
    double dec = 0;
    std::string text;
};

// ==========================================
// Structure: Configure the common MPI catalog tiler
// Method: Select the task strategy and output contract for the calling phase.
// ==========================================
struct Options {
    std::string phase;
    std::filesystem::path output_directory;
    std::string tile_prefix;
    std::string header;  // Supplied on rank zero.
    ReadStrategy read_strategy = ReadStrategy::WholeFiles;
    OutputRows output_rows = OutputRows::Projected;
    std::uint64_t chunk_bytes = 64ULL * 1024ULL * 1024ULL;
    bool skip_malformed = false;
    bool overwrite = false;
    bool allow_empty = false;
};

// The adapter returns false for deliberately skipped records and throws for
// malformed records handled by the selected policy.
using ParseRow = std::function<bool(std::size_t, std::uint64_t, const std::string&, Row&)>;

// ==========================================
// Function: Report rank-local errors and agree on the outcome
// Method: Reduce success flags and print gathered diagnostics from rank zero.
// ==========================================
bool collectiveSuccess(bool local_ok, const std::string& phase, const std::string& local_error);

// ==========================================
// Function: Build deterministic one-degree catalog tiles
// Method: Share rank zero's input descriptors, stage projected rows, apply
//         coordinate deduplication, and dynamically merge the retained records.
// ==========================================
int run(const Options& options, std::vector<InputFile> inputs, const ParseRow& parse_row);

}  // namespace CatalogTilePipeline

#endif
