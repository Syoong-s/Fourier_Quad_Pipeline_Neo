#include "process_astrocat/process_astrocat.hpp"

#include "general/CatalogTilePipeline.hpp"
#include "general/MPIScheduler.hpp"
#include "general/PathUtils.hpp"
#include "pathconfig.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

// ==========================================
// Function: Discover raw Gaia catalogs on rank zero
// Method: Select direct regular children only, normalize their absolute paths,
//         sort lexically, and reject an empty or int-oversized job list.
// ==========================================
bool discoverInputFiles(const ProcessAstrocat::Config& config,
                        std::vector<std::string>& catalog_paths,
                        std::string& error) {
    std::error_code filesystem_error;
    if (!fs::is_directory(config.input_directory, filesystem_error)
        || filesystem_error) {
        error = "process_astrocat input is not a readable directory: "
                + config.input_directory.string();
        return false;
    }
    catalog_paths.clear();
    for (fs::directory_iterator iterator(config.input_directory,
                                         filesystem_error);
         !filesystem_error && iterator != fs::directory_iterator();
         iterator.increment(filesystem_error)) {
        const fs::directory_entry& entry = *iterator;
        std::error_code type_error;
        if (entry.is_regular_file(type_error) && !type_error) {
            catalog_paths.push_back(
                PathUtils::normalizedAbsolute(entry.path()).string());
        }
    }
    if (filesystem_error) {
        error = "cannot scan process_astrocat input directory: "
                + filesystem_error.message();
        return false;
    }
    std::sort(catalog_paths.begin(), catalog_paths.end());
    if (catalog_paths.empty()) {
        error = "process_astrocat found no regular input files";
        return false;
    }
    if (catalog_paths.size()
        > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        error = "process_astrocat input file count exceeds MPI scheduler capacity";
        return false;
    }
    error.clear();
    return true;
}

// ==========================================
// Function: Locate Gaia data after its optional first-line header
// Method: Count the physical bytes of that line, including its newline
//         when present, so every read strategy starts at the same position.
// ==========================================
CatalogTilePipeline::InputFile inspectInput(const std::string& path, bool skip_header) {
    CatalogTilePipeline::InputFile file{path};
    if (!skip_header) return file;

    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open raw Gaia catalog: " + path);
    std::string header;
    if (std::getline(input, header)) {
        file.data_offset = header.size() + (input.eof() ? 0 : 1);
        file.data_line = 2;
    }
    if (input.bad() || (input.fail() && !input.eof())) {
        throw std::runtime_error("cannot read raw Gaia catalog header: " + path);
    }
    return file;
}

}  // namespace

namespace ProcessAstrocat {

// ==========================================
// Function: Validate the independent Gaia input and output roots
// Method: Normalize paths and reject any nesting before discovery.
// ==========================================
void normalizeAndValidateConfig(Config& config) {
    if (config.input_directory.empty()) {
        throw std::invalid_argument(
            "process_astrocat input directory must not be empty");
    }
    if (config.output_directory.empty()) {
        throw std::invalid_argument(
            "process_astrocat output directory must not be empty");
    }
    config.input_directory =
        PathUtils::normalizedAbsolute(config.input_directory);
    config.output_directory =
        PathUtils::normalizedAbsolute(config.output_directory);
    if (config.input_directory == config.output_directory
        || PathUtils::isPathWithin(config.output_directory,
                                   config.input_directory)
        || PathUtils::isPathWithin(config.input_directory,
                                   config.output_directory)) {
        throw std::invalid_argument(
            "process_astrocat input and output directories must not overlap");
    }
}

}  // namespace ProcessAstrocat

// ==========================================
// Function: Adapt two-column Gaia catalogs to the shared MPI tiler
// Method: Keep Gaia's file discovery and header handling, then run the common
//         read strategy and produce coordinate-sorted one-degree tiles.
// ==========================================
int process_astrocat(ProcessAstrocat::Config config) {
    bool local_ok = true;
    std::string error;
    try {
        ProcessAstrocat::normalizeAndValidateConfig(config);
    } catch (const std::exception& exception) {
        local_ok = false;
        error = exception.what();
    }
    if (!CatalogTilePipeline::collectiveSuccess(local_ok, "process_astrocat configuration", error)) return 1;

    std::vector<CatalogTilePipeline::InputFile> inputs;
    if (MPIScheduler::state.rank == 0) {
        try {
            std::vector<std::string> paths;
            local_ok = discoverInputFiles(config, paths, error);
            if (local_ok) {
                inputs.reserve(paths.size());
                for (const auto& path : paths) inputs.push_back(inspectInput(path, !config.add_header));
            }
        } catch (const std::exception& exception) {
            local_ok = false;
            error = exception.what();
        }
    }
    if (!CatalogTilePipeline::collectiveSuccess(local_ok, "process_astrocat discovery", error)) return 1;

    CatalogTilePipeline::Options options;
    options.phase = "process_astrocat";
    options.output_directory = config.output_directory;
    options.tile_prefix = AstroCatConfig::ASTROMETRY_TILE_PREFIX;
    options.header = "RA    DEC";
    options.read_strategy = config.read_strategy;
    options.output_rows = CatalogTilePipeline::OutputRows::Coordinates;
    options.skip_malformed = true;
    options.allow_empty = true;
    options.overwrite = config.existing_policy == ProcessAstrocat::ExistingPolicy::Overwrite;

    const int result = CatalogTilePipeline::run(options, std::move(inputs),
        [](std::size_t, std::uint64_t, const std::string& line, CatalogTilePipeline::Row& row) {
            std::string fields = line;
            std::replace(fields.begin(), fields.end(), ',', ' ');
            std::istringstream parser(fields);
            return static_cast<bool>(parser >> row.ra >> row.dec);
        });
    return result == 0 ? 0 : 1;
}

// ==========================================
// Function: Run Gaia tiling with the integrated configuration
// Method: Resolve the Gaia adapter's paths, input header and overwrite policy.
// ==========================================
int process_astrocat(const RuntimeConfig& runtime_config) {
    ProcessAstrocat::Config config;
    config.input_directory = runtime_config.astrocat.input_directory;
    config.output_directory = runtime_config.astrocat.output_directory;
    config.add_header = runtime_config.astrocat.add_header;
    if (runtime_config.astrocat.existing_policy == "overwrite") {
        config.existing_policy = ProcessAstrocat::ExistingPolicy::Overwrite;
    } else if (runtime_config.astrocat.existing_policy == "fail") {
        config.existing_policy = ProcessAstrocat::ExistingPolicy::Fail;
    } else {
        if (MPIScheduler::state.rank == 0) {
            std::cerr << "process_astrocat: existing policy must be fail or overwrite"
                      << std::endl;
        }
        return 1;
    }
    return process_astrocat(std::move(config));
}
