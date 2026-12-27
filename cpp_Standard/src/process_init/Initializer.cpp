#include "process_init/Initializer.hpp"
#include "InitConfig.hpp"
#include "process_init/FilenameMatcher.hpp"
#include "general/MPIUtils.hpp"
#include "general/MPIScheduler.hpp"
#include "general/OutputLayout.hpp"
#include "general/PathUtils.hpp"

#include <mpi.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace fqinit {
namespace {

namespace fs = std::filesystem;

struct Task {
    ProductKind kind = ProductKind::Science;
    fs::path source;
};

constexpr int kExtractionFailed = -1;
constexpr int kDqUnavailable = -2;

// ==========================================
// Function: Retain usable Science/DQ detector pairs from a shared archive
// Method: Intersect generated filenames while preserving each product's HDU order.
// ==========================================
void retainPairedImages(std::vector<ExtractionResult>& results) {
    std::set<fs::path> science_names;
    std::set<fs::path> dq_names;
    for (const auto& path : results[0].output_paths) science_names.insert(path.filename());
    for (const auto& path : results[1].output_paths) dq_names.insert(path.filename());
    for (std::size_t index = 0; index < results.size(); ++index) {
        auto& result = results[index];
        const auto& counterpart = index == 0 ? dq_names : science_names;
        const auto before = result.output_paths.size();
        result.output_paths.erase(std::remove_if(result.output_paths.begin(), result.output_paths.end(),
            [&counterpart](const fs::path& path) { return !counterpart.count(path.filename()); }),
            result.output_paths.end());
        result.skipped_hdus += static_cast<int>(before - result.output_paths.size());
        result.success = !result.output_paths.empty();
        if (!result.success && result.error.empty()) result.error = "no usable Science/DQ detector pairs";
    }
}

// ==========================================
// Function: Convert the existing-output policy to manifest text
// Method: Return one stable lowercase schema value for each policy.
// ==========================================
const char* existingPolicyName(ExistingPolicy policy) {
    switch (policy) {
        case ExistingPolicy::Fail:
            return "fail";
        case ExistingPolicy::Resume:
            return "resume";
        case ExistingPolicy::Overwrite:
            return "overwrite";
    }
    return "unknown";
}

// ==========================================
// Function: Discover matching archives below one immutable source root
// Method: Recursively collect supported FITS files, apply an optional basename
//         expression, normalize absolute paths, and sort the result.
// ==========================================
std::vector<fs::path> discoverArchives(const fs::path& root,
                                       const FilenameMatcher* matcher = nullptr) {
    if (!fs::exists(root) || !fs::is_directory(root)) {
        throw std::runtime_error("archive root is not a directory: " + root.string());
    }

    std::vector<fs::path> paths;
    std::error_code iterator_error;
    fs::recursive_directory_iterator iterator(root, fs::directory_options::none, iterator_error);
    const fs::recursive_directory_iterator end;
    if (iterator_error) {
        throw std::runtime_error("cannot scan archive root " + root.string() + ": "
                                 + iterator_error.message());
    }
    while (iterator != end) {
        const fs::directory_entry entry = *iterator;
        std::error_code type_error;
        const bool regular = entry.is_regular_file(type_error);
        if (type_error) {
            throw std::runtime_error("cannot inspect archive entry " + entry.path().string()
                                     + ": " + type_error.message());
        }
        if (regular) {
            const std::string filename = entry.path().filename().string();
            if (isArchive(entry.path()) && (!matcher || matcher->matches(filename))) {
                paths.push_back(PathUtils::normalizedAbsolute(entry.path()));
            }
        }
        iterator.increment(iterator_error);
        if (iterator_error) {
            throw std::runtime_error("archive traversal failed below " + root.string() + ": "
                                     + iterator_error.message());
        }
    }
    std::sort(paths.begin(), paths.end());
    return paths;
}

// ==========================================
// Function: Reject Science archives that would target the same output exposure
// Method: Compare their output stems before dispatching exposure jobs.
// ==========================================
void validateUniqueScienceStems(const std::vector<fs::path>& paths) {
    std::map<std::string, fs::path> seen;
    for (const fs::path& path : paths) {
        const std::string stem = archiveStem(path);
        const auto [position, inserted] = seen.emplace(stem, path);
        if (!inserted) {
            throw std::runtime_error("duplicate output exposure stem " + stem + " from "
                                     + position->second.string() + " and " + path.string());
        }
    }
}

// ==========================================
// Function: Index one worker's separate DQ archive repository
// Method: Use the configured DQ-to-Science stem mapping and mark ambiguous
//         stems with an empty path so other exposures can still be resolved.
// ==========================================
std::map<std::string, fs::path> indexDqArchives(const fs::path& root) {
    std::map<std::string, fs::path> archives;
    for (const auto& path : discoverArchives(root)) {
        const auto [entry, inserted] = archives.emplace(dqOutputStem(path), path);
        if (!inserted) entry->second.clear();
    }
    return archives;
}

// ==========================================
// Function: Broadcast one dynamically sized string
// Method: Broadcast an int length followed by contiguous bytes.
// ==========================================
void broadcastString(std::string& value, int root_rank) {
    std::string error;
    if (!MPIUtils::broadcastString(value, root_rank, error)) {
        throw std::runtime_error(error);
    }
}

// ==========================================
// Function: Broadcast an in-memory vector of filesystem paths
// Method: Send the vector count and reuse the length-prefixed string broadcast.
// ==========================================
void broadcastPaths(std::vector<fs::path>& paths, int root_rank) {
    const int rank = MPIScheduler::state.rank;
    std::vector<std::string> values;
    if (rank == root_rank) {
        values.reserve(paths.size());
        for (const fs::path& path : paths) {
            values.push_back(path.string());
        }
    }
    std::string error;
    if (!MPIUtils::broadcastStrings(values, root_rank, error)) {
        throw std::runtime_error(error);
    }
    if (rank != root_rank) {
        paths.clear();
        paths.reserve(values.size());
        for (const std::string& value : values) {
            paths.emplace_back(value);
        }
    }
}

// ==========================================
// Function: Create the complete base-directory contract consumed by all pipeline modes
// Method: Apply the two shared OutputLayout directory sets idempotently.
// ==========================================
void createPipelineDirectories(const fs::path& target_root) {
    for (const char* name : OutputLayout::NON_CHIP_BASE_DIRECTORIES) {
        fs::create_directories(target_root / name);
    }
    for (const char* name : OutputLayout::CHIP_PRODUCT_DIRECTORIES) {
        fs::create_directories(target_root / name);
    }
}

// ==========================================
// Function: Create every chip-product directory for one exposure
// Method: Apply the shared OutputLayout contract idempotently after list publication.
// ==========================================
void createExposureProductDirectories(const fs::path& target_root,
                                      const std::string& exposure) {
    for (const char* name : OutputLayout::CHIP_PRODUCT_DIRECTORIES) {
        fs::create_directories(target_root / name / exposure);
    }
}

// ==========================================
// Function: Construct one collision-resistant staging run identifier
// Method: Combine Unix epoch microseconds with the rank-zero process id.
// ==========================================
std::string makeRunToken() {
    const auto now = std::chrono::system_clock::now().time_since_epoch();
    const auto microseconds = std::chrono::duration_cast<std::chrono::microseconds>(now).count();
    return "run_" + std::to_string(microseconds) + "_" + std::to_string(getpid());
}

// ==========================================
// Function: Escape one string for the initializer JSON manifest
// Method: Encode JSON control characters and preserve all other UTF-8 bytes.
// ==========================================
std::string jsonEscape(const std::string& value) {
    std::ostringstream escaped;
    for (const unsigned char character : value) {
        switch (character) {
            case '"':
                escaped << "\\\"";
                break;
            case '\\':
                escaped << "\\\\";
                break;
            case '\b':
                escaped << "\\b";
                break;
            case '\f':
                escaped << "\\f";
                break;
            case '\n':
                escaped << "\\n";
                break;
            case '\r':
                escaped << "\\r";
                break;
            case '\t':
                escaped << "\\t";
                break;
            default:
                if (character < 0x20U) {
                    escaped << "\\u" << std::hex << std::setw(4) << std::setfill('0')
                            << static_cast<int>(character) << std::dec;
                } else {
                    escaped << static_cast<char>(character);
                }
        }
    }
    return escaped.str();
}

// ==========================================
// Function: Publish one small metadata or list file atomically
// Method: Write a sibling temporary file, flush it, then replace via POSIX rename.
// ==========================================
void writeAtomic(const fs::path& path, const std::string& content) {
    fs::create_directories(path.parent_path());
    const fs::path temporary = path.string() + ".tmp." + std::to_string(getpid());
    {
        std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
        if (!output.is_open()) {
            throw std::runtime_error("cannot create temporary metadata file: "
                                     + temporary.string());
        }
        output << content;
        output.flush();
        if (!output.good()) {
            throw std::runtime_error("cannot flush temporary metadata file: "
                                     + temporary.string());
        }
    }
    if (std::rename(temporary.c_str(), path.c_str()) != 0) {
        const std::string error = std::strerror(errno);
        std::error_code cleanup_error;
        fs::remove(temporary, cleanup_error);
        throw std::runtime_error("cannot publish " + path.string() + ": " + error);
    }
}

// ==========================================
// Function: Validate generated paths for line-based lists and optional F77 use
// Method: Reject control characters. The native reader accepts embedded
//         spaces in a path. Enable the legacy restrictions with a positive limit.
// ==========================================
void validatePipelinePath(const fs::path& path, int f77_max_path) {
    const std::string text = path.string();
    if (std::any_of(text.begin(), text.end(), [f77_max_path](unsigned char ch) {
            return std::iscntrl(ch) || (f77_max_path > 0 && std::isspace(ch));
        })) {
        throw std::runtime_error("unsupported character in pipeline path: " + text);
    }
    if (f77_max_path > 0 && text.size() > static_cast<std::size_t>(f77_max_path)) {
        throw std::runtime_error("pipeline path exceeds the configured F77 limit: " + text);
    }
}

// ==========================================
// Function: Publish the Science chip list for one exposure
// Method: Use the extractor's HDU order and remove stale lists after a failed
//         extraction when the existing-output policy permits it.
// ==========================================
void publishScienceList(const Config& config, const fs::path& target_root,
                        const std::string& exposure, const ExtractionResult& result) {
    const fs::path list_path = target_root / "expolists" / (exposure + ".list");
    if (!result.success) {
        if (config.existing_policy != ExistingPolicy::Fail) fs::remove(list_path);
        return;
    }
    validatePipelinePath(list_path, config.f77_max_path);
    std::ostringstream list;
    for (const auto& path : result.output_paths) {
        validatePipelinePath(path, config.f77_max_path);
        list << path.string() << '\n';
    }
    writeAtomic(list_path, list.str());
}

// ==========================================
// Function: Publish top-level exposure and compatibility FITS lists
// Method: Select successful Science tasks from this run, sort their published
//         chip lists, and atomically write the top-level and flat FITS lists.
// ==========================================
void publishPipelineLists(const Config& config, const fs::path& target_root,
                          const std::vector<Task>& tasks,
                          const std::vector<int>& statuses) {
    const fs::path expolists_dir = target_root / "expolists";
    std::vector<fs::path> exposure_lists;
    for (std::size_t index = 0; index < tasks.size(); ++index) {
        if (tasks[index].kind == ProductKind::Science && statuses[index] > 0) {
            exposure_lists.push_back(expolists_dir / (archiveStem(tasks[index].source) + ".list"));
        }
    }
    std::sort(exposure_lists.begin(), exposure_lists.end());

    std::ostringstream top_list;
    std::ostringstream fits_list;
    for (const fs::path& list_path : exposure_lists) {
        validatePipelinePath(list_path, config.f77_max_path);
        std::ifstream list_input(list_path);
        if (!list_input.is_open()) {
            throw std::runtime_error("cannot read per-exposure list: " + list_path.string());
        }
        int chip_count = 0;
        std::string line;
        while (std::getline(list_input, line)) {
            while (!line.empty()
                   && (line.back() == '\r' || line.back() == ' '
                       || line.back() == '\t')) {
                line.pop_back();
            }
            if (line.empty()) {
                continue;
            }
            fits_list << line << '\n';
            ++chip_count;
        }
        if (list_input.bad()) {
            throw std::runtime_error("I/O failure reading per-exposure list: " + list_path.string());
        }
        top_list << std::quoted(list_path.string()) << "     " << chip_count << '\n';
    }

    const fs::path top_path = config.output_root / ("expo_" + config.target + ".list");
    const fs::path fits_path = config.output_root / ("fits_" + config.target + ".list");
    validatePipelinePath(top_path, config.f77_max_path);
    validatePipelinePath(fits_path, config.f77_max_path);
    writeAtomic(top_path, top_list.str());
    writeAtomic(fits_path, fits_list.str());
}

// ==========================================
// Function: Materialize chip-product exposure directories from the published expo list
// Method: Parse expo_<target>.list after its atomic publication, validate each generated
//         per-exposure list path, derive the exposure from its .list basename, and create
//         every shared chip-product directory idempotently.
// ==========================================
void createExposureDirectoriesFromPublishedList(const Config& config,
                                                const fs::path& target_root) {
    const fs::path top_path = config.output_root / ("expo_" + config.target + ".list");
    std::ifstream input(top_path);
    if (!input.is_open()) {
        throw std::runtime_error("cannot read published exposure list: "
                                 + top_path.string());
    }

    const fs::path expected_parent = (target_root / "expolists").lexically_normal();
    std::set<std::string> exposures;
    std::string list_path_text;
    int chip_count = 0;
    while (input >> std::quoted(list_path_text) >> chip_count) {
        const fs::path list_path = fs::path(list_path_text).lexically_normal();
        if (chip_count < 0 || list_path.extension() != ".list"
            || list_path.parent_path() != expected_parent) {
            throw std::runtime_error("invalid record in published exposure list: "
                                     + list_path_text);
        }
        const std::string exposure = list_path.stem().string();
        if (exposure.empty()) {
            throw std::runtime_error("empty exposure name in published exposure list: "
                                     + list_path_text);
        }
        exposures.insert(exposure);
    }
    if (!input.eof()) {
        throw std::runtime_error("malformed published exposure list: "
                                 + top_path.string());
    }

    for (const std::string& exposure : exposures) {
        createExposureProductDirectories(target_root, exposure);
    }
}

// ==========================================
// Function: Serialize a typed extension selector for initialization provenance
// Method: Keep integer selectors numeric and escape string selectors as JSON.
// ==========================================
std::string selectorJson(const InitConfig::ExtensionSelector& selector) {
    if (const auto* number = std::get_if<int>(&selector)) return std::to_string(*number);
    return '"' + jsonEscape(std::get<std::string>(selector)) + '"';
}

// ==========================================
// Function: Collect separate DQ source paths needed in the manifest
// Method: After all workers finish, send only failed or partial archive paths
//         with their stable product indexes. Rank zero already has all counts.
// ==========================================
void collectDqDiagnosticPaths(std::vector<Task>& tasks, std::size_t first_dq,
                              const std::vector<int>& statuses,
                              const std::vector<int>& skipped_hdus) {
    const auto& mpi = MPIScheduler::state;
    if (mpi.size == 1) return;
    constexpr int tag = 1;
    for (std::size_t index = first_dq; index < tasks.size(); ++index) {
        if (statuses[index] != kExtractionFailed
            && !(statuses[index] > 0 && skipped_hdus[index] > 0)) continue;
        if (mpi.rank == 0) {
            int product_index = 0;
            MPI_Status sender;
            MPI_Recv(&product_index, 1, MPI_INT, MPI_ANY_SOURCE, tag, mpi.communicator, &sender);
            MPI_Status message;
            MPI_Probe(sender.MPI_SOURCE, tag, mpi.communicator, &message);
            int length = 0;
            MPI_Get_count(&message, MPI_CHAR, &length);
            std::string path(static_cast<std::size_t>(length), '\0');
            MPI_Recv(path.data(), length, MPI_CHAR, sender.MPI_SOURCE, tag,
                     mpi.communicator, MPI_STATUS_IGNORE);
            tasks[static_cast<std::size_t>(product_index)].source = std::move(path);
        } else if (!tasks[index].source.empty()) {
            const int product_index = static_cast<int>(index);
            const auto path = tasks[index].source.string();
            MPI_Send(&product_index, 1, MPI_INT, 0, tag, mpi.communicator);
            MPI_Send(path.data(), static_cast<int>(path.size()), MPI_CHAR, 0, tag,
                     mpi.communicator);
        }
    }
}

// ==========================================
// Function: Describe the products published by one initialization run
// Method: Aggregate product results and record roots, filename expression,
//         extension selectors, and extraction mode.
// ==========================================
std::string makeManifest(const Config& config,
                         const std::vector<Task>& tasks,
                         const std::vector<int>& statuses,
                         const std::vector<int>& image_counts,
                         const std::vector<int>& resumed_flags,
                         const std::vector<int>& skipped_hdus,
                         bool lists_published,
                         bool exposure_directories_created,
                         const std::string& final_error) {
    int science_sources = 0;
    int dq_sources = 0;
    int science_images = 0;
    int dq_images = 0;
    int resumed_sources = 0;
    int skipped_hdus_total = 0;
    std::vector<std::string> failed_sources;
    std::vector<std::string> partial_sources;
    std::vector<std::string> unavailable_dq_exposures;
    for (std::size_t index = 0; index < tasks.size(); ++index) {
        if (statuses[index] == kDqUnavailable) {
            const auto science_index = index - tasks.size() / 2;
            unavailable_dq_exposures.push_back(archiveStem(tasks[science_index].source));
            continue;
        }
        if (statuses[index] == 0 && tasks[index].kind == ProductKind::DqMask) continue;
        if (tasks[index].kind == ProductKind::Science) {
            ++science_sources;
            science_images += std::max(0, image_counts[index]);
        } else {
            ++dq_sources;
            dq_images += std::max(0, image_counts[index]);
        }
        resumed_sources += resumed_flags[index] > 0 ? 1 : 0;
        skipped_hdus_total += skipped_hdus[index];
        if (statuses[index] <= 0) {
            failed_sources.push_back(tasks[index].source.string());
        } else if (skipped_hdus[index] > 0) {
            partial_sources.push_back(tasks[index].source.string());
        }
    }

    const bool has_failures = !failed_sources.empty() || !partial_sources.empty()
                              || !unavailable_dq_exposures.empty();
    const std::string status_text =
        (!lists_published || !exposure_directories_created)
            ? "failed"
            : has_failures ? "partial" : "success";
    std::ostringstream manifest;
    manifest << "{\n"
             << "  \"schema_version\": 4,\n"
             << "  \"status\": \"" << status_text << "\",\n"
             << "  \"direct_source_read\": true,\n"
             << "  \"copy_staging\": false,\n"
             << "  \"exposure_order\": \"corrected_lexical_no_rotation\",\n"
             << "  \"science_numbering\": \""
             << jsonEscape(InitConfig::CCDNUM_KEYWORD) << "\",\n"
             << "  \"dq_numbering\": \""
             << jsonEscape(InitConfig::CCDNUM_KEYWORD) << "\",\n"
             << "  \"decom_type\": " << config.decom_type << ",\n"
             << "  \"init_dq\": " << config.init_dq << ",\n"
             << "  \"science_ext\": " << selectorJson(config.science_ext) << ",\n"
             << "  \"dq_ext\": " << selectorJson(config.dq_ext) << ",\n"
             << "  \"science_root\": \"" << jsonEscape(config.science_root.string()) << "\",\n"
             << "  \"dq_root\": \"" << jsonEscape(config.dq_root.string()) << "\",\n"
             << "  \"output_root\": \"" << jsonEscape(config.output_root.string()) << "\",\n"
             << "  \"target\": \"" << jsonEscape(config.target) << "\",\n"
             << "  \"filename_match\": \"" << jsonEscape(config.filename_match) << "\",\n"
             << "  \"existing_policy\": \"" << existingPolicyName(config.existing_policy) << "\",\n"
             << "  \"f77_max_path\": " << config.f77_max_path << ",\n"
             << "  \"science_sources\": " << science_sources << ",\n"
             << "  \"dq_sources\": " << dq_sources << ",\n"
             << "  \"science_images\": " << science_images << ",\n"
             << "  \"dq_images\": " << dq_images << ",\n"
             << "  \"resumed_sources\": " << resumed_sources << ",\n"
             << "  \"lists_published\": " << (lists_published ? "true" : "false") << ",\n"
             << "  \"exposure_directories_created\": "
             << (exposure_directories_created ? "true" : "false") << ",\n"
             << "  \"error\": \"" << jsonEscape(final_error) << "\",\n"
             << "  \"failed_sources\": [";
    for (std::size_t index = 0; index < failed_sources.size(); ++index) {
        if (index != 0) {
            manifest << ", ";
        }
        manifest << '"' << jsonEscape(failed_sources[index]) << '"';
    }
    manifest << "],\n"
             << "  \"skipped_hdus\": " << skipped_hdus_total << ",\n"
             << "  \"partial_sources\": [";
    for (std::size_t index = 0; index < partial_sources.size(); ++index) {
        if (index != 0) {
            manifest << ", ";
        }
        manifest << '"' << jsonEscape(partial_sources[index]) << '"';
    }
    manifest << "],\n  \"unavailable_dq_exposures\": [";
    for (std::size_t index = 0; index < unavailable_dq_exposures.size(); ++index) {
        if (index != 0) manifest << ", ";
        manifest << '"' << jsonEscape(unavailable_dq_exposures[index]) << '"';
    }
    manifest << "]\n}\n";
    return manifest.str();
}

}  // namespace

// ==========================================
// Function: Normalize and validate one initializer configuration
// Method: Resolve all paths and enforce the same required-field and target-name
//         contract for integrated workflow execution.
// ==========================================
void normalizeAndValidateConfig(Config& config) {
    if (config.science_root.empty() || config.output_root.empty()
        || config.target.empty()) {
        throw std::runtime_error("science root, output root, and target are required");
    }
    if (config.decom_type != 1 && config.decom_type != 2)
        throw std::runtime_error("DecomType must be 1 or 2");
    if (config.init_dq != 0 && config.init_dq != 1)
        throw std::runtime_error("Init_Dq must be 0 or 1");
    if (config.init_dq == 1 && config.decom_type == 2 && config.dq_root.empty())
        throw std::runtime_error("DQ root is required when DecomType=2 and Init_Dq=1");
    for (const auto& selector : {config.science_ext, config.dq_ext})
        if (const auto* number = std::get_if<int>(&selector))
            if (*number < 0) throw std::runtime_error("extension numbers must be non-negative");
    if (config.target == "." || config.target == ".."
        || config.target.find('/') != std::string::npos
        || config.target.find('\\') != std::string::npos) {
        throw std::runtime_error("--target must be one directory name");
    }
    if (config.f77_max_path < 0) {
        throw std::runtime_error("--f77-max-path must be zero or positive");
    }
    const FilenameMatcher matcher(config.filename_match);

    config.science_root = PathUtils::normalizedAbsolute(config.science_root);
    if (config.init_dq == 0) config.dq_root.clear();
    else if (config.decom_type == 1) config.dq_root = config.science_root;
    else config.dq_root = PathUtils::normalizedAbsolute(config.dq_root);
    config.output_root = PathUtils::normalizedAbsolute(config.output_root);
    validatePipelinePath(config.output_root / config.target, config.f77_max_path);
}

// ==========================================
// Function: Build the pipeline input layout from the original FITS/FZ archives
// Method: Dispatch Science exposures from rank zero and let workers publish
//         Science lists before looking up separate DQ archives locally.
// ==========================================
int runInitializer(const Config& input_config) {
    const int rank = MPIScheduler::state.rank;
    const MPI_Comm communicator = MPIScheduler::state.communicator;

    Config config = input_config;
    const fs::path target_root = config.output_root / config.target;
    std::vector<fs::path> science_sources;
    const bool shared_dq = config.decom_type == 1 && config.init_dq == 1;
    const bool separate_dq = config.decom_type == 2 && config.init_dq == 1;
    std::string setup_error;
    std::string run_token;
    int setup_ok = 1;

    if (rank == 0) {
        try {
            if (PathUtils::isPathWithin(target_root, config.science_root)
                || (!config.dq_root.empty() && PathUtils::isPathWithin(target_root, config.dq_root))) {
                throw std::runtime_error(
                    "target output must not be inside either read-only source repository");
            }
            const FilenameMatcher matcher(config.filename_match);
            science_sources = discoverArchives(config.science_root, &matcher);
            std::cout << "Initializer target=" << config.target
                      << " filename_match=" << config.filename_match
                      << " Science=" << science_sources.size() << std::endl;
            if (science_sources.empty()) {
                throw std::runtime_error(
                    "no matching Science FITS archives below " + config.science_root.string());
            }
            const std::size_t products_per_exposure = config.init_dq == 1 ? 2 : 1;
            if (science_sources.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
                                             / products_per_exposure) {
                throw std::runtime_error("initializer product count exceeds the MPI int range");
            }
            validateUniqueScienceStems(science_sources);
            fs::create_directories(config.output_root);
            createPipelineDirectories(target_root);
            run_token = makeRunToken();
            fs::create_directories(target_root / ".fq_init_tmp" / run_token);
        } catch (const std::exception& exception) {
            setup_ok = 0;
            setup_error = exception.what();
        }
    }

    MPI_Bcast(&setup_ok, 1, MPI_INT, 0, communicator);
    broadcastString(setup_error, 0);
    if (setup_ok == 0) {
        if (rank == 0) {
            std::cerr << "Initializer setup failed: " << setup_error << std::endl;
        }
        return 1;
    }
    broadcastPaths(science_sources, 0);
    broadcastString(run_token, 0);

    const std::size_t exposure_count = science_sources.size();
    std::vector<Task> tasks;
    tasks.reserve(exposure_count * (config.init_dq == 1 ? 2 : 1));
    for (const fs::path& source : science_sources) {
        tasks.push_back({ProductKind::Science, source});
    }
    if (config.init_dq == 1) {
        for (const fs::path& source : science_sources) {
            tasks.push_back({ProductKind::DqMask, shared_dq ? source : fs::path{}});
        }
    }

    std::vector<int> local_status(tasks.size(), 0);
    std::vector<int> local_counts(tasks.size(), 0);
    std::vector<int> local_resumed(tasks.size(), 0);
    std::vector<int> local_skipped(tasks.size(), 0);
    const fs::path staging_root = target_root / ".fq_init_tmp" / run_token;
    std::optional<std::map<std::string, fs::path>> dq_archives;
    std::string dq_scan_error;
    const auto record_result = [&](std::size_t index, const ExtractionResult& result) {
        local_status[index] = result.success ? 1 : kExtractionFailed;
        local_counts[index] = result.success ? static_cast<int>(result.output_paths.size()) : 0;
        local_resumed[index] = result.resumed ? 1 : 0;
        local_skipped[index] = result.skipped_hdus;
        if (!result.success) {
            std::cerr << "[rank " << rank << "] failed " << tasks[index].source << ": "
                      << result.error << std::endl;
        }
    };

    MPIScheduler::distribute(static_cast<int>(exposure_count), [&](int job) {
        const auto index = static_cast<std::size_t>(job - 1);
        const auto dq_index = exposure_count + index;
        const auto& science = tasks[index].source;
        const std::string exposure = archiveStem(science);
        const fs::path task_staging = staging_root / ("rank_" + std::to_string(rank))
                                      / ("job_" + std::to_string(index));
        const auto dq_request = [&]() -> ExtractionRequest {
            return {ProductKind::DqMask, config.dq_ext, target_root / "dqmask" / exposure, exposure};
        };

        try {
            std::vector<ExtractionRequest> requests = {{ProductKind::Science,
                config.science_ext, target_root / "science" / exposure, exposure}};
            if (shared_dq) requests.push_back(dq_request());
            auto results = extractArchive(science, requests, task_staging, config.existing_policy);
            if (shared_dq) {
                retainPairedImages(results);
                record_result(dq_index, results[1]);
            }
            record_result(index, results[0]);
            publishScienceList(config, target_root, exposure, results[0]);
        } catch (const std::exception& error) {
            local_status[index] = kExtractionFailed;
            std::cerr << "[rank " << rank << "] failed Science exposure " << exposure
                      << ": " << error.what() << std::endl;
            return;
        }
        if (!separate_dq || local_status[index] <= 0) return;

        if (!dq_archives) {
            dq_archives.emplace();
            try {
                *dq_archives = indexDqArchives(config.dq_root);
            } catch (const std::exception& error) {
                dq_scan_error = error.what();
            }
        }
        try {
            if (!dq_scan_error.empty()) throw std::runtime_error(dq_scan_error);
            const auto dq = dq_archives->find(exposure);
            if (dq == dq_archives->end()) {
                throw std::runtime_error("no matching DQ archive below " + config.dq_root.string());
            }
            if (dq->second.empty()) throw std::runtime_error("multiple matching DQ archives");
            tasks[dq_index].source = dq->second;
            const auto results = extractArchive(dq->second, {dq_request()},
                                                task_staging, config.existing_policy);
            record_result(dq_index, results.front());
        } catch (const std::exception& error) {
            local_status[dq_index] = tasks[dq_index].source.empty()
                ? kDqUnavailable : kExtractionFailed;
            std::cerr << "[rank " << rank << "] DQ for " << exposure
                      << ": " << error.what() << std::endl;
        }
    }, "process_init exposures");

    std::vector<int> global_status(tasks.size(), 0);
    std::vector<int> global_counts(tasks.size(), 0);
    std::vector<int> global_resumed(tasks.size(), 0);
    std::vector<int> global_skipped(tasks.size(), 0);
    if (!tasks.empty()) {
        const int mpi_count = static_cast<int>(tasks.size());
        MPI_Allreduce(local_status.data(), global_status.data(), mpi_count,
                      MPI_INT, MPI_SUM, communicator);
        MPI_Allreduce(local_counts.data(), global_counts.data(), mpi_count,
                      MPI_INT, MPI_SUM, communicator);
        MPI_Allreduce(local_resumed.data(), global_resumed.data(), mpi_count,
                      MPI_INT, MPI_SUM, communicator);
        MPI_Allreduce(local_skipped.data(), global_skipped.data(), mpi_count,
                      MPI_INT, MPI_SUM, communicator);
    }
    if (separate_dq) collectDqDiagnosticPaths(tasks, exposure_count, global_status, global_skipped);

    bool lists_published = false;
    bool exposure_directories_created = false;
    std::string final_error;
    int final_status = 0;
    if (rank == 0) {
        const bool any_failed = std::any_of(
            global_status.begin(), global_status.end(), [](int value) { return value < 0; });
        try {
            publishPipelineLists(config, target_root, tasks, global_status);
            lists_published = true;
            createExposureDirectoriesFromPublishedList(config, target_root);
            exposure_directories_created = true;
            if (any_failed) {
                final_error = "some archive products failed or were unavailable; "
                              "pipeline lists published with available data";
            }
        } catch (const std::exception& exception) {
            final_status = 1;
            final_error = exception.what();
        }

        try {
            const fs::path manifest_path = config.output_root
                                           / ("init_" + config.target + "_manifest.json");
            writeAtomic(manifest_path, makeManifest(
                config, tasks, global_status, global_counts, global_resumed,
                global_skipped, lists_published, exposure_directories_created,
                final_error));
        } catch (const std::exception& exception) {
            final_status = 1;
            if (!final_error.empty()) {
                final_error += "; ";
            }
            final_error += exception.what();
        }

        std::error_code cleanup_error;
        fs::remove_all(staging_root, cleanup_error);
        const fs::path staging_parent = target_root / ".fq_init_tmp";
        if (!cleanup_error && fs::is_empty(staging_parent, cleanup_error)) {
            fs::remove(staging_parent, cleanup_error);
        }

        if (final_status == 0) {
            const auto matched_dq_count = std::count_if(global_status.begin() + exposure_count,
                global_status.end(), [](int status) { return status != 0 && status != kDqUnavailable; });
            std::cout << "Initialization complete: " << exposure_count
                      << " science archives, " << matched_dq_count
                      << " DQ archives, corrected exposure order, no source copy staging."
                      << std::endl;
            if (!final_error.empty()) {
                std::cerr << "Initialization warning: " << final_error << std::endl;
            }
        } else {
            std::cerr << "Initialization failed: " << final_error << std::endl;
        }
    }

    MPI_Bcast(&final_status, 1, MPI_INT, 0, communicator);
    MPI_Barrier(communicator);
    return final_status;
}

}  // namespace fqinit
