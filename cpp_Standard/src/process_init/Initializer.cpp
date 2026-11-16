#include "process_init/Initializer.hpp"
#include "InitConfig.hpp"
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
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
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

struct ArchiveSchedule {
    std::vector<int> job_indices;
    std::vector<int> ranks;
};

// ==========================================
// Function: Distribute archive jobs by estimated byte-processing cost
// Method: Assign larger files first to the least-loaded rank with deterministic
//         rank/index ties. Unreadable file metadata receives a minimal weight.
// ==========================================
ArchiveSchedule buildArchiveSchedule(const std::vector<fs::path>& sources, int rank_count) {
    if (sources.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("initializer job count exceeds the MPI int range");
    ArchiveSchedule schedule;
    schedule.job_indices.resize(sources.size());
    schedule.ranks.reserve(sources.size());
    std::iota(schedule.job_indices.begin(), schedule.job_indices.end(), 0);
    std::vector<std::uintmax_t> weights(sources.size(), 1);
    for (std::size_t index = 0; index < sources.size(); ++index) {
        std::error_code error;
        const auto size = fs::file_size(sources[index], error);
        if (!error) weights[index] = std::max<std::uintmax_t>(1, size);
    }
    std::stable_sort(schedule.job_indices.begin(), schedule.job_indices.end(),
        [&weights](int first, int second) { return weights[first] > weights[second]; });
    using RankLoad = std::pair<long double, int>;
    std::priority_queue<RankLoad, std::vector<RankLoad>, std::greater<RankLoad>> ranks;
    for (int rank = 0; rank < rank_count; ++rank) ranks.push({0.0L, rank});
    for (const auto job_index : schedule.job_indices) {
        const auto rank = ranks.top();
        ranks.pop();
        schedule.ranks.push_back(rank.second);
        ranks.push({rank.first + weights[job_index], rank.second});
    }
    return schedule;
}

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
// Function: Test whether a filename starts with the configured archive prefix
// Method: Compare the prefix at offset zero to reproduce the original find rule.
// ==========================================
bool startsWith(const std::string& value, const std::string& prefix) {
    return value.size() >= prefix.size() && value.compare(0, prefix.size(), prefix) == 0;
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
// Function: Match one archive basename against configured tokens
// Method: Disable token filtering for an empty list; otherwise accept when any
//         non-empty token occurs in the basename.
// ==========================================
bool matchesAnyToken(const std::string& filename,
                     const std::vector<std::string>& tokens) {
    if (tokens.empty()) {
        return true;
    }
    return std::any_of(tokens.begin(), tokens.end(), [&filename](const std::string& token) {
        return filename.find(token) != std::string::npos;
    });
}

// ==========================================
// Function: Discover matching archives below one immutable source root
// Method: Recursively collect files with the configured archive suffix, apply
//         basename filters, normalize absolute paths, and sort the result.
// ==========================================
std::vector<fs::path> discoverArchives(const fs::path& root,
                                       const std::string& prefix,
                                       const std::vector<std::string>& tokens) {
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
            if (isArchive(entry.path())
                && startsWith(filename, prefix)
                && matchesAnyToken(filename, tokens)) {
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
// Function: Reject source archives that would target the same output exposure
// Method: Compare science stems directly and DQ stems after ood-to-ooi mapping.
// ==========================================
void validateUniqueStems(const std::vector<fs::path>& paths, ProductKind kind) {
    std::map<std::string, fs::path> seen;
    for (const fs::path& path : paths) {
        const std::string stem = kind == ProductKind::Science
                                     ? archiveStem(path)
                                     : dqOutputStem(path);
        const auto [position, inserted] = seen.emplace(stem, path);
        if (!inserted) {
            throw std::runtime_error("duplicate output exposure stem " + stem + " from "
                                     + position->second.string() + " and " + path.string());
        }
    }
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
// Function: Reject paths the legacy F77 reader cannot consume safely
// Method: Enforce no whitespace and the configured fixed-character limit.
// ==========================================
void validatePipelinePath(const fs::path& path, int f77_max_path) {
    const std::string text = path.string();
    if (std::any_of(text.begin(), text.end(), [](unsigned char character) {
            return std::isspace(character) != 0;
        })) {
        throw std::runtime_error("pipeline path contains whitespace: " + text);
    }
    if (f77_max_path > 0 && text.size() > static_cast<std::size_t>(f77_max_path)) {
        throw std::runtime_error("pipeline path exceeds the configured F77 limit: " + text);
    }
}

// ==========================================
// Function: Publish top-level exposure and compatibility FITS lists
// Method: After every rank has written its per-exposure chip lists into
//         expolists/ during extraction, rank zero scans expolists/, sorts the
//         per-exposure lists, and atomically writes expo_<target>.list
//         ("<list path>" <chip count>) and the flat fits_<target>.list.
//         No re-stat of science images is required.
// ==========================================
void publishPipelineLists(const Config& config, const fs::path& target_root) {
    const fs::path expolists_dir = target_root / "expolists";
    std::vector<fs::path> exposure_lists;
    for (const auto& entry : fs::directory_iterator(expolists_dir)) {
        if (entry.is_regular_file() && entry.path().extension() == ".list") {
            exposure_lists.push_back(entry.path());
        }
    }
    std::sort(exposure_lists.begin(), exposure_lists.end());

    std::ostringstream top_list;
    std::ostringstream fits_list;
    for (const fs::path& list_path : exposure_lists) {
        validatePipelinePath(list_path, config.f77_max_path);
        std::ifstream list_input(list_path);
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
        top_list << '"' << list_path.string() << '"' << "     " << chip_count << '\n';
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
// Function: Describe the products published by one initialization run
// Method: Aggregate product results and record roots, selectors, and mode.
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
    for (std::size_t index = 0; index < tasks.size(); ++index) {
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

    const bool has_failures = !failed_sources.empty() || !partial_sources.empty();
    const std::string status_text =
        (!lists_published || !exposure_directories_created)
            ? "failed"
            : has_failures ? "partial" : "success";
    std::ostringstream manifest;
    manifest << "{\n"
             << "  \"schema_version\": 3,\n"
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
             << "  \"filename_prefix\": \"" << jsonEscape(config.filename_prefix) << "\",\n"
             << "  \"filename_tokens\": [";
    for (std::size_t index = 0; index < config.filename_tokens.size(); ++index) {
        if (index != 0) {
            manifest << ", ";
        }
        manifest << '"' << jsonEscape(config.filename_tokens[index]) << '"';
    }
    manifest << "],\n"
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
        || config.target.empty() || config.filename_prefix.empty()) {
        throw std::runtime_error("science root, output root, target, and prefix are required");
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
    for (const std::string& token : config.filename_tokens) {
        if (token.empty()) {
            throw std::runtime_error("filename tokens must be non-empty");
        }
    }

    config.science_root = PathUtils::normalizedAbsolute(config.science_root);
    if (config.init_dq == 0) config.dq_root.clear();
    else if (config.decom_type == 1) config.dq_root = config.science_root;
    else config.dq_root = PathUtils::normalizedAbsolute(config.dq_root);
    config.output_root = PathUtils::normalizedAbsolute(config.output_root);
    validatePipelinePath(config.output_root / config.target, 0);
}

// ==========================================
// Function: Build the pipeline input layout from the original FITS/FZ archives
// Method: Discover on rank zero, broadcast in-memory paths, extract archives
//         directly in parallel, and publish corrected deterministic lists.
// ==========================================
int runInitializer(const Config& input_config) {
    const int rank = MPIScheduler::state.rank;
    const int process_count = MPIScheduler::state.size;
    const MPI_Comm communicator = MPIScheduler::state.communicator;

    Config config = input_config;
    const fs::path target_root = config.output_root / config.target;
    std::vector<fs::path> science_sources;
    std::vector<fs::path> dq_sources;
    ArchiveSchedule schedule;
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
            science_sources = discoverArchives(
                config.science_root, config.filename_prefix, config.filename_tokens);
            if (config.init_dq == 1) {
                if (config.decom_type == 1) dq_sources = science_sources;
                else dq_sources = discoverArchives(
                    config.dq_root, config.filename_prefix, config.filename_tokens);
            }
            if (science_sources.empty()) {
                throw std::runtime_error(
                    "no matching Science FITS archives were found");
            }
            if (config.init_dq == 1 && dq_sources.empty()) {
                throw std::runtime_error(
                    "no matching DQ FITS archives were found");
            }
            validateUniqueStems(science_sources, ProductKind::Science);
            if (config.decom_type == 2) validateUniqueStems(dq_sources, ProductKind::DqMask);
            std::vector<fs::path> job_sources = science_sources;
            if (config.decom_type == 2)
                job_sources.insert(job_sources.end(), dq_sources.begin(), dq_sources.end());
            schedule = buildArchiveSchedule(job_sources, process_count);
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
    broadcastPaths(dq_sources, 0);
    const bool paired = config.decom_type == 1 && config.init_dq == 1;
    const std::size_t job_count = paired ? science_sources.size()
                                       : science_sources.size() + dq_sources.size();
    schedule.job_indices.resize(job_count);
    schedule.ranks.resize(job_count);
    MPI_Bcast(schedule.job_indices.data(), static_cast<int>(job_count), MPI_INT, 0, communicator);
    MPI_Bcast(schedule.ranks.data(), static_cast<int>(job_count), MPI_INT, 0, communicator);
    broadcastString(run_token, 0);

    std::vector<Task> tasks;
    tasks.reserve(science_sources.size() + dq_sources.size());
    for (const fs::path& source : science_sources) {
        tasks.push_back({ProductKind::Science, source});
    }
    for (const fs::path& source : dq_sources) {
        tasks.push_back({ProductKind::DqMask, source});
    }

    std::vector<int> local_status(tasks.size(), 0);
    std::vector<int> local_counts(tasks.size(), 0);
    std::vector<int> local_resumed(tasks.size(), 0);
    std::vector<int> local_skipped(tasks.size(), 0);
    const fs::path staging_root = target_root / ".fq_init_tmp" / run_token;

    for (std::size_t job_slot = 0; job_slot < job_count; ++job_slot) {
        if (schedule.ranks[job_slot] != rank) continue;
        const std::size_t job_index = static_cast<std::size_t>(schedule.job_indices[job_slot]);
        std::vector<std::size_t> task_indices = {job_index};
        if (paired) task_indices.push_back(science_sources.size() + job_index);
        std::vector<ExtractionRequest> requests;
        for (const auto task_index : task_indices) {
            const Task& task = tasks[task_index];
            const bool science = task.kind == ProductKind::Science;
            const std::string stem = science || config.decom_type == 1
                                         ? archiveStem(task.source) : dqOutputStem(task.source);
            requests.push_back({task.kind, science ? config.science_ext : config.dq_ext,
                target_root / (science ? "science" : "dqmask") / stem, stem});
        }
        const fs::path task_staging = staging_root / ("rank_" + std::to_string(rank))
                                      / ("job_" + std::to_string(job_index));
        auto results = extractArchive(tasks[job_index].source, requests,
                                      task_staging, config.existing_policy);
        if (paired) retainPairedImages(results);
        for (std::size_t index = 0; index < task_indices.size(); ++index) {
            const auto task_index = task_indices[index];
            const Task& task = tasks[task_index];
            const auto& result = results[index];
            local_status[task_index] = result.success ? 1 : -1;
            local_counts[task_index] = result.success
                                          ? static_cast<int>(result.output_paths.size())
                                          : 0;
            local_resumed[task_index] = result.resumed ? 1 : 0;
            local_skipped[task_index] = result.skipped_hdus;
            if (!result.success) {
                std::cerr << "[rank " << rank << "] failed " << task.source << ": "
                          << result.error << std::endl;
            }
            if (task.kind == ProductKind::Science && result.success
                && !result.output_paths.empty()) {
                try {
                    const std::string exposure = archiveStem(task.source);
                    const fs::path list_path = target_root / "expolists" / (exposure + ".list");
                    validatePipelinePath(list_path, config.f77_max_path);
                    for (const fs::path& image_path : result.output_paths) {
                        validatePipelinePath(image_path, config.f77_max_path);
                    }
                    std::ostringstream exposure_list;
                    for (const fs::path& image_path : result.output_paths) {
                        exposure_list << image_path.string() << '\n';
                    }
                    writeAtomic(list_path, exposure_list.str());
                } catch (const std::exception& exception) {
                    local_status[task_index] = -1;
                    std::cerr << "[rank " << rank << "] failed to publish per-exposure list for "
                              << task.source << ": " << exception.what() << std::endl;
                }
            }
            if (task.kind == ProductKind::Science && !result.success
                && config.existing_policy != ExistingPolicy::Fail) {
                std::error_code error;
                fs::remove(target_root / "expolists" / (archiveStem(task.source) + ".list"), error);
                if (error) local_status[task_index] = -1;
            }
        }
    }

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
    MPI_Barrier(communicator);

    bool lists_published = false;
    bool exposure_directories_created = false;
    std::string final_error;
    int final_status = 0;
    if (rank == 0) {
        const bool any_failed = std::any_of(
            global_status.begin(), global_status.end(), [](int value) { return value < 0; });
        try {
            publishPipelineLists(config, target_root);
            lists_published = true;
            createExposureDirectoriesFromPublishedList(config, target_root);
            exposure_directories_created = true;
            if (any_failed) {
                final_error = "some source archives failed; pipeline lists published with available data";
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
            std::cout << "Initialization complete: " << science_sources.size()
                      << " science archives, " << dq_sources.size()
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
