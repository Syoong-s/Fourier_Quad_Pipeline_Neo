#include "process_extcat/process_extcat.hpp"

#include "general/MPIScheduler.hpp"
#include "general/PathUtils.hpp"
#include "pathconfig.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

// ==========================================
// Structure: Describe one inspected input catalog
// Method: Retain its path, first data position, delimiter, output projection, raw coordinate columns,
//         and root-only output header for deterministic merging.
// ==========================================
struct FileMetadata {
    CatalogTilePipeline::InputFile input;
    ProcessExtcat::Delimiter delimiter = ProcessExtcat::Delimiter::Whitespace;
    std::size_t input_column_count = 0;
    std::size_t ra_column = 4;
    std::size_t dec_column = 5;
    std::vector<std::size_t> columns;
    std::vector<std::string> output_header;
};

// ==========================================
// Function: Trim ASCII whitespace from both ends of a string
// Method: Find the first and last non-space bytes without locale-dependent mutation.
// ==========================================
std::string trim(const std::string& value) {
    const std::size_t first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return std::string();
    }
    const std::size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

// ==========================================
// Function: Convert an ASCII identifier to lowercase
// Method: Lowercase each unsigned byte for case-insensitive schema matching.
// ==========================================
std::string lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char character) {
        if (character >= 'A' && character <= 'Z') {
            return static_cast<char>(character - 'A' + 'a');
        }
        return static_cast<char>(character);
    });
    return value;
}

// ==========================================
// Function: Remove an optional UTF-8 byte-order mark from the first field
// Method: Erase the three BOM bytes after delimiter parsing so headers and data share behavior.
// ==========================================
void stripUtf8Bom(std::vector<std::string>& tokens) {
    if (!tokens.empty() && tokens.front().size() >= 3
        && static_cast<unsigned char>(tokens.front()[0]) == 0xef
        && static_cast<unsigned char>(tokens.front()[1]) == 0xbb
        && static_cast<unsigned char>(tokens.front()[2]) == 0xbf) {
        tokens.front().erase(0, 3);
    }
}

// ==========================================
// Function: Test a basename against repeatable substring filters
// Method: Select every file when no filters exist, otherwise apply case-sensitive OR semantics.
// ==========================================
bool matchesFilenameTokens(const std::string& basename,
                           const std::vector<std::string>& tokens) {
    if (tokens.empty()) {
        return true;
    }
    return std::any_of(tokens.begin(), tokens.end(), [&](const std::string& token) {
        return basename.find(token) != std::string::npos;
    });
}

// ==========================================
// Function: Resolve the effective delimiter for one representative line
// Method: Honor explicit configuration or infer comma, tab, then generic whitespace.
// ==========================================
ProcessExtcat::Delimiter resolveDelimiter(ProcessExtcat::Delimiter configured,
                                          const std::string& line) {
    if (configured != ProcessExtcat::Delimiter::Auto) {
        return configured;
    }
    if (line.find(',') != std::string::npos) {
        return ProcessExtcat::Delimiter::Comma;
    }
    if (line.find('\t') != std::string::npos) {
        return ProcessExtcat::Delimiter::Tab;
    }
    return ProcessExtcat::Delimiter::Whitespace;
}

// ==========================================
// Function: Split one delimited catalog record
// Method: Use stream tokenization for whitespace and a quote-aware finite-state parser
//         for comma or tab input.
// ==========================================
std::vector<std::string> splitLine(const std::string& line,
                                   ProcessExtcat::Delimiter delimiter) {
    std::vector<std::string> tokens;
    if (delimiter == ProcessExtcat::Delimiter::Whitespace
        || delimiter == ProcessExtcat::Delimiter::Auto) {
        std::istringstream input(line);
        std::string token;
        while (input >> token) {
            tokens.push_back(token);
        }
        stripUtf8Bom(tokens);
        return tokens;
    }

    const char separator = delimiter == ProcessExtcat::Delimiter::Comma ? ',' : '\t';
    std::string token;
    bool quoted = false;
    for (std::size_t index = 0; index < line.size(); ++index) {
        const char character = line[index];
        if (character == '"') {
            if (quoted && index + 1 < line.size() && line[index + 1] == '"') {
                token.push_back('"');
                ++index;
            } else {
                quoted = !quoted;
            }
        } else if (character == separator && !quoted) {
            tokens.push_back(trim(token));
            token.clear();
        } else {
            token.push_back(character);
        }
    }
    if (quoted) {
        throw std::runtime_error("unterminated quoted field");
    }
    tokens.push_back(trim(token));
    stripUtf8Bom(tokens);
    return tokens;
}

// ==========================================
// Function: Parse one finite floating-point catalog token
// Method: Use strtod with complete-consumption, range, and finiteness checks.
// ==========================================
bool parseFiniteDouble(const std::string& token, double& value) {
    if (token.empty()) {
        return false;
    }
    errno = 0;
    char* end = nullptr;
    const char* begin = token.c_str();
    value = std::strtod(begin, &end);
    return end != begin && end != nullptr && end == begin + token.size() && errno != ERANGE
           && std::isfinite(value);
}

// ==========================================
// Function: Locate named celestial-coordinate columns
// Method: Match unique ra and dec field names case-insensitively without constraining any
//         other input or output column.
// ==========================================
bool findNamedCoordinateColumns(const std::vector<std::string>& tokens,
                                std::size_t& ra_column,
                                std::size_t& dec_column) {
    std::map<std::string, std::size_t> positions;
    std::set<std::string> duplicate_names;
    for (std::size_t index = 0; index < tokens.size(); ++index) {
        const std::string name = lowercase(trim(tokens[index]));
        if (!name.empty() && !positions.emplace(name, index).second) {
            duplicate_names.insert(name);
        }
    }
    const auto ra_position = positions.find("ra");
    const auto dec_position = positions.find("dec");
    if (ra_position == positions.end() || dec_position == positions.end()
        || duplicate_names.count("ra") != 0 || duplicate_names.count("dec") != 0) {
        return false;
    }
    ra_column = ra_position->second;
    dec_column = dec_position->second;
    return true;
}

// ==========================================
// Function: Build one output projection and header
// Method: Preserve every input column when projection is disabled, otherwise retain the
//         configured order; use input names when available and stable generic names otherwise.
// ==========================================
void configureMetadataSchema(const std::vector<std::string>& tokens,
                             bool tokens_are_header,
                             const ProcessExtcat::Config& config,
                             FileMetadata& metadata) {
    if (tokens.empty()) {
        throw std::runtime_error("catalog schema contains no columns");
    }
    metadata.input_column_count = tokens.size();
    metadata.ra_column = config.ra_column;
    metadata.dec_column = config.dec_column;
    if (tokens_are_header && !config.use_explicit_coordinate_columns) {
        std::size_t named_ra = 0;
        std::size_t named_dec = 0;
        if (findNamedCoordinateColumns(tokens, named_ra, named_dec)) {
            metadata.ra_column = named_ra;
            metadata.dec_column = named_dec;
        }
    }
    if (metadata.ra_column >= tokens.size() || metadata.dec_column >= tokens.size()) {
        throw std::runtime_error(
            "catalog has " + std::to_string(tokens.size())
            + " fields but RA/Dec columns are "
            + std::to_string(metadata.ra_column + 1) + "/"
            + std::to_string(metadata.dec_column + 1));
    }

    metadata.columns.clear();
    if (config.use_explicit_columns) {
        metadata.columns = config.input_columns;
    } else {
        metadata.columns.reserve(tokens.size());
        for (std::size_t index = 0; index < tokens.size(); ++index) {
            metadata.columns.push_back(index);
        }
    }
    if (config.expected_output_columns != 0
        && metadata.columns.size() != config.expected_output_columns) {
        throw std::runtime_error(
            "catalog emits " + std::to_string(metadata.columns.size())
            + " fields but CatalogLayout requires "
            + std::to_string(config.expected_output_columns));
    }

    metadata.output_header.clear();
    metadata.output_header.reserve(metadata.columns.size());
    for (const std::size_t column : metadata.columns) {
        if (column >= tokens.size()) {
            throw std::runtime_error(
                "catalog has " + std::to_string(tokens.size())
                + " fields but the projection requests field "
                + std::to_string(column + 1));
        }
        if (tokens_are_header) {
            std::string name = trim(tokens[column]);
            std::replace_if(name.begin(), name.end(), [](unsigned char character) {
                return character == ' ' || character == '\t';
            }, '_');
            metadata.output_header.push_back(
                name.empty() ? "column_" + std::to_string(column + 1) : name);
        } else {
            metadata.output_header.push_back("column_" + std::to_string(column + 1));
        }
    }
}

// ==========================================
// Function: Project and validate one raw record
// Method: Read finite RA/Dec directly from raw columns, enforce stable width in pass-through
//         mode, and copy the configured output fields without requiring numeric payloads.
// ==========================================
bool projectRow(const std::vector<std::string>& tokens,
                const FileMetadata& metadata,
                bool require_exact_width,
                std::vector<std::string>& projected,
                double& ra,
                double& dec,
                std::string& error) {
    if (require_exact_width && tokens.size() != metadata.input_column_count) {
        error = "record has " + std::to_string(tokens.size())
                + " fields but the pass-through schema requires "
                + std::to_string(metadata.input_column_count);
        return false;
    }
    if (metadata.ra_column >= tokens.size() || metadata.dec_column >= tokens.size()) {
        error = "record has " + std::to_string(tokens.size())
                + " fields but RA/Dec columns are "
                + std::to_string(metadata.ra_column + 1) + "/"
                + std::to_string(metadata.dec_column + 1);
        return false;
    }
    if (!parseFiniteDouble(trim(tokens[metadata.ra_column]), ra)) {
        error = "RA field " + std::to_string(metadata.ra_column + 1)
                + " is not a finite number: " + trim(tokens[metadata.ra_column]);
        return false;
    }
    if (!parseFiniteDouble(trim(tokens[metadata.dec_column]), dec)) {
        error = "Dec field " + std::to_string(metadata.dec_column + 1)
                + " is not a finite number: " + trim(tokens[metadata.dec_column]);
        return false;
    }

    projected.clear();
    projected.reserve(metadata.columns.size());
    for (const std::size_t column : metadata.columns) {
        if (column >= tokens.size()) {
            error = "record has " + std::to_string(tokens.size())
                    + " fields but the projection requests field "
                    + std::to_string(column + 1);
            return false;
        }
        projected.push_back(trim(tokens[column]));
    }
    return true;
}

// ==========================================
// Function: Join one projected output record
// Method: Emit the selected tokens in exact configured order with whitespace separation.
// ==========================================
std::string joinProjectedRow(const std::vector<std::string>& projected) {
    std::ostringstream output;
    for (std::size_t index = 0; index < projected.size(); ++index) {
        if (index > 0) {
            output << ' ';
        }
        output << projected[index];
    }
    return output.str();
}

// ==========================================
// Function: Construct one projected commented output header
// Method: Join the validated effective field names with one leading hash marker.
// ==========================================
std::string outputHeader(const std::vector<std::string>& columns) {
    std::ostringstream output;
    output << "# ";
    for (std::size_t index = 0; index < columns.size(); ++index) {
        if (index > 0) {
            output << ' ';
        }
        output << columns[index];
    }
    return output.str();
}

// ==========================================
// Function: Discover all selected raw catalog files
// Method: Traverse one immutable input root, select regular files by basename substring OR,
//         canonicalize and deduplicate paths, then return deterministic lexical order.
// ==========================================
std::vector<fs::path> discoverInputFiles(const ProcessExtcat::Config& config) {
    std::set<fs::path> unique_paths;
    std::error_code iterator_error;

    if (config.recursive) {
        fs::recursive_directory_iterator iterator(
            config.input_directory, fs::directory_options::none, iterator_error);
        const fs::recursive_directory_iterator end;
        if (iterator_error) {
            throw std::runtime_error("cannot scan input directory: " + iterator_error.message());
        }
        while (iterator != end) {
            const fs::directory_entry entry = *iterator;
            std::error_code type_error;
            const bool regular = entry.is_regular_file(type_error);
            if (type_error) {
                throw std::runtime_error("cannot inspect input entry " + entry.path().string()
                                         + ": " + type_error.message());
            }
            if (regular
                && matchesFilenameTokens(entry.path().filename().string(), config.filename_tokens)) {
                unique_paths.insert(PathUtils::normalizedAbsolute(entry.path()));
            }
            iterator.increment(iterator_error);
            if (iterator_error) {
                throw std::runtime_error("input traversal failed: " + iterator_error.message());
            }
        }
    } else {
        fs::directory_iterator iterator(config.input_directory, iterator_error);
        const fs::directory_iterator end;
        if (iterator_error) {
            throw std::runtime_error("cannot scan input directory: " + iterator_error.message());
        }
        while (iterator != end) {
            const fs::directory_entry entry = *iterator;
            std::error_code type_error;
            const bool regular = entry.is_regular_file(type_error);
            if (type_error) {
                throw std::runtime_error("cannot inspect input entry " + entry.path().string()
                                         + ": " + type_error.message());
            }
            if (regular
                && matchesFilenameTokens(entry.path().filename().string(), config.filename_tokens)) {
                unique_paths.insert(PathUtils::normalizedAbsolute(entry.path()));
            }
            iterator.increment(iterator_error);
            if (iterator_error) {
                throw std::runtime_error("input traversal failed: " + iterator_error.message());
            }
        }
    }

    if (unique_paths.empty()) {
        throw std::runtime_error("no regular input files matched the configured basename filters");
    }
    return std::vector<fs::path>(unique_paths.begin(), unique_paths.end());
}

// ==========================================
// Function: Inspect one raw catalog schema and locate its first data record
// Method: Detect delimiters and general headers, resolve coordinate columns separately from
//         output projection, and validate the first celestial-coordinate row.
// ==========================================
FileMetadata inspectFile(const fs::path& path, const ProcessExtcat::Config& config) {
    std::ifstream input(path, std::ios::binary);
    if (!input.is_open()) {
        throw std::runtime_error("cannot open input catalog: " + path.string());
    }

    FileMetadata metadata;
    metadata.input.path = path;
    bool header_seen = false;
    bool schema_configured = false;
    ProcessExtcat::Delimiter resolved_delimiter = config.delimiter;
    std::uint64_t line_number = 0;
    std::string line;
    while (true) {
        const std::streampos line_position = input.tellg();
        if (!std::getline(input, line)) {
            break;
        }
        ++line_number;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        const std::string stripped = trim(line);
        if (stripped.empty()) {
            continue;
        }

        const bool commented = stripped.front() == '#';
        const std::string candidate = commented ? trim(stripped.substr(1)) : stripped;
        if (candidate.empty()) {
            continue;
        }

        const ProcessExtcat::Delimiter candidate_delimiter =
            resolveDelimiter(config.delimiter, candidate);
        std::vector<std::string> tokens;
        try {
            tokens = splitLine(candidate, candidate_delimiter);
        } catch (const std::exception& exception) {
            throw std::runtime_error("cannot parse leading record in " + path.string()
                                     + ": " + exception.what());
        }

        std::size_t named_ra = 0;
        std::size_t named_dec = 0;
        const bool named_coordinates = findNamedCoordinateColumns(
            tokens, named_ra, named_dec);
        const bool header_allowed = config.header_mode != ProcessExtcat::HeaderMode::Absent;
        const bool header_candidate = header_allowed && !header_seen
                                      && (named_coordinates
                                          || (commented
                                              && config.header_mode
                                                     == ProcessExtcat::HeaderMode::Present));
        if (header_candidate) {
            configureMetadataSchema(tokens, true, config, metadata);
            header_seen = true;
            schema_configured = true;
            resolved_delimiter = candidate_delimiter;
            continue;
        }
        if (commented) {
            continue;
        }

        if (!schema_configured) {
            configureMetadataSchema(tokens, false, config, metadata);
            schema_configured = true;
        }
        std::vector<std::string> projected;
        double ra = 0.0;
        double dec = 0.0;
        std::string row_error;
        const bool coordinate_row = projectRow(
            tokens, metadata, !config.use_explicit_columns, projected, ra, dec, row_error);

        if (!coordinate_row && header_allowed && !header_seen) {
            configureMetadataSchema(tokens, true, config, metadata);
            header_seen = true;
            schema_configured = true;
            resolved_delimiter = candidate_delimiter;
            continue;
        }
        if (!coordinate_row) {
            throw std::runtime_error("cannot identify the first data row in " + path.string()
                                     + ": " + row_error
                                     + "; set coordinate columns for a nonstandard schema");
        }
        if (config.header_mode == ProcessExtcat::HeaderMode::Present && !header_seen) {
            throw std::runtime_error("--header present was requested but no header was found in "
                                     + path.string());
        }
        if (line_position < 0) {
            throw std::runtime_error("cannot determine data offset in " + path.string());
        }
        metadata.input.data_offset = static_cast<std::uint64_t>(line_position);
        metadata.input.data_line = line_number;
        metadata.delimiter = resolveDelimiter(resolved_delimiter, candidate);
        return metadata;
    }

    throw std::runtime_error(
        "input catalog contains no row with finite RA/Dec: " + path.string());
}

// ==========================================
// Function: Validate merged output schema compatibility
// Method: Require every input file to produce the same projected header before any MPI task
//         can concatenate their rows into shared tile files.
// ==========================================
void validateCompatibleOutputSchemas(const std::vector<FileMetadata>& metadata) {
    if (metadata.empty()) {
        throw std::runtime_error("no inspected input metadata is available");
    }
    const std::vector<std::string>& expected = metadata.front().output_header;
    for (std::size_t index = 1; index < metadata.size(); ++index) {
        if (metadata[index].output_header != expected) {
            throw std::runtime_error(
                "projected output schema differs between "
                + metadata.front().input.path.string() + " and "
                + metadata[index].input.path.string());
        }
    }
}

// ==========================================
// Function: Broadcast each file's external catalog schema
// Method: Share the variable projection, delimiter, and raw coordinate indices
//         needed by the row adapter.
// ==========================================
void broadcastMetadata(std::vector<FileMetadata>& metadata,
                       int root_rank) {
    const int rank = MPIScheduler::state.rank;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    int count = 0;
    if (rank == root_rank) {
        count = metadata.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
                    ? -1
                    : static_cast<int>(metadata.size());
    }
    MPI_Bcast(&count, 1, MPI_INT, root_rank, communicator);
    if (count < 0) {
        throw std::runtime_error("input file count exceeds MPI int range");
    }
    if (rank != root_rank) {
        metadata.resize(static_cast<std::size_t>(count));
    }

    for (int item = 0; item < count; ++item) {
        FileMetadata& file = metadata[static_cast<std::size_t>(item)];
        std::uint64_t schema[] = {
            static_cast<std::uint64_t>(file.input_column_count),
            static_cast<std::uint64_t>(file.ra_column),
            static_cast<std::uint64_t>(file.dec_column),
        };
        MPI_Bcast(schema, 3, MPI_UINT64_T, root_rank, communicator);
        if (rank != root_rank) {
            for (std::uint64_t value : schema) {
                if (value > std::numeric_limits<std::size_t>::max()) {
                    throw std::runtime_error("received catalog metadata outside size_t range");
                }
            }
            file.input_column_count = static_cast<std::size_t>(schema[0]);
            file.ra_column = static_cast<std::size_t>(schema[1]);
            file.dec_column = static_cast<std::size_t>(schema[2]);
        }

        int delimiter = rank == root_rank ? static_cast<int>(file.delimiter) : 0;
        MPI_Bcast(&delimiter, 1, MPI_INT, root_rank, communicator);
        if (rank != root_rank) {
            file.delimiter = static_cast<ProcessExtcat::Delimiter>(delimiter);
        }

        int column_count = 0;
        if (rank == root_rank) {
            column_count = file.columns.size()
                               > static_cast<std::size_t>(std::numeric_limits<int>::max())
                               ? -1
                               : static_cast<int>(file.columns.size());
        }
        MPI_Bcast(&column_count, 1, MPI_INT, root_rank, communicator);
        if (column_count <= 0) {
            throw std::runtime_error("projected column count is outside MPI int range");
        }
        std::vector<std::uint64_t> columns(static_cast<std::size_t>(column_count), 0);
        if (rank == root_rank) {
            for (std::size_t index = 0; index < file.columns.size(); ++index) {
                columns[index] = static_cast<std::uint64_t>(file.columns[index]);
            }
        }
        MPI_Bcast(columns.data(), static_cast<int>(columns.size()), MPI_UINT64_T,
                  root_rank, communicator);
        if (rank != root_rank) {
            file.columns.resize(columns.size());
            for (std::size_t index = 0; index < columns.size(); ++index) {
                if (columns[index]
                    > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
                    throw std::runtime_error("received a column index outside size_t range");
                }
                file.columns[index] = static_cast<std::size_t>(columns[index]);
            }
        }
    }
}

}  // namespace

namespace ProcessExtcat {

// ==========================================
// Function: Return the legacy DES Y6 GOLD reference schema
// Method: Retain the immutable 18-field API reference without constraining generated width.
// ==========================================
const std::array<std::string, kCanonicalColumnCount>& canonicalColumnNames() {
    static const std::array<std::string, kCanonicalColumnCount> names = {
        "flags_footprint",
        "flags_foreground",
        "flags_gold",
        "ext_mash",
        "ra",
        "dec",
        "bdf_mag_g",
        "bdf_mag_err_g",
        "bdf_mag_r",
        "bdf_mag_err_r",
        "bdf_mag_i",
        "bdf_mag_err_i",
        "bdf_mag_z",
        "bdf_mag_err_z",
        "bdf_mag_y",
        "bdf_mag_err_y",
        "dnf_z",
        "dnf_zsigma",
    };
    return names;
}

// ==========================================
// Function: Normalize and validate external-catalog tiler configuration
// Method: Canonicalize paths and reject unsafe overlap, empty filters, invalid mappings,
//         and unsupported task sizes before collective processing begins.
// ==========================================
void normalizeAndValidateConfig(Config& config) {
    if (config.input_directory.empty()) {
        throw std::runtime_error("input directory must be provided");
    }
    if (config.output_directory.empty()) {
        throw std::runtime_error("output directory must be provided");
    }
    config.input_directory = PathUtils::normalizedAbsolute(config.input_directory);
    config.output_directory = PathUtils::normalizedAbsolute(config.output_directory);

    if (!fs::exists(config.input_directory) || !fs::is_directory(config.input_directory)) {
        throw std::runtime_error("input path is not a directory: "
                                 + config.input_directory.string());
    }
    if (config.input_directory == config.output_directory
        || PathUtils::isPathWithin(config.output_directory,
                                   config.input_directory)) {
        throw std::runtime_error("output directory must not equal or be below the input directory");
    }
    if (fs::exists(config.output_directory) && !fs::is_directory(config.output_directory)) {
        throw std::runtime_error("output path exists but is not a directory: "
                                 + config.output_directory.string());
    }
    if (config.chunk_bytes == 0) {
        throw std::runtime_error("chunk byte size must be positive");
    }
    if (config.read_strategy != ReadStrategy::ByteRanges
        && config.read_strategy != ReadStrategy::WholeFiles) {
        throw std::runtime_error("extcat read strategy must be 1 or 2");
    }
    for (const std::string& token : config.filename_tokens) {
        if (token.empty()) {
            throw std::runtime_error("filename filter tokens must not be empty");
        }
    }
    if (config.use_explicit_columns && config.input_columns.empty()) {
        throw std::runtime_error("explicit column list must not be empty");
    }
    if (config.ra_column == config.dec_column) {
        throw std::runtime_error("RA and Dec input columns must be distinct");
    }
}

}  // namespace ProcessExtcat

namespace {

// ==========================================
// Function: Convert configured delimiter text
// Method: Map the documented ProcessConfig strings to the reusable parser enum.
// ==========================================
ProcessExtcat::Delimiter configuredDelimiter(const std::string& value) {
    if (value == "auto") {
        return ProcessExtcat::Delimiter::Auto;
    }
    if (value == "whitespace") {
        return ProcessExtcat::Delimiter::Whitespace;
    }
    if (value == "comma") {
        return ProcessExtcat::Delimiter::Comma;
    }
    if (value == "tab") {
        return ProcessExtcat::Delimiter::Tab;
    }
    throw std::runtime_error(
        "extcat delimiter must be auto, whitespace, comma, or tab");
}

// ==========================================
// Function: Convert configured header-mode text
// Method: Map automatic, required, and absent header modes to the reusable enum.
// ==========================================
ProcessExtcat::HeaderMode configuredHeaderMode(const std::string& value) {
    if (value == "auto") {
        return ProcessExtcat::HeaderMode::Auto;
    }
    if (value == "present") {
        return ProcessExtcat::HeaderMode::Present;
    }
    if (value == "absent") {
        return ProcessExtcat::HeaderMode::Absent;
    }
    throw std::runtime_error("extcat header mode must be auto, present, or absent");
}

// ==========================================
// Function: Convert configured malformed-row policy
// Method: Restrict the integrated phase to the reusable fail and skip behaviors.
// ==========================================
ProcessExtcat::MalformedPolicy configuredMalformedPolicy(const std::string& value) {
    if (value == "fail") {
        return ProcessExtcat::MalformedPolicy::Fail;
    }
    if (value == "skip") {
        return ProcessExtcat::MalformedPolicy::Skip;
    }
    throw std::runtime_error("extcat malformed policy must be fail or skip");
}

// ==========================================
// Function: Convert configured existing-output policy
// Method: Restrict publication to fail-safe refusal or transactional overwrite.
// ==========================================
ProcessExtcat::ExistingPolicy configuredExtcatExistingPolicy(const std::string& value) {
    if (value == "fail") {
        return ProcessExtcat::ExistingPolicy::Fail;
    }
    if (value == "overwrite") {
        return ProcessExtcat::ExistingPolicy::Overwrite;
    }
    throw std::runtime_error("extcat existing policy must be fail or overwrite");
}

// ==========================================
// Function: Build reusable tiler configuration from pipeline options
// Method: Convert variable one-based output and coordinate columns plus MiB task sizes while
//         preserving every validated parser and publication setting.
// ==========================================
ProcessExtcat::Config buildIntegratedConfig(const RuntimeConfig& runtime_config) {
    const ExtCatRuntimeConfig& extcat = runtime_config.extcat;
    constexpr std::uint64_t bytes_per_mib = 1024ULL * 1024ULL;
    if (extcat.chunk_mib == 0
        || extcat.chunk_mib
               > std::numeric_limits<std::uint64_t>::max() / bytes_per_mib) {
        throw std::runtime_error("extcat chunk MiB must be a positive uint64 value");
    }

    ProcessExtcat::Config config;
    config.input_directory = extcat.input_directory;
    config.output_directory = extcat.output_directory;
    config.filename_tokens = extcat.filename_tokens;
    config.recursive = extcat.recursive;
    config.delimiter = configuredDelimiter(extcat.delimiter);
    config.header_mode = configuredHeaderMode(extcat.header_mode);
    config.malformed_policy = configuredMalformedPolicy(extcat.malformed_policy);
    config.existing_policy = configuredExtcatExistingPolicy(
        extcat.existing_policy);
    config.chunk_bytes = extcat.chunk_mib * bytes_per_mib;
    config.use_explicit_columns = extcat.use_explicit_columns;
    if (config.use_explicit_columns) {
        config.input_columns.clear();
        config.input_columns.reserve(extcat.input_columns_one_based.size());
        for (const std::size_t one_based : extcat.input_columns_one_based) {
            if (one_based == 0) {
                throw std::runtime_error(
                    "extcat explicit columns must use positive one-based indices");
            }
            config.input_columns.push_back(one_based - 1);
        }
    }
    config.use_explicit_coordinate_columns =
        extcat.use_explicit_coordinate_columns;
    if (extcat.ra_column_one_based == 0
        || extcat.dec_column_one_based == 0) {
        throw std::runtime_error(
            "extcat coordinate columns must use positive one-based indices");
    }
    config.ra_column = extcat.ra_column_one_based - 1;
    config.dec_column = extcat.dec_column_one_based - 1;
    return config;
}

}  // namespace

// ==========================================
// Function: Adapt external catalogs to the shared MPI tiler
// Method: Resolve each file's schema, then parse and project rows while the
//         common pipeline manages scheduling, deduplication and publication.
// ==========================================
int process_extcat(ProcessExtcat::Config config) {
    bool local_ok = true;
    std::string error;
    try {
        ProcessExtcat::normalizeAndValidateConfig(config);
    } catch (const std::exception& exception) {
        local_ok = false;
        error = exception.what();
    }
    if (!CatalogTilePipeline::collectiveSuccess(local_ok, "process_extcat configuration", error)) return 2;

    const int rank = MPIScheduler::state.rank;
    std::vector<FileMetadata> metadata;
    if (rank == 0) {
        try {
            for (const auto& path : discoverInputFiles(config)) {
                metadata.push_back(inspectFile(path, config));
            }
            validateCompatibleOutputSchemas(metadata);
        } catch (const std::exception& exception) {
            local_ok = false;
            error = exception.what();
        }
    }
    if (!CatalogTilePipeline::collectiveSuccess(local_ok, "process_extcat schema", error)) return 2;
    broadcastMetadata(metadata, 0);

    CatalogTilePipeline::Options options;
    options.phase = "process_extcat";
    options.output_directory = config.output_directory;
    options.tile_prefix = ExtCatConfig::SOURCE_CAT_TILE_PREFIX;
    if (rank == 0) options.header = outputHeader(metadata.front().output_header);
    options.read_strategy = config.read_strategy;
    options.chunk_bytes = config.chunk_bytes;
    options.skip_malformed = config.malformed_policy == ProcessExtcat::MalformedPolicy::Skip;
    options.overwrite = config.existing_policy == ProcessExtcat::ExistingPolicy::Overwrite;

    std::vector<CatalogTilePipeline::InputFile> inputs;
    if (rank == 0) {
        inputs.reserve(metadata.size());
        for (const auto& file : metadata) inputs.push_back(file.input);
    }
    return CatalogTilePipeline::run(options, std::move(inputs),
        [&](std::size_t file_index, std::uint64_t, const std::string& line, CatalogTilePipeline::Row& row) {
            const auto stripped = trim(line);
            if (stripped.empty() || stripped.front() == '#') return false;

            const auto& file = metadata[file_index];
            const auto tokens = splitLine(stripped, file.delimiter);
            std::vector<std::string> projected;
            std::string row_error;
            if (!projectRow(tokens, file, !config.use_explicit_columns,
                            projected, row.ra, row.dec, row_error)) {
                throw std::runtime_error(row_error);
            }
            row.text = joinProjectedRow(projected);
            return true;
        });
}

// ==========================================
// Function: Run external-catalog tiling from unified pipeline options
// Method: Translate and check configuration against the startup layout collectively, then
//         call the reusable implementation without owning MPI initialization or finalization.
// ==========================================
int process_extcat(const RuntimeConfig& runtime_config) {
    ProcessExtcat::Config config;
    int local_adapter_ok = 1;
    std::string local_error;
    try {
        config = buildIntegratedConfig(runtime_config);
        config.expected_output_columns = config.use_explicit_columns
            ? config.input_columns.size()
            : runtime_config.extcat.total_columns;
        if (config.expected_output_columns == 0) {
            throw std::runtime_error(
                "integrated extcat output width must be positive");
        }
    } catch (const std::exception& exception) {
        local_adapter_ok = 0;
        local_error = exception.what();
    }

    if (!CatalogTilePipeline::collectiveSuccess(local_adapter_ok != 0, "process_extcat configuration",
                                               local_error)) return 2;
    return process_extcat(config);
}
