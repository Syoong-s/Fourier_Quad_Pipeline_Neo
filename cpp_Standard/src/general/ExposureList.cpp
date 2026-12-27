#include "general/ExposureList.hpp"

#include <fstream>
#include <iomanip>
#include <utility>

namespace {

// ==========================================
// Function: Validate the shared exposure-list cardinality contract
// Method: Reject empty input and enforce a nonzero caller limit while leaving
//         protocol-specific error prefixes to the caller.
// ==========================================
bool validateCount(std::size_t count,
                   std::size_t max_entries,
                   const std::string& filename,
                   std::string& error) {
    if (count == 0) {
        error = "exposure list contains no entries: " + filename;
        return false;
    }
    if (max_entries > 0 && count > max_entries) {
        error = "exposure list exceeds the configured entry limit: " + filename;
        return false;
    }
    error.clear();
    return true;
}

}  // namespace

namespace ExposureList {

// ==========================================
// Function: Read a pipeline exposure list
// Method: Accept ordinary or quoted paths and require a complete chip count
//         even for the last record without a terminating newline.
// ==========================================
bool loadPipelineList(const std::string& filename,
                      std::vector<Entry>& entries,
                      std::size_t max_entries,
                      std::string& error) {
    entries.clear();
    std::ifstream input(filename);
    if (!input.is_open()) {
        error = "cannot open exposure list: " + filename;
        return false;
    }

    std::string path;
    int chip_count = 0;
    while (input >> std::ws && !input.eof()) {
        if (!(input >> std::quoted(path) >> chip_count) || path.empty() || chip_count < 0) {
            entries.clear();
            error = "exposure list contains an invalid record: " + filename;
            return false;
        }
        entries.push_back({std::move(path), chip_count});
    }
    if (input.bad()) {
        entries.clear();
        error = "exposure list contains an invalid record: " + filename;
        return false;
    }
    if (!validateCount(entries.size(), max_entries, filename, error)) {
        entries.clear();
        return false;
    }
    return true;
}

// ==========================================
// Function: Read a path-only list such as the FD partition list
// Method: Honor the writer's quoting and reject incomplete quoted entries.
// ==========================================
bool loadPathList(const std::string& filename,
                  std::vector<std::string>& paths,
                  std::size_t max_entries,
                  std::string& error) {
    paths.clear();
    std::ifstream input(filename);
    if (!input.is_open()) {
        error = "cannot open exposure list: " + filename;
        return false;
    }

    std::string path;
    while (input >> std::ws && !input.eof()) {
        if (!(input >> std::quoted(path)) || path.empty()) {
            paths.clear();
            error = "exposure list contains an invalid record: " + filename;
            return false;
        }
        paths.push_back(std::move(path));
    }
    if (input.bad()) {
        paths.clear();
        error = "exposure list contains an invalid record: " + filename;
        return false;
    }
    if (!validateCount(paths.size(), max_entries, filename, error)) {
        paths.clear();
        return false;
    }
    return true;
}

// ==========================================
// Function: Read the line-based chip list shared by main, rearr and FD
// Method: Remove only surrounding whitespace and paired path quotes.
//         A raw path written by Init can contain embedded spaces.
// ==========================================
bool loadImageList(const std::string& filename,
                   std::vector<std::string>& images,
                   std::string& error,
                   bool first_only) {
    images.clear();
    std::ifstream input(filename);
    if (!input.is_open()) {
        error = "cannot open per-exposure list: " + filename;
        return false;
    }
    std::string line;
    while (std::getline(input, line)) {
        const auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos) continue;
        const auto last = line.find_last_not_of(" \t\r");
        const bool quoted = last > first && line[first] == line[last]
                            && (line[first] == '"' || line[first] == '\'');
        const auto length = last - first + 1 - (quoted ? 2 : 0);
        if (length == 0) continue;
        images.emplace_back(line, first + (quoted ? 1 : 0), length);
        if (first_only) break;
    }
    if (input.bad() || images.empty()) {
        error = (input.bad() ? "cannot read per-exposure list: "
                             : "per-exposure list is empty: ") + filename;
        images.clear();
        return false;
    }
    error.clear();
    return true;
}

}  // namespace ExposureList
