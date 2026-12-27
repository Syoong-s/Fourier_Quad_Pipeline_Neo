#ifndef GENERAL_EXPOSURE_LIST_HPP
#define GENERAL_EXPOSURE_LIST_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace ExposureList {

struct Entry {
    std::string path;
    int chip_count = 0;
};

// ==========================================
// Function: Load a top-level pipeline exposure list
// Method: Parse path-and-chip-count records in file order and enforce a
//         caller-supplied entry limit without changing chip-count policy.
// ==========================================
bool loadPipelineList(const std::string& filename,
                      std::vector<Entry>& entries,
                      std::size_t max_entries,
                      std::string& error);

// ==========================================
// Function: Load a path-only partition list
// Method: Accept whitespace-delimited tokens and double-quoted paths.
// ==========================================
bool loadPathList(const std::string& filename,
                  std::vector<std::string>& paths,
                  std::size_t max_entries,
                  std::string& error);

// ==========================================
// Function: Read image paths published by the initializer
// Method: Preserve internal spaces in each line. Dataset discovery needs
//         only the first non-empty record of an exposure.
// ==========================================
bool loadImageList(const std::string& filename,
                   std::vector<std::string>& images,
                   std::string& error,
                   bool first_only = false);

}  // namespace ExposureList

#endif  // GENERAL_EXPOSURE_LIST_HPP
