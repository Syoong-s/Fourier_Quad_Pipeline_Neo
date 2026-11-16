#ifndef INIT_CONFIG_HPP
#define INIT_CONFIG_HPP

#include "pathconfig.hpp"

// ==========================================
// InitConfig - Initializer, archive, detector, and exposure-list defaults
// Method: Edit this file for one site's usual dataset.
// ==========================================

#include <string>
#include <variant>
#include <vector>

namespace InitConfig {

using ExtensionSelector = std::variant<std::string, int>;

struct DatasetSpec {
    std::string target;  // Dataset output directory name.
    std::string prefix;  // Archive basename prefix.
};

// {"Target1", "Prefix1"}, {"Target2", "Prefix2"} ...
inline const std::vector<DatasetSpec> DATASETS = {
    {"gband", "c4d_"}
};  // Datasets processed sequentially.
// "Contains1", "Contains2" ...
inline const std::vector<std::string> CONTAINS = {"v1"};  // OR-matched archive basename tokens.

inline constexpr int DecomType = 2;  // 1: Science/DQ share each archive; 2: separate roots.
inline constexpr int Init_Dq = 1;  // 0: Science only; 1: also extract DQ.
// Empty disables extension filtering. Use "SCI"/"DQ"
// for layered archives, a full EXTNAME, or an integer FITS extension number
// (1 is the first extension after PRIMARY). Each CCD's sole image bypasses selection.
inline const ExtensionSelector Science_Ext = std::string{};
inline const ExtensionSelector Dq_Ext = std::string{};

// Input archive and detector naming conventions.
inline constexpr const char* ARCHIVE_SUFFIX = ".fits.fz";
inline constexpr const char* CCDNUM_KEYWORD = "CCDNUM";
inline constexpr const char* DQ_STEM_REPLACE_FROM = "ood";
inline constexpr const char* DQ_STEM_REPLACE_TO = "ooi";

inline constexpr const char* EXISTING = "fail";  // Existing-output policy.
inline constexpr int F77_MAX_PATH = 0;  // Generated-path compatibility limit; zero disables it.

}  // namespace InitConfig

#endif  // INIT_CONFIG_HPP
