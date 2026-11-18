#ifndef EXTCAT_CONFIG_HPP
#define EXTCAT_CONFIG_HPP

// ==========================================
// ExtCatConfig - External source-catalog repartitioning defaults
// Method: Derive the tile output from the main pipeline SOURCE_CAT while keeping raw-input,
//         parsing, and optional projection controls together for the first workflow phase.
//
// Note: CatalogLayout requires RA, Dec, and ZP. Each magnitude is optional:
//       set its raw one-based column to zero when that band is unavailable.
//       Non-required fields may remain in the physical row but are not
//       represented in the layout or consumed by downstream algorithms.
// ==========================================

#include "LensingConfig.hpp"
#include "pathconfig.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ExtCatConfig {

inline const std::vector<std::string> EXTCAT_FILENAME_TOKENS = {};  // OR-matched basename filters.
inline constexpr bool EXTCAT_RECURSIVE = true;  // Recurse below the input directory.
inline constexpr const char* EXTCAT_DELIMITER = "auto";  // Input delimiter detection mode.
inline constexpr const char* EXTCAT_HEADER_MODE = "auto";  // Input header handling mode.
inline constexpr const char* EXTCAT_MALFORMED_POLICY = "fail";  // Malformed-row handling policy.
inline constexpr const char* EXTCAT_EXISTING_POLICY = "fail";  // Existing-tile handling policy.
inline constexpr int EXTCAT_READ_STRATEGY = 1;  // 1: byte ranges, 2: dynamically dispatched whole files.
static_assert(EXTCAT_READ_STRATEGY == 1 || EXTCAT_READ_STRATEGY == 2,
              "EXTCAT_READ_STRATEGY must be 1 or 2");
inline constexpr std::uint64_t EXTCAT_CHUNK_MIB = 64;  // Byte-range size or whole-file output flush threshold in MiB.
// Pass-through external-catalog width only. CatalogLayout uses this value only
// when explicit projection is disabled; downstream phases must consume the
// resolved runtime layout instead of deriving offsets from this constant.
inline constexpr std::size_t EXTCAT_TOTAL_COLUMNS = 18;  // Pass-through external catalog width.
inline constexpr bool EXTCAT_USE_EXPLICIT_COLUMNS = false;  // Enable ordered column projection.
inline const std::vector<std::size_t> EXTCAT_INPUT_COLUMNS_ONE_BASED = {
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
};  // Raw one-based columns emitted in output order.
inline constexpr bool EXTCAT_USE_EXPLICIT_COORDINATE_COLUMNS = false;  // Override named-field discovery.
// Named field identities in the raw input schema (one-based). RA, Dec, and ZP
// must be positive. A zero magnitude position means that band is unavailable.
// Edit positive identities together with EXTCAT_TOTAL_COLUMNS when adopting a
// different pass-through extcat schema.
inline constexpr std::size_t EXTCAT_RA_COLUMN_ONE_BASED = 5;  // Raw one-based RA column.
inline constexpr std::size_t EXTCAT_DEC_COLUMN_ONE_BASED = 6;  // Raw one-based Dec column.
inline constexpr std::size_t EXTCAT_MAG_G_COLUMN_ONE_BASED = 7;  // Raw one-based g-magnitude column.
inline constexpr std::size_t EXTCAT_MAG_R_COLUMN_ONE_BASED = 9;  // Raw one-based r-magnitude column.
inline constexpr std::size_t EXTCAT_MAG_I_COLUMN_ONE_BASED = 11;  // Raw one-based i-magnitude column.
inline constexpr std::size_t EXTCAT_MAG_Z_COLUMN_ONE_BASED = 13;  // Raw one-based z-magnitude column.
inline constexpr std::size_t EXTCAT_MAG_Y_COLUMN_ONE_BASED = 15;  // Raw one-based y-magnitude column.
inline constexpr std::size_t EXTCAT_ZP_COLUMN_ONE_BASED = 17;  // Raw one-based photo-z column.

}  // namespace ExtCatConfig

#endif  // EXTCAT_CONFIG_HPP
