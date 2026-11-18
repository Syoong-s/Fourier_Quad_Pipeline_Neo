#ifndef ASTROCAT_CONFIG_HPP
#define ASTROCAT_CONFIG_HPP

#include "LensingConfig.hpp"
#include "pathconfig.hpp"

namespace AstroCatConfig {

// true means raw files begin with data; false skips exactly one input header.
inline constexpr bool ASTROCAT_ADD_HEADER = true;

inline constexpr int ASTROCAT_READ_STRATEGY = 2;  // 1: byte ranges, 2: dynamically dispatched whole files.
static_assert(ASTROCAT_READ_STRATEGY == 1 || ASTROCAT_READ_STRATEGY == 2,
              "ASTROCAT_READ_STRATEGY must be 1 or 2");

inline constexpr const char* ASTROCAT_EXISTING_POLICY = "fail";

}  // namespace AstroCatConfig

#endif  // ASTROCAT_CONFIG_HPP
