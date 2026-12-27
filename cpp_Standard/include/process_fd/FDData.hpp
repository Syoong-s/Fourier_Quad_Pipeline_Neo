#ifndef FD_DATA_HPP
#define FD_DATA_HPP

#include "FDConfig.hpp"

#include <algorithm>
#include <vector>

// ==========================================
// FDData - In-memory shear catalog data (replaces Fortran common blocks)
// Method: All per-source arrays collected in one struct so they can be passed
//         as a single reference instead of through global common blocks.
// ==========================================
struct FDData {
    // Shear variables (shear_data_pass)
    std::vector<float> x1, x2;    // gf1, gf2 (field distortion)
    std::vector<float> y1, y2;    // g1, g2  (galaxy shear)
    std::vector<float> de1, de2;  // de∓h1, de±h1 (response, PDF mode)
    std::vector<float> ww;      // Jackknife weight = ±1/sqrt((g1/de)²+(g2/de)²)
    int ng = 0;

    // Additional variables (additional_data_pass)
    std::vector<float> star_mag;           // selected FD star-bar magnitude
    std::vector<float> sizerel;            // relative size
    std::vector<float> src_snr;            // source SNR
    std::vector<float> rra, ddec;          // RA, Dec (degrees)
    std::vector<int>   iexpo;              // exposure index (per-exposure mode)
    std::vector<float> snrf;               // SNR_F (per-exposure mode)

    // Jackknife region assignment
    std::vector<int>   labels;

    // ==========================================
    // Function: Grow aligned source fields for the active FD mode
    // Method: Allocate only on demand. The configured bound applies to accepted
    //         rows, so a manager or an idle worker consumes no catalogue space.
    // ==========================================
    void reserve(int capacity) {
        const auto grow = [capacity](auto& column) {
            column.reserve(capacity);
            column.resize(capacity);
        };
        grow(x1); grow(x2);
        grow(y1); grow(y2);
        grow(de1); grow(de2);
        grow(star_mag);
        grow(sizerel); grow(src_snr);
        if constexpr (FDConfig::FD_USE_SWSE_DATA) grow(ww);
        if constexpr (FDConfig::FD_PER_EXPOSURE_STAR_BAR) {
            grow(iexpo); grow(snrf);
        }
        if constexpr (FDConfig::FD_USE_JACKKNIFE) {
            grow(rra); grow(ddec);
        }
    }

    // ==========================================
    // Function: Make room for one additional accepted row
    // Method: Double the active extent up to the per-rank limit. Keep the
    //         current row index unchanged until every field has been stored.
    // ==========================================
    bool ensureRow() {
        if (ng >= FDConfig::nmax_per_core) return false;
        if (static_cast<std::size_t>(ng) >= x1.size()) {
            const int next = ng > FDConfig::nmax_per_core / 2
                ? FDConfig::nmax_per_core : std::max(1024, ng * 2);
            reserve(std::min(FDConfig::nmax_per_core, next));
        }
        return true;
    }

    // ==========================================
    // Function: Release fields consumed by the stellar-locus selection
    // Method: Leave only compacted estimators and optional sky coordinates.
    // ==========================================
    void finishSelection() {
        std::vector<float>().swap(star_mag);
        std::vector<float>().swap(sizerel);
        std::vector<float>().swap(src_snr);
        std::vector<float>().swap(snrf);
        std::vector<float>().swap(ww);
        std::vector<int>().swap(iexpo);
    }
};

#endif  // FD_DATA_HPP
