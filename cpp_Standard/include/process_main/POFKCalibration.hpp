#ifndef FQ_POFK_CALIBRATION_HPP
#define FQ_POFK_CALIBRATION_HPP

#include "RuntimeConfig.hpp"
#include "general/OutputLayout.hpp"
#include "process_init/FitsExtractor.hpp"
#include "process_main/UniversalUtils.hpp"
#include <fitsio.h>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <string>

namespace POFKCalibration {
namespace fs = std::filesystem;

// Keep the exposure primary header upstream of the Stage 8 input contract.
// Resolve it only when the split CCD does not contain a usable integrated zeropoint.
inline fs::path archive(const std::string& exposure) {
    if (!RuntimeConfigStore::isInitialized()) return {};
    static const auto paths = [] {
        std::map<std::string, fs::path> result;
        const fs::path root(RuntimeConfigStore::get().init.science_root);
        if (!root.empty() && fs::is_directory(root)) {
            for (const auto& entry : fs::recursive_directory_iterator(root, fs::directory_options::skip_permission_denied)) {
                if (!fqinit::isArchive(entry.path()) || !entry.is_regular_file()) continue;
                auto item = result.emplace(fqinit::archiveStem(entry.path()), entry.path());
                if (!item.second) item.first->second.clear();
            }
        }
        return result;
    }();
    const auto found = paths.find(exposure);
    return found == paths.end() ? fs::path{} : found->second;
}

// Read an optional numeric header field without changing the FITS writer status.
inline double number(fitsfile* file, const char* key) {
    int status = 0;
    double value = std::numeric_limits<double>::quiet_NaN();
    if (file) fits_read_key(file, TDOUBLE, key, &value, nullptr, &status);
    return status ? std::numeric_limits<double>::quiet_NaN() : value;
}

// Identify calibrated integrated or per-second magnitude zeropoints.
inline bool validZp(double value) {
    return value > 15.0 && value < 40.0;
}

// Convert a rate zeropoint when the CCD or its parent supplies exposure time.
inline double fromRate(fitsfile* file, fitsfile* primary) {
    const auto rate = number(file, "MAGZPT");
    double duration = number(file, "EXPTIME");
    if (!std::isfinite(duration)) duration = number(primary, "EXPTIME");
    return validZp(rate) && duration > 0 ? rate + 2.5 * std::log10(duration)
                                        : std::numeric_limits<double>::quiet_NaN();
}

// Write detector gain sections and the integrated ADU zeropoint.
// Preserve the original calibration order used by the frozen photometric scale.
inline void writePrimary(fitsfile* output, const std::string& sciencePath, int& status) {
    fitsfile* chip = nullptr;
    fits_open_file(&chip, sciencePath.c_str(), READONLY, &status);
    if (status) return;
    for (const char* key : {"GAIN", "GAINA", "GAINB", "DATASECA", "DATASECB", "AMPSECA", "AMPSECB"}) {
        char card[FLEN_CARD];
        int readStatus = 0;
        if (!fits_read_card(chip, key, card, &readStatus))
            fits_update_card(output, key, card, &status);
    }
    double zp = number(chip, "MAGZERO1");
    const char* source = "CCD.MAGZERO1";
    if (!validZp(zp)) { zp = number(chip, "MAGZERO"); source = "CCD.MAGZERO"; }
    fitsfile* parent = nullptr;
    if (!validZp(zp)) {
        const auto path = archive(OutputLayout::exposureFromChipPrefix(UniversalUtils::getPrefix(sciencePath)));
        int openStatus = 0;
        if (!path.empty()) fits_open_file(&parent, path.c_str(), READONLY, &openStatus);
        if (openStatus) parent = nullptr;
        zp = number(parent, "MAGZERO");
        source = "PRIMARY.MAGZERO";
        if (!validZp(zp)) { zp = fromRate(chip, parent); source = "CCD.MAGZPT+EXPTIME"; }
        if (!validZp(zp)) { zp = fromRate(parent, parent); source = "PRIMARY.MAGZPT+EXPTIME"; }
    }
    if (validZp(zp)) {
        fits_update_key(output, TDOUBLE, "PFKZP", &zp, "Zeropoint for integrated ADU", &status);
        fits_update_key(output, TSTRING, "PFKZPSRC", const_cast<char*>(source), "Origin of PFKZP", &status);
    }
    int closeStatus = 0;
    if (parent) fits_close_file(parent, &closeStatus);
    closeStatus = 0;
    fits_close_file(chip, &closeStatus);
}
} // namespace POFKCalibration
#endif
