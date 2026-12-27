#include "process_main/FitsIO.hpp"
#include "process_main/OutputFile.hpp"
#include "InitConfig.hpp"
#include <fitsio.h>
#include <iostream>
#include <cstdio>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <set>
#include <sstream>
#include <filesystem>
#include <iomanip>
#include <utility>

namespace FitsIO {

    // ==========================================
    // Function: Format one CFITSIO status and diagnostic stack
    // Method: Capture the primary status text and drain all queued messages into
    //         one reason string suitable for read diagnostics or fatal output errors.
    // ==========================================
    static std::string fitsErrorMessage(int status) {
        char errtext[FLEN_STATUS] = {};
        fits_get_errstatus(status, errtext);
        std::ostringstream message;
        message << "CFITSIO status " << status << ": " << errtext;
        char errmessage[FLEN_ERRMSG] = {};
        while (fits_read_errmsg(errmessage) != 0) {
            message << "; " << errmessage;
        }
        return message.str();
    }

    // ==========================================
    // Function: Print one non-fatal CFITSIO diagnostic
    // Method: Reuse the complete formatted status stack for input-side failures.
    // ==========================================
    void printError(int status) {
        if (status != 0) {
            std::cerr << fitsErrorMessage(status) << std::endl;
        }
    }

    // ==========================================
    // Function: Terminate after a CFITSIO output failure
    // Method: Convert the complete CFITSIO status stack into the shared MPI-wide
    //         fail-fast output diagnostic.
    // ==========================================
    [[noreturn]] static void failFitsOutput(const std::string& operation,
                                            const std::string& filename,
                                            int status) {
        MainIO::failOutput(operation, filename, fitsErrorMessage(status));
    }

    // ==========================================
    // Function: Mark image read failure
    // Method: Return one compact -99999 sentinel without retaining failed dimensions.
    // ==========================================
    static void markReadFailure(int nx, int ny, std::vector<float>& data) {
        (void)nx;
        (void)ny;
        data.assign(1, -99999.0f);
    }

    // ==========================================
    // Function: Close FITS file after a failed read
    // Method: Use a fresh status so CFITSIO does not ignore close after an earlier error.
    // ==========================================
    static void closeAfterFailure(fitsfile* fptr) {
        if (fptr == nullptr) return;
        int closeStatus = 0;
        fits_close_file(fptr, &closeStatus);
    }

    // ==========================================
    // Function: Compute the exact storage size of one stamp cube
    // Method: Reject non-positive axes and guard both size_t and CFITSIO
    //         LONGLONG multiplication before allocating or performing I/O.
    // ==========================================
    static bool stampCubeElementCount(int nx, int ny, int count,
                                      std::size_t& elementCount,
                                      LONGLONG& fitsElementCount) {
        elementCount = 0;
        fitsElementCount = 0;
        if (nx <= 0 || ny <= 0 || count <= 0) {
            return false;
        }

        const std::size_t sx = static_cast<std::size_t>(nx);
        const std::size_t sy = static_cast<std::size_t>(ny);
        const std::size_t sc = static_cast<std::size_t>(count);
        if (sx > std::numeric_limits<std::size_t>::max() / sy) {
            return false;
        }
        const std::size_t planeSize = sx * sy;
        if (planeSize > std::numeric_limits<std::size_t>::max() / sc) {
            return false;
        }
        elementCount = planeSize * sc;
        if (elementCount > static_cast<std::size_t>(
                std::numeric_limits<LONGLONG>::max())) {
            elementCount = 0;
            return false;
        }
        fitsElementCount = static_cast<LONGLONG>(elementCount);
        return true;
    }

    // ==========================================
    // Function: Serialize one coefficient array for a FITS long-string keyword
    // Method: Preserve every coefficient in scientific notation with double precision while
    //         keeping one logical keyword per amplifier and coefficient family.
    // ==========================================
    static std::string serializeCoefficients(const std::vector<double>& coeffs,
                                             std::size_t start,
                                             std::size_t count) {
        if (start > coeffs.size() || count > coeffs.size() - start) {
            return {};
        }

        std::ostringstream stream;
        stream << std::scientific << std::setprecision(17);
        for (std::size_t i = 0; i < count; ++i) {
            if (i != 0) stream << ' ';
            stream << coeffs[start + i];
        }
        return stream.str();
    }

    // ==========================================
    // Function: Parse one coefficient long-string keyword
    // Method: Require the exact expected number of finite doubles and reject trailing tokens so
    //         a malformed or mismatched header cannot silently enter Stage 3.
    // ==========================================
    static bool parseCoefficients(const std::string& serialized,
                                  std::size_t count,
                                  std::vector<double>& coeffs) {
        std::istringstream stream(serialized);
        std::vector<double> parsed;
        parsed.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            double value = 0.0;
            if (!(stream >> value) || !std::isfinite(value)) {
                return false;
            }
            parsed.push_back(value);
        }

        std::string trailing;
        if (stream >> trailing) {
            return false;
        }
        coeffs = std::move(parsed);
        return true;
    }

    // ==========================================
    // Function: Read one coefficient long-string keyword
    // Method: Use CFITSIO's allocated long-string interface, release its buffer explicitly, and
    //         validate the complete numeric payload before returning it to the caller.
    // ==========================================
    static bool readCoefficientKeyword(fitsfile* fptr,
                                       const char* keyname,
                                       std::size_t count,
                                       std::vector<double>& coeffs) {
        char* value = nullptr;
        char comment[FLEN_COMMENT] = {};
        int status = 0;
        fits_read_key_longstr(fptr, keyname, &value, comment, &status);
        if (status != 0 || value == nullptr) {
            if (status != 0) printError(status);
            if (value != nullptr) {
                int free_status = 0;
                fits_free_memory(value, &free_status);
            }
            return false;
        }

        const std::string serialized(value);
        int free_status = 0;
        fits_free_memory(value, &free_status);
        if (free_status != 0) {
            printError(free_status);
            return false;
        }
        if (!parseCoefficients(serialized, count, coeffs)) {
            std::cerr << "Invalid coefficient payload in FITS keyword: " << keyname << std::endl;
            return false;
        }
        return true;
    }

    bool readCCDNUM(const std::string& filename, int& ccdNum) {
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            printError(status);
            return false;
        }
        fits_read_key(fptr, TINT, InitConfig::CCDNUM_KEYWORD,
                      &ccdNum, nullptr, &status);
        if (status != 0) {
            printError(status);
            closeAfterFailure(fptr);
            return false;
        }
        int closeStatus = 0;
        fits_close_file(fptr, &closeStatus);
        if (closeStatus != 0) {
            printError(closeStatus);
            return false;
        }
        return true;
    }

    bool readPara(const std::string& filename, int& nx, int& ny) {
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            printError(status);
            return false;
        }
        long naxes[2] = {0, 0};
        int nfound = 0;
        fits_read_keys_lng(fptr, "NAXIS", 1, 2, naxes, &nfound, &status);
        if (status != 0 || nfound != 2) {
            std::cerr << "Failed to read NAXIS keywords of: " << filename << std::endl;
            fits_close_file(fptr, &status);
            return false;
        }
        nx = static_cast<int>(naxes[0]);
        ny = static_cast<int>(naxes[1]);
        fits_close_file(fptr, &status);
        return (status == 0);
    }

    // ==========================================
    // Function: Read an optional positive integer identity or profile spacing
    // Method: Preserve the distinction between absent (0) and invalid (-1).
    //         CFITSIO's TINT conversion alone can silently truncate a real.
    // ==========================================
    static int optionalPositiveInteger(fitsfile* file, const char* key) {
        int status = 0, number = 0;
        char value[FLEN_VALUE] = {}, type = 0;
        fits_write_errmark();
        fits_read_keyword(file, key, value, nullptr, &status);
        if (status == 0) fits_get_keytype(value, &type, &status);
        if (status == 0 && type == 'I') {
            fits_read_key(file, TINT, key, &number, nullptr, &status);
        }
        fits_clear_errmark();
        if (status == KEY_NO_EXIST) return 0;
        return status == 0 && number > 0 ? number : -1;
    }

    // ==========================================
    // Function: Read image pixels and optional physical detector identity
    // Method: Read metadata from the same handle and map undefined pixels to NaN.
    // ==========================================
    bool readImage(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                   int* ccd) {
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            std::cerr << "Error opening file: " << filename << std::endl;
            printError(status);
            markReadFailure(nx, ny, data);
            return false;
        }
        if (ccd) *ccd = optionalPositiveInteger(fptr, InitConfig::CCDNUM_KEYWORD);
        long naxes[2] = {0, 0};
        int nfound = 0;
        fits_read_keys_lng(fptr, "NAXIS", 1, 2, naxes, &nfound, &status);
        if (status != 0 || nfound != 2 || naxes[0] <= 0 || naxes[1] <= 0
            || naxes[0] > std::numeric_limits<int>::max() / naxes[1]) {
            std::cerr << "Failed to read NAXIS keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }
        nx = static_cast<int>(naxes[0]);
        ny = static_cast<int>(naxes[1]);

        data.resize(nx * ny);
        long fpixel[2] = {1, 1};
        float nullval = std::numeric_limits<float>::quiet_NaN();
        int anynull = 0;
        fits_read_pix(fptr, TFLOAT, fpixel, nx * ny, &nullval, data.data(), &anynull, &status);
        if (status != 0) {
            printError(status);
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }
        fits_close_file(fptr, &status);
        if (status != 0) {
            printError(status);
            markReadFailure(nx, ny, data);
            return false;
        }
        return true;
    }

    // ==========================================
    // Function: Match a calibration image to a physical detector
    // Method: Preserve headerless same-name maps. A remap requires direct
    //         evidence from both headers, even if all axes are identical.
    // ==========================================
    bool readCalibration(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                         int expected_ccd, bool require_ccd) {
        int actual = 0;
        if (!readImage(filename, nx, ny, data, &actual)) return false;
        if (expected_ccd > 0 && (actual == expected_ccd || (!require_ccd && actual == 0))) {
            return true;
        }
        std::cerr << "Calibration identity mismatch for " << filename
                  << " expected CCDNUM=" << expected_ccd << " found=" << actual << '\n';
        markReadFailure(nx, ny, data);
        return false;
    }

    // ==========================================
    // Function: Read the detector-specific flat for both preprocessing and extraction
    // Method: Prefer physical CCDNUM when present. Keep explicit input paths
    //         available to single-chip callers and validate their identity too.
    // ==========================================
    bool readFlatField(const std::string& directory, int suffix, int science_ccd,
                       int& nx, int& ny, std::vector<float>& data, const std::string& override_path) {
        if (science_ccd < 0 || suffix <= 0) return false;
        const int detector = science_ccd > 0 ? science_ccd : suffix;
        std::ostringstream name;
        name << directory << "/flat_" << std::setw(2) << std::setfill('0')
             << detector << "_weight.fits";
        return readCalibration(override_path.empty() ? name.str() : override_path,
                               nx, ny, data, detector, detector != suffix);
    }

    // ==========================================
    // Function: Read normalized pixels and Stage-1 coefficient metadata
    // Method: Check both the legacy amplifier polynomials and the optional
    //         residual sky profile. Reject any partial coefficient family.
    // ==========================================
    bool readNormHDU(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                     std::vector<double>& bg_coeffs, std::vector<double>& sig_coeffs,
                     int ccd_split, int nbg, SkyProfiles* profiles) {
        data.clear();
        bg_coeffs.clear();
        sig_coeffs.clear();
        if (profiles) *profiles = {};

        if ((ccd_split != 1 && ccd_split != 2) || nbg <= 0) {
            std::cerr << "Invalid norm FITS coefficient configuration: " << filename << std::endl;
            return false;
        }

        std::size_t bg_count = 0;
        std::size_t sig_count = 0;
        LONGLONG ignored_fits_count = 0;
        if (!stampCubeElementCount(ccd_split, nbg, 1, bg_count, ignored_fits_count)
            || !stampCubeElementCount(ccd_split, 3, 1, sig_count, ignored_fits_count)) {
            std::cerr << "Norm FITS coefficient count overflow: " << filename << std::endl;
            return false;
        }

        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            printError(status);
            return false;
        }

        const auto failRead = [&]() {
            if (status != 0) printError(status);
            closeAfterFailure(fptr);
            data.clear();
            bg_coeffs.clear();
            sig_coeffs.clear();
            return false;
        };

        long naxes[2] = {0, 0};
        int nfound = 0;
        fits_read_keys_lng(fptr, "NAXIS", 1, 2, naxes, &nfound, &status);
        if (status != 0 || nfound != 2 || naxes[0] <= 0 || naxes[1] <= 0
            || naxes[0] > std::numeric_limits<int>::max()
            || naxes[1] > std::numeric_limits<int>::max()) {
            std::cerr << "Failed to read valid norm FITS dimensions: " << filename << std::endl;
            return failRead();
        }
        nx = static_cast<int>(naxes[0]);
        ny = static_cast<int>(naxes[1]);

        std::size_t pixel_count = 0;
        if (!stampCubeElementCount(nx, ny, 1, pixel_count, ignored_fits_count)
            || pixel_count > static_cast<std::size_t>(std::numeric_limits<long>::max())) {
            std::cerr << "Norm FITS image size overflow: " << filename << std::endl;
            return failRead();
        }
        data.assign(pixel_count, 0.0f);
        long fpixel[2] = {1, 1};
        float nullval = std::numeric_limits<float>::quiet_NaN();
        int anynull = 0;
        fits_read_pix(fptr, TFLOAT, fpixel, static_cast<long>(pixel_count), &nullval,
                      data.data(), &anynull, &status);
        if (status != 0) {
            return failRead();
        }

        if (ccd_split == 1) {
            if (!readCoefficientKeyword(fptr, "BGCO", static_cast<std::size_t>(nbg), bg_coeffs)
                || !readCoefficientKeyword(fptr, "SIGCO", 3, sig_coeffs)) {
                return failRead();
            }
        } else {
            std::vector<double> amplifier_bg1;
            std::vector<double> amplifier_bg2;
            std::vector<double> amplifier_sig1;
            std::vector<double> amplifier_sig2;
            if (!readCoefficientKeyword(fptr, "BG1CO", static_cast<std::size_t>(nbg), amplifier_bg1)
                || !readCoefficientKeyword(fptr, "BG2CO", static_cast<std::size_t>(nbg), amplifier_bg2)) {
                return failRead();
            }
            bg_coeffs.reserve(bg_count);
            bg_coeffs.insert(bg_coeffs.end(), amplifier_bg1.begin(), amplifier_bg1.end());
            bg_coeffs.insert(bg_coeffs.end(), amplifier_bg2.begin(), amplifier_bg2.end());

            if (!readCoefficientKeyword(fptr, "SIG1CO", 3, amplifier_sig1)
                || !readCoefficientKeyword(fptr, "SIG2CO", 3, amplifier_sig2)) {
                return failRead();
            }
            sig_coeffs.reserve(sig_count);
            sig_coeffs.insert(sig_coeffs.end(), amplifier_sig1.begin(), amplifier_sig1.end());
            sig_coeffs.insert(sig_coeffs.end(), amplifier_sig2.begin(), amplifier_sig2.end());
        }

        // Old products lack both keys. Refuse a partial new header to avoid
        // using different backgrounds for detection and stamp measurement.
        SkyProfiles sky;
        sky.spacing = optionalPositiveInteger(fptr, "FQSKYBIN");
        if (sky.spacing == 0) {
            char card[FLEN_CARD] = {};
            fits_write_errmark();
            fits_read_card(fptr, "FQSKY", card, &status);
            fits_clear_errmark();
            if (status != KEY_NO_EXIST) {
                std::cerr << "Missing residual sky spacing: " << filename << std::endl;
                return failRead();
            }
            status = 0;
        } else if (sky.spacing < 0
                   || !readCoefficientKeyword(fptr, "FQSKY", sky.count(nx, ny, ccd_split), sky.values)) {
            std::cerr << "Invalid residual sky profile: " << filename << std::endl;
            return failRead();
        }

        int close_status = 0;
        fits_close_file(fptr, &close_status);
        if (close_status != 0) {
            printError(close_status);
            data.clear();
            bg_coeffs.clear();
            sig_coeffs.clear();
            return false;
        }
        if (profiles) *profiles = std::move(sky);
        return true;
    }

    // ==========================================
    // Function: Read the first pixel of one two-dimensional FITS image
    // Method: Distinguish a missing path before opening, validate positive 2D axes, and read
    //         exactly one float while mapping every existing-file failure to ReadError.
    // ==========================================
    PixelReadStatus readFirstPixel(const std::string& filename, float& value) {
        std::error_code filesystemError;
        const bool exists = std::filesystem::exists(filename, filesystemError);
        if (filesystemError) {
            return PixelReadStatus::ReadError;
        }
        if (!exists) {
            return PixelReadStatus::Missing;
        }

        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            fits_clear_errmsg();
            return PixelReadStatus::ReadError;
        }

        int naxis = 0;
        long naxes[2] = {0, 0};
        fits_get_img_dim(fptr, &naxis, &status);
        if (status == 0 && naxis == 2) {
            fits_get_img_size(fptr, 2, naxes, &status);
        }
        if (status != 0 || naxis != 2 || naxes[0] <= 0 || naxes[1] <= 0) {
            closeAfterFailure(fptr);
            fits_clear_errmsg();
            return PixelReadStatus::ReadError;
        }

        long firstPixel[2] = {1, 1};
        float nullValue = std::numeric_limits<float>::quiet_NaN();
        int anyNull = 0;
        fits_read_pix(fptr, TFLOAT, firstPixel, 1, &nullValue, &value,
                      &anyNull, &status);
        if (status != 0) {
            closeAfterFailure(fptr);
            fits_clear_errmsg();
            return PixelReadStatus::ReadError;
        }

        int closeStatus = 0;
        fits_close_file(fptr, &closeStatus);
        if (closeStatus != 0) {
            fits_clear_errmsg();
            return PixelReadStatus::ReadError;
        }
        return PixelReadStatus::Ok;
    }

    struct SipHeaderFamily {
        std::string prefix;
        SipPolynomial& poly;
        bool forward;
        int max_degree = -1;
    };

    static std::string readSipValue(SipHeaderFamily& family, const std::string& key,
                                    const std::string& suffix, char* raw_value) {
        const bool is_order = suffix == "ORDER";
        char type = 0;
        int status = 0;
        fits_get_keytype(raw_value, &type, &status);
        if (status || (type != 'I' && (is_order || type != 'F')))
            return "invalid numeric value in " + key;
        // FITS allows a Fortran D exponent. Require consumption of the whole card value.
        std::string number(raw_value);
        std::replace(number.begin(), number.end(), 'D', 'E');
        std::replace(number.begin(), number.end(), 'd', 'e');
        char* end = nullptr;
        const double value = std::strtod(number.c_str(), &end);
        if (end == number.c_str() || *end != '\0' || !std::isfinite(value))
            return "invalid numeric value in " + key;
        if (is_order) {
            if (value < (family.forward ? 2 : 0) || value > 9)
                return "unsupported " + key + "=" + number;
            family.poly.order = static_cast<int>(value);
            return {};
        }
        // Orders extend through nine, so each of the two indices is one digit.
        if (suffix.size() != 3 || suffix[1] != '_' ||
            suffix[0] < '0' || suffix[0] > '9' ||
            suffix[2] < '0' || suffix[2] > '9') return "invalid SIP key " + key;
        const int p = suffix[0] - '0', q = suffix[2] - '0';
        if (family.forward && p + q < 2 && value != 0)
            return "nonzero forward SIP term below degree two in " + key;
        family.max_degree = std::max(family.max_degree, p + q);
        family.poly.coefficients[p][q] = value;
        return {};
    }

    // Read only primary-WCS SIP cards. Sparse coefficients default to zero.
    // Keep this status separate from the science image read so a bad optional
    // distortion model cannot invalidate otherwise usable pixels.
    static std::string readSipHeader(fitsfile* file, std::optional<SipDistortion>& result) {
        SipDistortion model;
        SipHeaderFamily families[] = {{"A_", model.a, true}, {"B_", model.b, true},
                                      {"AP_", model.ap, false}, {"BP_", model.bp, false}};
        std::string ctype[2];
        std::set<std::string> seen;
        bool has_sip_cards = false;
        int count = 0, status = 0;
        fits_get_hdrspace(file, &count, nullptr, &status);
        for (int n = 1; status == 0 && n <= count; ++n) {
            char name[FLEN_KEYWORD]{}, value[FLEN_VALUE]{}, comment[FLEN_COMMENT]{};
            fits_read_keyn(file, n, name, value, comment, &status);
            if (status != 0) break;
            const std::string key(name);
            if (key == "CTYPE1" || key == "CTYPE2") {
                if (!seen.insert(key).second) return "duplicate " + key;
                char type = 0, axis[FLEN_VALUE]{};
                fits_get_keytype(value, &type, &status);
                if (type != 'C' || status != 0) return "invalid " + key;
                fits_read_key(file, TSTRING, name, axis, nullptr, &status);
                ctype[key.back() - '1'] = axis;
                continue;
            }
            for (auto& family : families) {
                if (key.compare(0, family.prefix.size(), family.prefix) != 0) continue;
                const std::string suffix = key.substr(family.prefix.size());
                if (suffix == "DMAX" && family.forward) {
                    has_sip_cards = true;
                    break;
                }
                if (suffix != "ORDER" && suffix.find_first_of("0123456789_") != 0) break;
                has_sip_cards = true;
                if (!seen.insert(key).second) return "duplicate " + key;
                const std::string error = readSipValue(family, key, suffix, value);
                if (!error.empty()) return error;
                break;
            }
        }
        if (status != 0) return fitsErrorMessage(status);
        if (ctype[0] != "RA---TAN-SIP" || ctype[1] != "DEC--TAN-SIP") {
            if (ctype[0].empty() || ctype[1].empty()) return "missing CTYPE1 or CTYPE2";
            if (has_sip_cards || ctype[0].find("-SIP") != std::string::npos ||
                ctype[1].find("-SIP") != std::string::npos ||
                ((ctype[0] == "RA---TAN") != (ctype[1] == "DEC--TAN")))
                return "inconsistent SIP metadata for " + ctype[0] + " / " + ctype[1];
            return {};
        }
        for (const auto& family : families) {
            if (family.poly.order < 0 && (family.forward || family.max_degree >= 0))
                return "missing " + family.prefix + "ORDER";
            if (family.max_degree > family.poly.order)
                return "coefficient exceeds " + family.prefix + "ORDER";
        }
        if ((model.ap.order < 0) != (model.bp.order < 0))
            return "AP_ORDER and BP_ORDER must appear together";
        result = model;
        return {};
    }

    // ==========================================
    // Function: Read image and WCS parameters
    // Method: Preserve the read-failure sentinel and optionally report the
    //         detector identity so Stage 1 can check its DQ association.
    // ==========================================
    bool readImagePara(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                       WCSParams& wcs, std::string* sip_error, int* ccd) {
        wcs.sip.reset();
        if (ccd) *ccd = 0;
        if (sip_error) sip_error->clear();
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            std::cerr << "Error opening file: " << filename << std::endl;
            printError(status);
            markReadFailure(nx, ny, data);
            return false;
        }

        int nfound = 0;
        long naxes[2] = {0, 0};
        fits_read_keys_lng(fptr, "NAXIS", 1, 2, naxes, &nfound, &status);
        if (status != 0 || nfound != 2 || naxes[0] <= 0 || naxes[1] <= 0
            || naxes[0] > std::numeric_limits<int>::max() / naxes[1]) {
            std::cerr << "Failed to read NAXIS keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }
        nx = static_cast<int>(naxes[0]);
        ny = static_cast<int>(naxes[1]);

        fits_read_keys_dbl(fptr, "CRPIX", 1, 2, wcs.crpix, &nfound, &status);
        if (status != 0 || nfound != 2) {
            std::cerr << "Failed to read CRPIX keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }

        fits_read_keys_dbl(fptr, "CRVAL", 1, 2, wcs.crval, &nfound, &status);
        if (status != 0 || nfound != 2) {
            std::cerr << "Failed to read CRVAL keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }

        fits_read_keys_dbl(fptr, "CD1_", 1, 2, wcs.cd[0], &nfound, &status);
        if (status != 0 || nfound != 2) {
            std::cerr << "Failed to read CD1_ keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }

        fits_read_keys_dbl(fptr, "CD2_", 1, 2, wcs.cd[1], &nfound, &status);
        if (status != 0 || nfound != 2) {
            std::cerr << "Failed to read CD2_ keywords of: " << filename << std::endl;
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }

        if (ccd) *ccd = optionalPositiveInteger(fptr, InitConfig::CCDNUM_KEYWORD);
        if (sip_error) *sip_error = readSipHeader(fptr, wcs.sip);
        data.resize(nx * ny);
        long fpixel[2] = {1, 1};
        float nullval = std::numeric_limits<float>::quiet_NaN();
        int anynull = 0;
        fits_read_pix(fptr, TFLOAT, fpixel, nx * ny, &nullval, data.data(), &anynull, &status);
        if (status != 0) {
            printError(status);
            markReadFailure(nx, ny, data);
            closeAfterFailure(fptr);
            return false;
        }
        fits_close_file(fptr, &status);
        if (status != 0) {
            printError(status);
            markReadFailure(nx, ny, data);
            return false;
        }
        return true;
    }

    bool updatePara(const std::string& filename, const WCSParams& wcs) {
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READWRITE, &status);
        if (status != 0) {
            printError(status);
            return false;
        }

        // The input SIP coefficients refer to the original CRPIX and CD as a
        // unit. The fitted exposure WCS, including PU, is published in .head.
        int used_input_sip = 0;
        fits_write_errmark();
        fits_read_key(fptr, TLOGICAL, "FQSIPUSE", &used_input_sip, nullptr, &status);
        fits_clear_errmark();
        if (status == KEY_NO_EXIST) status = 0;
        if (status != 0) {
            printError(status);
            closeAfterFailure(fptr);
            return false;
        }
        if (used_input_sip) {
            fits_close_file(fptr, &status);
            if (status != 0) printError(status);
            return status == 0;
        }

        fits_update_key(fptr, TDOUBLE, "CRPIX1", const_cast<double*>(&wcs.crpix[0]), "replaced", &status);
        fits_update_key(fptr, TDOUBLE, "CRPIX2", const_cast<double*>(&wcs.crpix[1]), "replaced", &status);
        fits_update_key(fptr, TDOUBLE, "CD1_1", const_cast<double*>(&wcs.cd[0][0]), "replaced", &status);
        fits_update_key(fptr, TDOUBLE, "CD1_2", const_cast<double*>(&wcs.cd[0][1]), "replaced", &status);
        fits_update_key(fptr, TDOUBLE, "CD2_1", const_cast<double*>(&wcs.cd[1][0]), "replaced", &status);
        fits_update_key(fptr, TDOUBLE, "CD2_2", const_cast<double*>(&wcs.cd[1][1]), "replaced", &status);

        fits_close_file(fptr, &status);
        if (status != 0) {
            printError(status);
            return false;
        }
        return true;
    }

    // ==========================================
    // Function: Write an image while preserving the template primary HDU
    // Method: Treat template-open failure as an input error, but terminate the
    //         complete MPI program for output creation, write, or close failure.
    // ==========================================
    bool writeImageCopyHDU(const std::string& templateFile, const std::string& filename, int nx, int ny, const std::vector<float>& data) {
        fitsfile* infptr = nullptr;
        fitsfile* outfptr = nullptr;
        int status = 0;

        fits_open_file(&infptr, templateFile.c_str(), READONLY, &status);
        if (status != 0) {
            printError(status);
            return false;
        }

        const std::string create_name = "!" + filename;
        fits_create_file(&outfptr, create_name.c_str(), &status);
        if (status != 0) {
            int close_status = 0;
            fits_close_file(infptr, &close_status);
            failFitsOutput("create FITS output", filename, status);
        }

        // Copy primary HDU
        fits_copy_hdu(infptr, outfptr, 0, &status);
        
        // Modify bitpix to float
        int bitpix = -32;
        fits_update_key(outfptr, TINT, "BITPIX", &bitpix, nullptr, &status);

        long fpixel[2] = {1, 1};
        fits_write_pix(outfptr, TFLOAT, fpixel, nx * ny, const_cast<float*>(data.data()), &status);
        if (status != 0) {
            failFitsOutput("write FITS output", filename, status);
        }

        int input_close_status = 0;
        fits_close_file(infptr, &input_close_status);
        if (input_close_status != 0) {
            printError(input_close_status);
            return false;
        }

        int output_close_status = 0;
        fits_close_file(outfptr, &output_close_status);
        if (output_close_status != 0) {
            failFitsOutput("close FITS output", filename, output_close_status);
        }
        return true;
    }

    // ==========================================
    // Function: Write normalized pixels and Stage-1 coefficient metadata
    // Method: Preserve the template WCS, discard the science storage scaling
    //         and write a new floating image with all fitted coefficient families.
    //         Only a failure sentinel may omit the model.
    // ==========================================
    bool writeNormHDU(const std::string& templateFile, const std::string& filename, int nx, int ny,
                      const std::vector<float>& data, const std::vector<double>& bg_coeffs,
                      const std::vector<double>& sig_coeffs, int ccd_split, int nbg,
                      bool used_input_sip, const SkyProfiles& profiles) {
        if (nx <= 0 || ny <= 0 || (ccd_split != 1 && ccd_split != 2) || nbg <= 0) {
            std::cerr << "Invalid norm FITS output configuration: " << filename << std::endl;
            return false;
        }

        std::size_t pixel_count = 0;
        std::size_t bg_count = 0;
        std::size_t sig_count = 0;
        LONGLONG ignored_fits_count = 0;
        if (!stampCubeElementCount(nx, ny, 1, pixel_count, ignored_fits_count)
            || pixel_count > static_cast<std::size_t>(std::numeric_limits<long>::max())
            || data.size() < pixel_count
            || !stampCubeElementCount(ccd_split, nbg, 1, bg_count, ignored_fits_count)
            || !stampCubeElementCount(ccd_split, 3, 1, sig_count, ignored_fits_count)) {
            std::cerr << "Invalid norm FITS output size: " << filename << std::endl;
            return false;
        }

        const bool metadata_ready = bg_coeffs.size() == bg_count
                                 && sig_coeffs.size() == sig_count;
        if (metadata_ready && (profiles.spacing < 0 ||
            profiles.values.size() != profiles.count(nx, ny, ccd_split) ||
            !std::all_of(profiles.values.begin(), profiles.values.end(),
                         [](double v) { return std::isfinite(v); }))) {
            std::cerr << "Invalid residual sky profile geometry: " << filename << std::endl;
            return false;
        }
        const bool invalid_norm_marker = data[0] >= 0.0f || data[0] < -99990.0f;
        if (!metadata_ready && !invalid_norm_marker) {
            std::cerr << "Missing norm FITS coefficient metadata: " << filename << std::endl;
            return false;
        }

        fitsfile* infptr = nullptr;
        fitsfile* outfptr = nullptr;
        int status = 0;

        fits_open_file(&infptr, templateFile.c_str(), READONLY, &status);
        if (status != 0) {
            printError(status);
            return false;
        }

        const std::string create_name = "!" + filename;
        fits_create_file(&outfptr, create_name.c_str(), &status);
        if (status != 0) {
            int close_status = 0;
            fits_close_file(infptr, &close_status);
            failFitsOutput("create FITS output", filename, status);
        }

        fits_copy_header(infptr, outfptr, &status);
        if (status != 0) failFitsOutput("copy FITS template header", filename, status);

        // An integer BLANK, scaling, old checksums and the previous sky model
        // refer to the input pixels. No science data need to be copied.
        for (const char* key : {"BLANK", "BSCALE", "BZERO", "CHECKSUM", "DATASUM",
                                "BGCO", "SIGCO", "BG1CO", "BG2CO", "SIG1CO", "SIG2CO",
                                "FQSKYBIN", "FQSKY", "FQSIPUSE"}) {
            fits_write_errmark();
            fits_delete_key(outfptr, key, &status);
            fits_clear_errmark();
            if (status == KEY_NO_EXIST) status = 0;
            if (status != 0) failFitsOutput("clear inherited FITS metadata", filename, status);
        }
        long axes[2] = {nx, ny};
        fits_resize_img(outfptr, FLOAT_IMG, 2, axes, &status);
        fits_set_bscale(outfptr, 1., 0., &status);
        if (status != 0) failFitsOutput("set norm FITS geometry", filename, status);

        if (used_input_sip) {
            int used = 1;
            fits_update_key(outfptr, TLOGICAL, "FQSIPUSE", &used,
                            "Stage 1 used input SIP WCS for Gaia projection", &status);
        }
        if (status != 0) failFitsOutput("write SIP usage flag", filename, status);

        if (metadata_ready && profiles.spacing > 0) {
            int spacing = profiles.spacing;
            const auto payload = serializeCoefficients(profiles.values, 0, profiles.values.size());
            fits_write_key(outfptr, TINT, "FQSKYBIN", &spacing, "Minimum residual sky bin size in pixels", &status);
            fits_write_key_longstr(outfptr, "FQSKY", payload.c_str(), "Residual sky X Y by amp", &status);
            if (status != 0) failFitsOutput("write residual sky profile", filename, status);
        }

        if (metadata_ready) {
            if (ccd_split == 1) {
                const std::string bg = serializeCoefficients(
                    bg_coeffs, 0, static_cast<std::size_t>(nbg));
                const std::string sig = serializeCoefficients(sig_coeffs, 0, 3);
                fits_write_key_longstr(outfptr, "BGCO", bg.c_str(),
                                       "background coefficients", &status);
                fits_write_key_longstr(outfptr, "SIGCO", sig.c_str(),
                                       "sigma coefficients", &status);
            } else {
                const std::string bg1 = serializeCoefficients(
                    bg_coeffs, 0, static_cast<std::size_t>(nbg));
                const std::string bg2 = serializeCoefficients(
                    bg_coeffs, static_cast<std::size_t>(nbg),
                    static_cast<std::size_t>(nbg));
                const std::string sig1 = serializeCoefficients(sig_coeffs, 0, 3);
                const std::string sig2 = serializeCoefficients(sig_coeffs, 3, 3);
                fits_write_key_longstr(outfptr, "BG1CO", bg1.c_str(),
                                       "background amp1 coefficients", &status);
                fits_write_key_longstr(outfptr, "BG2CO", bg2.c_str(),
                                       "background amp2 coefficients", &status);
                fits_write_key_longstr(outfptr, "SIG1CO", sig1.c_str(),
                                       "sigma amp1 coefficients", &status);
                fits_write_key_longstr(outfptr, "SIG2CO", sig2.c_str(),
                                       "sigma amp2 coefficients", &status);
            }
            if (status != 0) {
                failFitsOutput("write FITS coefficient header", filename, status);
            }
        }

        long fpixel[2] = {1, 1};
        fits_write_pix(outfptr, TFLOAT, fpixel, static_cast<long>(pixel_count),
                       const_cast<float*>(data.data()), &status);
        if (status != 0) {
            failFitsOutput("write FITS output", filename, status);
        }

        int input_close_status = 0;
        fits_close_file(infptr, &input_close_status);
        if (input_close_status != 0) {
            printError(input_close_status);
            int output_close_status = 0;
            fits_close_file(outfptr, &output_close_status);
            return false;
        }

        int output_close_status = 0;
        fits_close_file(outfptr, &output_close_status);
        if (output_close_status != 0) {
            failFitsOutput("close FITS output", filename, output_close_status);
        }
        return true;
    }

    // ==========================================
    // Function: Write one standard two-dimensional float FITS image
    // Method: Use CFITSIO overwrite syntax and terminate the complete MPI
    //         program for creation, header, pixel, or close failure.
    // ==========================================
    bool writeImage(const std::string& filename, int nx, int ny, const std::vector<float>& data) {
        fitsfile* fptr = nullptr;
        int status = 0;
        const std::string create_name = "!" + filename;
        fits_create_file(&fptr, create_name.c_str(), &status);
        if (status != 0) {
            failFitsOutput("create FITS output", filename, status);
        }

        int bitpix = -32;
        int naxis = 2;
        long naxes[2] = {nx, ny};
        fits_write_imghdr(fptr, bitpix, naxis, naxes, &status);

        long fpixel[2] = {1, 1};
        fits_write_pix(fptr, TFLOAT, fpixel, nx * ny, const_cast<float*>(data.data()), &status);
        if (status != 0) {
            failFitsOutput("write FITS output", filename, status);
        }

        int close_status = 0;
        fits_close_file(fptr, &close_status);
        if (close_status != 0) {
            failFitsOutput("close FITS output", filename, close_status);
        }
        return true;
    }

    // ==========================================
    // Structure: Own one open cube and any unpublished output
    // Method: Close on early returns and remove unfinished temporary files.
    // ==========================================
    struct CubeFile {
        fitsfile* handle = nullptr;
        std::string pending;

        // ==========================================
        // Function: Return the CFITSIO close status to the caller
        // Method: Release the handle once even when the caller reports a close error.
        // ==========================================
        int close() {
            int status = 0;
            if (handle) fits_close_file(handle, &status);
            handle = nullptr;
            return status;
        }

        // ==========================================
        // Function: Clean up after a failed or abandoned cube write
        // Method: Close before removing the unpublished sibling file.
        // ==========================================
        ~CubeFile() {
            close();
            if (!pending.empty()) {
                std::error_code ignored;
                std::filesystem::remove(pending, ignored);
            }
        }
    };

    // ==========================================
    // Function: Own an initially closed cube for the reader lifetime
    // Method: Keep construction and destruction here where CubeFile is complete.
    // ==========================================
    StampCubeReader::StampCubeReader() : file_(std::make_unique<CubeFile>()) {}
    StampCubeReader::~StampCubeReader() = default;

    // ==========================================
    // Function: Validate a stamp cube before allocating any pixel buffers
    // Method: Reject unsupported axes and products before exposing its shape.
    // ==========================================
    bool StampCubeReader::open(const std::string& filename, StampCubeShape& shape) {
        shape = {};
        if (!close()) return false;
        fitsfile* fptr = nullptr;
        int status = 0;
        fits_open_file(&fptr, filename.c_str(), READONLY, &status);
        if (status != 0) {
            std::cerr << "Error opening stamp cube: " << filename << std::endl;
            printError(status);
            return false;
        }

        int naxis = 0;
        fits_get_img_dim(fptr, &naxis, &status);
        if (status != 0 || naxis != 3) {
            if (status != 0) {
                printError(status);
            } else {
                std::cerr << "Stamp cube must have NAXIS=3: " << filename
                          << " (actual NAXIS=" << naxis << ")" << std::endl;
            }
            closeAfterFailure(fptr);
            return false;
        }

        long naxes[3] = {0, 0, 0};
        fits_get_img_size(fptr, 3, naxes, &status);
        if (status != 0 || naxes[0] <= 0 || naxes[1] <= 0 || naxes[2] <= 0
            || naxes[0] > std::numeric_limits<int>::max()
            || naxes[1] > std::numeric_limits<int>::max()
            || naxes[2] > std::numeric_limits<int>::max()) {
            if (status != 0) {
                printError(status);
            } else {
                std::cerr << "Stamp cube axes must be positive int values: "
                          << filename << std::endl;
            }
            closeAfterFailure(fptr);
            return false;
        }

        shape.nx = static_cast<int>(naxes[0]);
        shape.ny = static_cast<int>(naxes[1]);
        shape.count = static_cast<int>(naxes[2]);
        std::size_t elementCount = 0;
        LONGLONG fitsElementCount = 0;
        if (!stampCubeElementCount(shape.nx, shape.ny, shape.count,
                                   elementCount, fitsElementCount)) {
            std::cerr << "Stamp cube element count overflows supported storage: "
                      << filename << std::endl;
            closeAfterFailure(fptr);
            shape = {};
            return false;
        }

        file_->handle = fptr;
        shape_ = shape;
        return true;
    }

    // ==========================================
    // Function: Read complete adjacent planes
    // Method: Check the requested range before converting to one-based FITS axes.
    // ==========================================
    bool StampCubeReader::read(std::size_t first, int count, std::vector<float>& stamps) {
        if (!file_->handle || count <= 0 || count > shape_.count
            || first > static_cast<std::size_t>(shape_.count - count)) {
            stamps.clear();
            return false;
        }
        const std::size_t n = static_cast<std::size_t>(shape_.nx) * shape_.ny * count;
        stamps.resize(n);
        if (readPlanes(first, n, stamps.data())) return true;
        stamps.clear();
        return false;
    }

    // ==========================================
    // Function: Gather a subset of a cube in the requested catalog order
    // Method: Validate every index, then read consecutive runs directly to
    //         their final offsets without materializing all unselected planes.
    // ==========================================
    bool StampCubeReader::readSelected(const std::vector<int>& indices, std::vector<float>& stamps) {
        stamps.clear();
        if (!file_->handle || indices.size() > static_cast<std::size_t>(shape_.count)) return false;
        for (const int i : indices) {
            if (i < 0 || i >= shape_.count) return false;
        }
        const std::size_t plane = static_cast<std::size_t>(shape_.nx) * shape_.ny;
        stamps.resize(indices.size() * plane);
        for (std::size_t begin = 0; begin < indices.size();) {
            std::size_t end = begin + 1;
            while (end < indices.size() && indices[end] == indices[end - 1] + 1) ++end;
            if (!readPlanes(indices[begin], (end - begin) * plane, stamps.data() + begin * plane)) {
                stamps.clear();
                return false;
            }
            begin = end;
        }
        return true;
    }

    // ==========================================
    // Function: Read a previously checked stamp range into final storage
    // Method: Convert the start plane to one-based FITS coordinates once per run.
    // ==========================================
    bool StampCubeReader::readPlanes(std::size_t first, std::size_t pixels, float* destination) {
        long fpixel[3] = {1, 1, static_cast<long>(first) + 1};
        float nullval = 0.0f;
        int anynull = 0;
        int status = 0;
        fits_read_pix(file_->handle, TFLOAT, fpixel, static_cast<LONGLONG>(pixels),
                      &nullval, destination, &anynull, &status);
        if (status != 0) {
            printError(status);
            return false;
        }
        return true;
    }

    // ==========================================
    // Function: Finish reading a cube
    // Method: Report buffered I/O failures while the caller can still react.
    // ==========================================
    bool StampCubeReader::close() {
        shape_ = {};
        const int status = file_->close();
        if (status != 0) printError(status);
        return status == 0;
    }

    // ==========================================
    // Function: Read one complete three-dimensional stamp cube
    // Method: Use the same validation and range reader as the streaming stages.
    // ==========================================
    bool readStampCube(const std::string& filename, StampCubeShape& shape,
                       std::vector<float>& stamps) {
        StampCubeReader input;
        if (!input.open(filename, shape) || !input.read(0, shape.count, stamps)
            || !input.close()) {
            shape = {};
            stamps.clear();
            return false;
        }
        return true;
    }

    // ==========================================
    // Function: Prepare a known-depth or growing stamp cube
    // Method: Validate the layout immediately. Delay creation until the first
    //         nonempty write so empty selections still publish no FITS image.
    // ==========================================
    StampCubeWriter::StampCubeWriter(const std::string& filename, int nx, int ny, int count)
        : file_(std::make_unique<CubeFile>()), filename_(filename), shape_{nx, ny, count} {
        std::size_t n = 0;
        LONGLONG ignored = 0;
        if (count < 0 || !stampCubeElementCount(nx, ny, std::max(1, count), n, ignored)) {
            MainIO::failOutput("validate stamp cube", filename, "invalid axes or element count");
        }
        planeSize_ = static_cast<std::size_t>(nx) * ny;
    }

    // ==========================================
    // Function: Discard an incomplete cube when leaving scope
    // Method: Delegate cleanup to CubeFile. Only finish publishes an output.
    // ==========================================
    StampCubeWriter::~StampCubeWriter() = default;

    // ==========================================
    // Function: Append complete planes without collecting a whole CCD
    // Method: Write FFT batches directly. Coalesce individual selected stamps
    //         so growing the FITS header costs at most one resize per batch.
    // ==========================================
    void StampCubeWriter::append(const std::vector<float>& stamps) {
        if (!file_ || stamps.empty() || stamps.size() % planeSize_ != 0) {
            MainIO::failOutput("append stamp cube", filename_, "invalid plane buffer or closed writer");
        }
        if (shape_.count > 0 || (buffer_.empty() && stamps.size() > planeSize_)) {
            write(stamps);
            return;
        }
        buffer_.insert(buffer_.end(), stamps.begin(), stamps.end());
        if (buffer_.size() / planeSize_ >= 64) {
            write(buffer_);
            buffer_.clear();
        }
    }

    // ==========================================
    // Function: Write the next contiguous planes to a temporary sibling file
    // Method: Check the new depth before narrowing. Only extend the final axis
    //         when the number of selected sources was unknown at creation.
    // ==========================================
    void StampCubeWriter::write(const std::vector<float>& stamps) {
        const std::size_t count = stamps.size() / planeSize_;
        const int limit = shape_.count > 0 ? shape_.count : std::numeric_limits<int>::max();
        std::size_t n = 0;
        LONGLONG ignored = 0;
        if (count > static_cast<std::size_t>(limit - written_)
            || !stampCubeElementCount(shape_.nx, shape_.ny,
                                      written_ + static_cast<int>(count), n, ignored)) {
            MainIO::failOutput("append stamp cube", filename_, "stamp count exceeds supported depth");
        }

        const int next = written_ + static_cast<int>(count);
        long axes[3] = {shape_.nx, shape_.ny, shape_.count > 0 ? shape_.count : next};
        int status = 0;
        if (!file_->handle) {
            const std::filesystem::path target(filename_);
            const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
            const auto temp = target.parent_path() / (".fq-" + std::to_string(stamp)
                                                     + "-" + target.filename().string());
            fits_create_file(&file_->handle, temp.c_str(), &status);
            if (status != 0) failFitsOutput("create stamp cube", filename_, status);
            file_->pending = temp.string();

            fits_write_imghdr(file_->handle, FLOAT_IMG, 3, axes, &status);
            char format[] = "STAMP_CUBE";
            char order[] = "X,Y,STAMP";
            fits_update_key(file_->handle, TSTRING, "FQFMT", format,
                            "Fourier_Quad stamp collection format", &status);
            fits_update_key(file_->handle, TSTRING, "FQORDER", order,
                            "FITS axis semantic order", &status);
        } else if (shape_.count == 0) {
            fits_resize_img(file_->handle, FLOAT_IMG, 3, axes, &status);
        }

        long first[3] = {1, 1, written_ + 1};
        fits_write_pix(file_->handle, TFLOAT, first, static_cast<LONGLONG>(stamps.size()),
                       const_cast<float*>(stamps.data()), &status);
        if (status != 0) failFitsOutput("write stamp cube", filename_, status);
        written_ = next;
    }

    // ==========================================
    // Function: Publish a complete stamp cube
    // Method: Flush the final batch and check the catalog depth and CFITSIO
    //         close status before replacing any previous file at the target.
    // ==========================================
    void StampCubeWriter::finish(int count) {
        if (!file_) MainIO::failOutput("close stamp cube", filename_, "already closed");
        if (!buffer_.empty()) write(buffer_);
        if (written_ != count || (shape_.count > 0 && shape_.count != count)) {
            MainIO::failOutput("close stamp cube", filename_, "stamp count does not match catalog");
        }
        if (written_ > 0) {
            const int status = file_->close();
            if (status != 0) failFitsOutput("close stamp cube", filename_, status);
            std::error_code error;
            std::filesystem::rename(file_->pending, filename_, error);
            if (error) MainIO::failOutput("publish stamp cube", filename_, error.message());
            file_->pending.clear();
        }
        file_.reset();
    }

    // ==========================================
    // Function: Write one contiguous three-dimensional stamp cube
    // Method: Keep the full-cube interface for consumers that already own it.
    // ==========================================
    bool writeStampCube(const std::string& filename, int nx, int ny, int count,
                        const std::vector<float>& stamps) {
        std::size_t n = 0;
        LONGLONG ignored = 0;
        if (!stampCubeElementCount(nx, ny, count, n, ignored) || stamps.size() != n) {
            MainIO::failOutput("validate stamp cube", filename, "invalid stamp collection size");
        }
        StampCubeWriter output(filename, nx, ny, count);
        output.append(stamps);
        output.finish(count);
        return true;
    }

    // ==========================================
    // Function: Compact selected stamp planes into one output cube
    // Method: Preserve input order and copy only a bounded batch of matching
    //         planes to the correctly sized cube at a time.
    // ==========================================
    bool writeSelectedStampCube(const std::string& filename, int nx, int ny,
                                const std::vector<float>& stamps,
                                int inputCount,
                                const std::vector<int>& selection,
                                int selectedValue) {
        std::size_t inputElementCount = 0;
        LONGLONG ignoredFitsCount = 0;
        if (!stampCubeElementCount(nx, ny, inputCount, inputElementCount,
                                   ignoredFitsCount)) {
            MainIO::failOutput(
                "validate selected stamp cube", filename,
                "nx, ny, and inputCount must be positive and fit supported storage");
        }
        if (stamps.size() != inputElementCount
            || selection.size() != static_cast<std::size_t>(inputCount)) {
            MainIO::failOutput(
                "validate selected stamp cube", filename,
                "input stamp or selection size does not match inputCount");
        }

        const int selectedCount = static_cast<int>(std::count(
            selection.begin(), selection.end(), selectedValue));
        if (selectedCount <= 0) {
            MainIO::failOutput(
                "validate selected stamp cube", filename,
                "selection contains no output stamp");
        }

        const std::size_t planeSize = static_cast<std::size_t>(nx) * ny;
        StampCubeWriter output(filename, nx, ny, selectedCount);
        std::vector<float> selected;
        const std::size_t batch = static_cast<std::size_t>(std::min(64, selectedCount)) * planeSize;
        selected.reserve(batch);
        for (int stamp = 0; stamp < inputCount; ++stamp) {
            if (selection[stamp] != selectedValue) {
                continue;
            }
            const std::size_t offset = static_cast<std::size_t>(stamp) * planeSize;
            selected.insert(selected.end(), stamps.begin() + offset,
                            stamps.begin() + offset + planeSize);
            if (selected.size() == batch) {
                output.append(selected);
                selected.clear();
            }
        }
        if (!selected.empty()) output.append(selected);
        output.finish(selectedCount);
        return true;
    }

    // ==========================================
    // Function: Initialize one serial FITS writer
    // Method: Start with no open output and no retained CFITSIO status.
    // ==========================================
    FitsSerialWriter::FitsSerialWriter() : fptr(nullptr), status(0) {}

    // ==========================================
    // Function: Finalize one serial FITS writer
    // Method: Route scope-driven close through the checked output-close path.
    // ==========================================
    FitsSerialWriter::~FitsSerialWriter() {
        close();
    }

    // ==========================================
    // Function: Create one serial multi-HDU FITS output
    // Method: Use CFITSIO overwrite syntax and terminate all MPI ranks when
    //         output creation fails.
    // ==========================================
    bool FitsSerialWriter::init(const std::string& filename) {
        close();
        outputFilename = filename;
        status = 0;
        fitsfile* f = nullptr;
        const std::string create_name = "!" + filename;
        fits_create_file(&f, create_name.c_str(), &status);
        fptr = static_cast<void*>(f);
        if (status != 0) {
            failFitsOutput("create serial FITS output", outputFilename, status);
        }
        return true;
    }

    // ==========================================
    // Function: Append one image HDU to a serial FITS output
    // Method: Validate writer initialization and terminate all MPI ranks on
    //         any CFITSIO image-header or pixel-write failure.
    // ==========================================
    bool FitsSerialWriter::writeStamp(int nx, int ny, const std::vector<float>& data, bool newHdu) {
        fitsfile* f = static_cast<fitsfile*>(fptr);
        if (!f) {
            MainIO::failOutput(
                "write serial FITS output", outputFilename, "serial writer is not initialized");
        }

        if (newHdu) {
            fits_create_img(f, -32, 2, nullptr, &status); // create extension HDU
        }

        int bitpix = -32;
        int naxis = 2;
        long naxes[2] = {nx, ny};
        fits_write_imghdr(f, bitpix, naxis, naxes, &status);

        long fpixel[2] = {1, 1};
        fits_write_pix(f, TFLOAT, fpixel, nx * ny, const_cast<float*>(data.data()), &status);

        if (status != 0) {
            failFitsOutput("write serial FITS output", outputFilename, status);
        }
        return true;
    }

    // ==========================================
    // Function: Append one integer keyword to a serial FITS output
    // Method: Validate writer initialization and terminate all MPI ranks on
    //         any CFITSIO keyword-write failure.
    // ==========================================
    bool FitsSerialWriter::writeKey(const std::string& keyName, int val, const std::string& comment) {
        fitsfile* f = static_cast<fitsfile*>(fptr);
        if (!f) {
            MainIO::failOutput(
                "write serial FITS keyword", outputFilename, "serial writer is not initialized");
        }

        fits_write_key(f, TINT, keyName.c_str(), &val, comment.c_str(), &status);
        if (status != 0) {
            failFitsOutput("write serial FITS keyword", outputFilename, status);
        }
        return true;
    }

    // ==========================================
    // Function: Close one serial FITS output
    // Method: Use a fresh close status and terminate all MPI ranks when buffered
    //         output cannot be finalized.
    // ==========================================
    void FitsSerialWriter::close() {
        fitsfile* f = static_cast<fitsfile*>(fptr);
        if (f) {
            int close_status = 0;
            fits_close_file(f, &close_status);
            fptr = nullptr;
            if (close_status != 0) {
                failFitsOutput("close serial FITS output", outputFilename, close_status);
            }
            status = 0;
        }
    }
}
