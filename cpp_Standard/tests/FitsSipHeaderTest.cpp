#include "process_main/FitsIO.hpp"

#include <fitsio.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

namespace {

using Cards = std::vector<std::pair<std::string, std::string>>;
const Cards tanHeader = {{"CTYPE1", "'RA---TAN'"}, {"CTYPE2", "'DEC--TAN'"}};
const Cards sipHeader = {{"CTYPE1", "'RA---TAN-SIP'"}, {"CTYPE2", "'DEC--TAN-SIP'"},
                   {"A_ORDER", "3"}, {"B_ORDER", "2"},
                   {"A_1_2", "0.125"}, {"B_2_0", "-0.0625"}};

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void writeImage(const std::string& path, const Cards& cards) {
    fitsfile* file = nullptr;
    int status = 0;
    fits_create_file(&file, ("!" + path).c_str(), &status);
    require(status == 0, "could not create the temporary FITS image");
    long axes[2] = {2, 1};
    fits_create_img(file, FLOAT_IMG, 2, axes, &status);
    float pixels[] = {11.0f, 42.0f};
    fits_write_img(file, TFLOAT, 1, 2, pixels, &status);

    Cards header = {{"CRPIX1", "10."}, {"CRPIX2", "20."},
                    {"CRVAL1", "140."}, {"CRVAL2", "-5."},
                    {"CD1_1", "-0.00005"}, {"CD1_2", "0."},
                    {"CD2_1", "0."}, {"CD2_2", "0.00005"}};
    header.insert(header.end(), cards.begin(), cards.end());
    for (const auto& [key, value] : header) {
        std::string card = key;
        card.resize(8, ' ');
        card += "= " + value;
        fits_update_card(file, key.c_str(), card.c_str(), &status);
    }
    int close_status = 0;
    fits_close_file(file, &close_status);
    require(status == 0 && close_status == 0, "could not write the FITS fixture");
}

void readImage(const std::string& path, WCSParams& wcs, std::string* error) {
    int nx = 0, ny = 0;
    std::vector<float> pixels;
    require(FitsIO::readImagePara(path, nx, ny, pixels, wcs, error),
            "reading the science image and its linear WCS failed");
    require(nx == 2 && ny == 1 && pixels == std::vector<float>{11.0f, 42.0f},
            "SIP handling changed science pixels or dimensions");
    require(wcs.crpix[0] == 10.0 && wcs.crpix[1] == 20.0
            && wcs.crval[0] == 140.0 && wcs.crval[1] == -5.0
            && wcs.cd[0][0] == -0.00005 && wcs.cd[1][1] == 0.00005,
            "SIP handling changed the linear WCS");
}

void testHeaders(const std::string& path) {
    WCSParams wcs;
    std::string error = "stale diagnostic";
    writeImage(path, sipHeader);
    readImage(path, wcs, &error);
    require(error.empty() && wcs.sip.has_value(), "valid forward-only SIP was rejected");
    require(wcs.sip->a.order == 3 && wcs.sip->b.order == 2
            && wcs.sip->a.coefficients[1][2] == 0.125
            && wcs.sip->a.coefficients[2][1] == 0.0
            && wcs.sip->b.coefficients[2][0] == -0.0625
            && wcs.sip->b.coefficients[0][2] == 0.0,
            "sparse forward coefficients were misindexed or missing terms were nonzero");
    require(wcs.sip->ap.order == -1 && wcs.sip->bp.order == -1,
            "omitting AP/BP must leave the inverse fit absent");

    Cards inverse = sipHeader;
    inverse.insert(inverse.end(), {{"AP_ORDER", "2"}, {"BP_ORDER", "2"},
                                   {"AP_0_1", "0.25"}, {"BP_0_0", "-0.5"}});
    writeImage(path, inverse);
    readImage(path, wcs, &error);
    require(error.empty() && wcs.sip && wcs.sip->ap.order == 2
            && wcs.sip->bp.order == 2 && wcs.sip->ap.coefficients[0][1] == 0.25
            && wcs.sip->bp.coefficients[0][0] == -0.5,
            "paired inverse polynomials must retain their low-order terms");

    writeImage(path, tanHeader);
    readImage(path, wcs, &error);
    require(error.empty() && !wcs.sip, "plain TAN retained the previous chip's SIP");

    const auto reject = [&](const Cards& base, const Cards& changes,
                            const std::string& case_name) {
        Cards invalid = base;
        invalid.insert(invalid.end(), changes.begin(), changes.end());
        writeImage(path, invalid);
        wcs.sip.emplace();
        error.clear();
        readImage(path, wcs, &error);
        require(!error.empty() && !wcs.sip, "expected a SIP diagnostic for " + case_name);
    };
    reject(sipHeader, tanHeader, "complete SIP polynomials on plain TAN axes");
    reject(sipHeader, {{"CTYPE2", "'DEC--TAN'"}}, "a SIP suffix on just one axis");
    reject({}, {{"CTYPE1", "'RA---TAN-SIP'"}}, "a missing second CTYPE");
    reject(sipHeader, {{"A_ORDER", "10"}}, "a forward order beyond the supported array");
    reject(sipHeader, {{"B_ORDER", "2.5"}}, "a fractional polynomial order");
    reject(sipHeader, {{"A_1_2", "'bad'"}}, "a nonnumeric forward coefficient");
    reject(sipHeader, {{"A_1_2", "1.0E+400"}}, "a coefficient outside finite double range");
    reject(sipHeader, {{"B_2_1", "0.25"}}, "a coefficient beyond the declared total degree");
    reject(sipHeader, {{"A_10_0", "0.25"}}, "a coefficient index beyond the supported array");
    reject(sipHeader, {{"AP_ORDER", "2"}, {"AP_0_1", "0.25"}}, "an unpaired inverse order");
    reject(sipHeader, {{"BP_0_1", "0.25"}}, "an inverse coefficient without its order");

    wcs.sip.emplace();
    readImage(path, wcs, nullptr);
    require(!wcs.sip, "disabled SIP parsing retained distortion from an earlier chip");
    writeImage(path, sipHeader);
    readImage(path, wcs, &error);
    require(error.empty() && wcs.sip, "a chip with valid SIP retained an earlier error");
    readImage(path, wcs, nullptr);
    require(!wcs.sip, "disabled SIP parsing still loaded a valid distortion model");
}

void testNormHeader(const std::string& input, const std::string& norm,
                    const Cards& template_header, bool use_sip) {
    writeImage(input, template_header);
    require(FitsIO::writeNormHDU(input, norm, 2, 1, {-1.0f, 3.0f}, {0.0},
                                 {2.0, 0.0, 0.0}, 1, 1, use_sip),
            "writing a Stage 1 norm image failed");
    fitsfile* file = nullptr;
    int status = 0, marker = 0;
    fits_open_file(&file, norm.c_str(), READONLY, &status);
    require(status == 0, "could not open norm image");
    fits_read_key(file, TLOGICAL, "FQSIPUSE", &marker, nullptr, &status);
    const bool marker_ok = use_sip ? (status == 0 && marker != 0) : status == KEY_NO_EXIST;
    int close_status = 0;
    fits_close_file(file, &close_status);
    require(marker_ok && close_status == 0, "FQSIPUSE did not reflect actual SIP usage");

    WCSParams fitted;
    fitted.crpix[0] = 11.0;
    fitted.crpix[1] = 23.0;
    fitted.cd[0][0] = 0.125;
    fitted.cd[0][1] = -0.5;
    fitted.cd[1][0] = 0.25;
    fitted.cd[1][1] = -0.125;
    require(FitsIO::updatePara(norm, fitted), "Stage 2 WCS update failed");
    int nx = 0, ny = 0;
    std::vector<float> pixels;
    WCSParams actual;
    std::string error;
    require(FitsIO::readImagePara(norm, nx, ny, pixels, actual, &error) && error.empty()
            && pixels == std::vector<float>{-1.0f, 3.0f}, "norm image or WCS was corrupted");
    if (use_sip) {
        require(actual.crpix[0] == 10.0 && actual.crpix[1] == 20.0
                && actual.cd[0][0] == -0.00005 && actual.cd[1][1] == 0.00005
                && actual.cd[0][1] == 0.0 && actual.cd[1][0] == 0.0
                && actual.sip && actual.sip->a.coefficients[1][2] == 0.125,
                "Stage 2 must preserve the original pixel frame for active SIP");
    } else {
        require(actual.crpix[0] == fitted.crpix[0] && actual.crpix[1] == fitted.crpix[1]
                && actual.cd[0][0] == fitted.cd[0][0] && actual.cd[0][1] == fitted.cd[0][1]
                && actual.cd[1][0] == fitted.cd[1][0] && actual.cd[1][1] == fitted.cd[1][1],
                "Stage 2 must install the fitted CRPIX and CD when SIP was not used");
    }
}

}  // namespace

int main() {
    const auto path = std::filesystem::temp_directory_path()
                      / ("fq_sip_header_" + std::to_string(::getpid()) + ".fits");
    const std::string norm = path.string() + ".norm.fits";
    int result = EXIT_SUCCESS;
    try {
        testHeaders(path.string());
        testNormHeader(path.string(), norm, sipHeader, true);
        testNormHeader(path.string(), norm, tanHeader, false);
        Cards stale = sipHeader;
        stale.emplace_back("FQSIPUSE", "T");
        testNormHeader(path.string(), norm, stale, false);
    } catch (const std::exception& failure) {
        std::cerr << "FitsSipHeaderTest: " << failure.what() << '\n';
        result = EXIT_FAILURE;
    }
    std::filesystem::remove(path);
    std::filesystem::remove(norm);
    return result;
}
