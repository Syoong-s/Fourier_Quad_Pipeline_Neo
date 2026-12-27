#ifndef FITSIO_HPP
#define FITSIO_HPP

#include "process_main/SkyProfiles.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

struct SipPolynomial {
    int order = -1;
    std::array<std::array<double, 10>, 10> coefficients{};
};

struct SipDistortion {
    SipPolynomial a, b, ap, bp;
};

struct WCSParams {
    double crpix[2] = {0.0, 0.0};
    double crval[2] = {0.0, 0.0};
    double cd[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    std::optional<SipDistortion> sip;
};

namespace FitsIO {
    // ==========================================
    // Enum: Classify a focused FITS pixel read
    // Method: Separate an absent path from an existing file that cannot supply a pixel.
    // ==========================================
    enum class PixelReadStatus {
        Ok,
        Missing,
        ReadError
    };

    // ==========================================
    // Structure: Describe one contiguous FITS stamp cube
    // Method: Map FITS axes (x, y, stamp) to the in-memory
    //         [stamp][row][col] collection contract.
    // ==========================================
    struct StampCubeShape {
        int nx = 0;
        int ny = 0;
        int count = 0;

        // ==========================================
        // Function: Compare a decoded cube shape with one pipeline contract
        // Method: Require exact x, y, and plane-count equality.
        // ==========================================
        bool matches(int expectedNx, int expectedNy,
                     int expectedCount) const noexcept {
            return nx == expectedNx && ny == expectedNy
                && count == expectedCount;
        }
    };

    struct CubeFile;

    // ==========================================
    // Class: Read bounded ranges of a validated stamp cube
    // Method: Keep one CFITSIO handle and use zero-based plane offsets.
    // ==========================================
    class StampCubeReader {
    public:
        StampCubeReader();
        ~StampCubeReader();
        bool open(const std::string& filename, StampCubeShape& shape);
        bool read(std::size_t first, int count, std::vector<float>& stamps);
        bool readSelected(const std::vector<int>& indices, std::vector<float>& stamps);
        bool close();
    private:
        bool readPlanes(std::size_t first, std::size_t pixels, float* destination);
        std::unique_ptr<CubeFile> file_;
        StampCubeShape shape_;
    };

    // ==========================================
    // Class: Stream stamp planes to a single FITS image
    // Method: Keep the known depth for FFTs. For a selection of unknown size
    //         (count=0), grow the image in batches and validate at finish.
    // ==========================================
    class StampCubeWriter {
    public:
        StampCubeWriter(const std::string& filename, int nx, int ny, int count = 0);
        ~StampCubeWriter();
        void append(const std::vector<float>& stamps);
        void finish(int count);
    private:
        void write(const std::vector<float>& stamps);
        std::unique_ptr<CubeFile> file_;
        std::string filename_;
        StampCubeShape shape_;
        std::size_t planeSize_ = 0;
        int written_ = 0;
        std::vector<float> buffer_;
    };

    // Utility to print cfitsio errors
    void printError(int status);

    // Read CCD number from primary header
    bool readCCDNUM(const std::string& filename, int& ccdNum);

    // Read image dimensions
    bool readPara(const std::string& filename, int& nx, int& ny);

    // ==========================================
    // Function: Load an image and optionally its physical detector
    // Method: Report a missing identity as zero and an invalid one as negative.
    // ==========================================
    bool readImage(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                   int* ccd = nullptr);

    // ==========================================
    // Function: Load a DQ or flat image for a known detector
    // Method: Permit an absent identity only when the filename is unambiguous.
    // ==========================================
    bool readCalibration(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                         int expected_ccd, bool require_ccd);

    // ==========================================
    // Function: Resolve the same physical super-flat at Stages 1 and 3
    // Method: Use positive CCDNUM or a canonical suffix when the keyword is absent.
    // ==========================================
    bool readFlatField(const std::string& directory, int suffix, int science_ccd,
                       int& nx, int& ny, std::vector<float>& data, const std::string& override_path = {});

    // ==========================================
    // Function: Read normalized pixels and Stage-1 coefficient metadata
    // Method: Open one norm FITS once and recover the image, background coefficients, and
    //         sigma-plane coefficients from its primary HDU.
    // ==========================================
    bool readNormHDU(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                     std::vector<double>& bg_coeffs, std::vector<double>& sig_coeffs,
                     int ccd_split, int nbg, SkyProfiles* profiles = nullptr);

    // ==========================================
    // Function: Read the first pixel of one two-dimensional FITS image
    // Method: Validate the image shape and transfer a single float without loading the CCD.
    // ==========================================
    PixelReadStatus readFirstPixel(const std::string& filename, float& value);

    // Supplying sip_error enables optional TAN-SIP parsing. An invalid SIP
    // header leaves the linear WCS available and returns its diagnostic there.
    bool readImagePara(const std::string& filename, int& nx, int& ny, std::vector<float>& data,
                       WCSParams& wcs, std::string* sip_error = nullptr, int* ccd = nullptr);

    // Update WCS keywords in a FITS file
    bool updatePara(const std::string& filename, const WCSParams& wcs);

    // Create a new FITS file, copy headers from file1, and write array
    bool writeImageCopyHDU(const std::string& templateFile, const std::string& filename, int nx, int ny, const std::vector<float>& data);

    // ==========================================
    // Function: Write normalized pixels and Stage-1 coefficient metadata
    // Method: Copy the template primary HDU, add one long-string keyword per amplifier and
    //         coefficient family, then write the normalized image pixels.
    // ==========================================
    bool writeNormHDU(const std::string& templateFile, const std::string& filename, int nx, int ny,
                      const std::vector<float>& data, const std::vector<double>& bg_coeffs,
                      const std::vector<double>& sig_coeffs, int ccd_split, int nbg,
                      bool used_input_sip = false, const SkyProfiles& profiles = {});

    // Write a standard 2D float image
    bool writeImage(const std::string& filename, int nx, int ny, const std::vector<float>& data);

    // ==========================================
    // Function: Read one contiguous three-dimensional stamp cube
    // Method: Decode (x, y, stamp) axes from the FITS header and return pixels
    //         in [stamp][row][col] order without caller-supplied mosaic geometry.
    // ==========================================
    bool readStampCube(const std::string& filename, StampCubeShape& shape,
                       std::vector<float>& stamps);

    // ==========================================
    // Function: Write one contiguous three-dimensional stamp cube
    // Method: Require exactly count * ny * nx pixels and store axes
    //         (x, y, stamp) with self-describing Fourier_Quad keywords.
    // ==========================================
    bool writeStampCube(const std::string& filename, int nx, int ny, int count,
                        const std::vector<float>& stamps);

    // ==========================================
    // Function: Compact and write selected planes from one stamp collection
    // Method: Preserve input order, retain planes matching selectedValue, and
    //         publish an exact-size three-dimensional cube.
    // ==========================================
    bool writeSelectedStampCube(const std::string& filename, int nx, int ny,
                                const std::vector<float>& stamps,
                                int inputCount,
                                const std::vector<int>& selection,
                                int selectedValue);

    // Stateful class for writing serial stamps to a FITS file
    class FitsSerialWriter {
    public:
        FitsSerialWriter();
        ~FitsSerialWriter();

        bool init(const std::string& filename);
        bool writeStamp(int nx, int ny, const std::vector<float>& data, bool newHdu);
        bool writeKey(const std::string& keyName, int val, const std::string& comment);
        void close();

    private:
        void* fptr; // fitsfile* typecast to void* to avoid exposing cfitsio headers in FitsIO.hpp
        int status;
        std::string outputFilename;
    };
}

#endif // FITSIO_HPP
