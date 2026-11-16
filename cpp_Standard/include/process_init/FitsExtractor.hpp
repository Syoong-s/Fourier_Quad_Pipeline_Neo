#ifndef FQ_INIT_FITS_EXTRACTOR_HPP
#define FQ_INIT_FITS_EXTRACTOR_HPP

#include "InitConfig.hpp"

#include <filesystem>
#include <string>
#include <vector>

namespace fqinit {

enum class ProductKind {
    Science,
    DqMask,
    Image,  // Generic image product, including RMS layers.
};

enum class ExistingPolicy {
    Fail,
    Resume,
    Overwrite,
};

struct ExtractionResult {
    bool success = false;
    bool resumed = false;
    std::vector<std::filesystem::path> output_paths;
    std::string error;
    int skipped_hdus = 0;
};

// ==========================================
// Class: Describe one output product selected from an archive
// Method: Combine an internal string/integer selector with its destination.
// ==========================================
struct ExtractionRequest {
    ProductKind kind = ProductKind::Science;
    InitConfig::ExtensionSelector extension = std::string{};
    std::filesystem::path final_directory;
    std::string output_stem;  // Empty uses the product's usual exposure stem.
};

// ==========================================
// Function: Extract selected products through one shared archive reader
// Method: Scan/open once, select each product before detector deduplication,
//         and return independent results in request order.
// ==========================================
std::vector<ExtractionResult> extractArchive(
    const std::filesystem::path& source,
    const std::vector<ExtractionRequest>& requests,
    const std::filesystem::path& staging_directory,
    ExistingPolicy policy);

// ==========================================
// Function: Recognize supported initializer archive filenames
// Method: Accept the configured suffix and ordinary uncompressed .fits files.
// ==========================================
bool isArchive(const std::filesystem::path& source);

// ==========================================
// Function: Extract one multi-HDU FITS/FZ archive into pipeline chip images
// Method: Read the source archive in place with CFITSIO, stage uncompressed
//         two-dimensional HDUs, then commit the completed output set.
// ==========================================
ExtractionResult extractArchive(const std::filesystem::path& source,
                                ProductKind kind,
                                const std::filesystem::path& final_directory,
                                const std::filesystem::path& staging_directory,
                                ExistingPolicy policy);

// ==========================================
// Function: Return the exposure stem used by science chip output names
// Method: Remove the configured archive suffix or ordinary .fits suffix.
// ==========================================
std::string archiveStem(const std::filesystem::path& source);

// ==========================================
// Function: Return the DQ exposure stem expected by the pipeline
// Method: Remove the archive suffix and apply the configured DQ stem replacement.
// ==========================================
std::string dqOutputStem(const std::filesystem::path& source);

}  // namespace fqinit

#endif
