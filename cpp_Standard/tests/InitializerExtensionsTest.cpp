#include "RuntimeConfig.hpp"
#include "general/MPIScheduler.hpp"
#include "process_init/FitsExtractor.hpp"
#include "process_init/process_init.hpp"

#include <fitsio.h>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {
namespace fs = std::filesystem;
using fqinit::ExistingPolicy;
using fqinit::ExtractionRequest;
using fqinit::ProductKind;

// ==========================================
// Function: Fail all regression ranks on a violated requirement
// Method: Report the focused assertion and abort the test communicator.
// ==========================================
void require(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "Initializer extension test failed: " << message << '\n';
        MPI_Abort(MPIScheduler::state.communicator, EXIT_FAILURE);
    }
}

// ==========================================
// Function: Finish a synthetic FITS operation with checked status
// Method: Close with a fresh status and report both operation and close failures.
// ==========================================
void closeFits(fitsfile* file, int status) {
    int close_status = 0;
    if (file) fits_close_file(file, &close_status);
    require(status == 0 && close_status == 0, "synthetic FITS I/O failed");
}

// ==========================================
// Function: Write a small labeled detector layer
// Method: Use distinct pixel values and write Science WCS plus optional DET_ID.
// ==========================================
void appendLayer(fitsfile* file, int detector, const std::string& layer,
                 bool numbered = true) {
    int status = 0;
    long axes[] = {2, 2};
    fits_create_img(file, layer == "DQ" ? LONG_IMG : FLOAT_IMG, 2, axes, &status);
    const std::string name = numbered ? "DET" + std::to_string(detector) + "." + layer : layer;
    fits_update_key(file, TSTRING, "EXTNAME", const_cast<char*>(name.c_str()), nullptr, &status);
    if (numbered && detector != 44) {
        const std::string id = std::to_string(detector);
        fits_update_key(file, TSTRING, "DET_ID", const_cast<char*>(id.c_str()), nullptr, &status);
    }
    if (layer == "SCI") {
        double wcs = 1.0;
        for (const char* key : {"CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2",
                                "CD1_1", "CD1_2", "CD2_1", "CD2_2"})
            fits_update_key(file, TDOUBLE, key, &wcs, nullptr, &status);
    }
    const float offset = layer == "SCI" ? 1000.0f : layer == "RMS" ? 100.0f : 0.0f;
    float pixels[] = {detector + offset, 1.0f, 2.0f, 3.0f};
    if (layer == "DQ") {
        int flags[] = {detector, 1, 2, 3};
        fits_write_img(file, TINT, 1, 4, flags, &status);
    } else {
        fits_write_img(file, TFLOAT, 1, 4, pixels, &status);
    }
    char note[] = "optional metadata";
    fits_update_key(file, TSTRING, "TESTNOTE", note, nullptr, &status);
    require(status == 0, "cannot append synthetic layer");
}

// ==========================================
// Function: Create a sixteen-detector, three-layer archive
// Method: Reverse detector order and place RMS/DQ ahead of SCI. Optionally
//         omit DQ or give one DQ layer an invalid native CCDNUM.
// ==========================================
void createLayers(const fs::path& path, bool missing_dq = false, bool compressed = false,
                  bool invalid_dq = false) {
    fs::create_directories(path.parent_path());
    fitsfile* file = nullptr;
    int status = 0;
    fits_create_file(&file, ("!" + path.string()).c_str(), &status);
    fits_create_img(file, BYTE_IMG, 0, nullptr, &status);
    if (compressed) {
        fits_set_compression_type(file, GZIP_1, &status);
        fits_set_quantize_level(file, 0.0f, &status);
    }
    for (int row = 4; row >= 1; --row) {
        for (int column = 4; column >= 1; --column) {
            const int detector = row * 10 + column;
            appendLayer(file, detector, "RMS");
            if (!missing_dq || detector != 11) {
                appendLayer(file, detector, "DQ");
                if (invalid_dq && detector == 11) {
                    int ccdnum = 0;
                    fits_update_key(file, TINT, "CCDNUM", &ccdnum, nullptr, &status);
                }
            }
            appendLayer(file, detector, "SCI");
        }
    }
    closeFits(file, status);
}

// ==========================================
// Function: Inspect an extracted image's identity, layer, and pixel value
// Method: Require an uncompressed primary image and compare copied metadata.
// ==========================================
void checkImage(const fs::path& path, int detector, const std::string& layer) {
    fitsfile* file = nullptr;
    int status = 0, number = 0, hdu = 0;
    char name[FLEN_VALUE] = {};
    float pixel = 0.0f;
    fits_open_file(&file, path.string().c_str(), READONLY, &status);
    fits_get_hdu_num(file, &hdu);
    require(hdu == 1 && !fits_is_compressed_image(file, &status), "output must be an uncompressed primary image");
    fits_read_key(file, TINT, "CCDNUM", &number, nullptr, &status);
    fits_read_key(file, TSTRING, "EXTNAME", name, nullptr, &status);
    fits_read_img(file, TFLOAT, 1, 1, nullptr, &pixel, nullptr, &status);
    closeFits(file, status);
    const float offset = layer == "SCI" ? 1000.0f : layer == "RMS" ? 100.0f : 0.0f;
    require(number == detector && std::string(name) == "DET" + std::to_string(detector) + "." + layer,
            "detector/layer metadata mismatch");
    require(pixel == detector + offset, "selected image pixels mismatch");
}

// ==========================================
// Function: Read a generated text artifact
// Method: Preserve its complete contents for manifest and list assertions.
// ==========================================
std::string readText(const fs::path& path) {
    std::ifstream input(path);
    require(input.is_open(), "missing text artifact " + path.string());
    std::ostringstream text;
    text << input.rdbuf();
    return text.str();
}

// ==========================================
// Function: Exercise typed selectors, concurrent products, salvage, and resume
// Method: Use the shared extractor directly and inspect real FITS outputs.
// ==========================================
void testCore(const fs::path& root) {
    const auto archive = root / "core.fits";
    createLayers(archive);
    const std::vector<ExtractionRequest> requests = {
        {ProductKind::Science, std::string("SCI"), root / "core_science", {}},
        {ProductKind::DqMask, std::string("DQ"), root / "core_dq", {}},
    };
    auto results = fqinit::extractArchive(archive, requests, root / "stage", ExistingPolicy::Fail);
    require(results.size() == 2 && results[0].output_paths.size() == 16
            && results[1].output_paths.size() == 16 && results[0].skipped_hdus == 0,
            "shared reader must extract sixteen SCI and DQ layers");
    checkImage(results[0].output_paths.front(), 44, "SCI");
    checkImage(results[1].output_paths.back(), 11, "DQ");

    fs::remove(results[0].output_paths.front());
    fitsfile* changed = nullptr;
    int status = 0;
    fits_open_file(&changed, results[0].output_paths.back().string().c_str(), READWRITE, &status);
    char wrong_layer[] = "DET11.RMS";
    fits_update_key(changed, TSTRING, "EXTNAME", wrong_layer, nullptr, &status);
    closeFits(changed, status);
    results = fqinit::extractArchive(archive, requests, root / "stage", ExistingPolicy::Resume);
    require(results[0].output_paths.front().filename() == "core_44.fits"
            && results[1].resumed, "partial resume must retain source detector order");
    checkImage(results[0].output_paths.front(), 44, "SCI");
    checkImage(results[0].output_paths.back(), 11, "SCI");
    fs::remove(results[1].output_paths.front());
    const auto failed = fqinit::extractArchive(archive, requests, root / "stage", ExistingPolicy::Fail);
    require(!failed[0].success && !failed[1].success, "existing-output preflight must reject both products");
    require(!fs::exists(results[1].output_paths.front()), "failed preflight must leave missing products pending");

    auto rms = fqinit::extractArchive(archive,
        {{ProductKind::Image, std::string("DET44.RMS"), root / "exact_rms", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(rms[0].success && rms[0].output_paths.size() == 1, "full EXTNAME must select one image");
    checkImage(rms[0].output_paths.front(), 44, "RMS");
    auto numeric = fqinit::extractArchive(archive,
        {{ProductKind::Science, 3, root / "number_science", {}},
         {ProductKind::Image, 1, root / "number_rms", {}}}, root / "stage", ExistingPolicy::Fail);
    require(numeric[0].output_paths.size() == 1 && numeric[1].output_paths.size() == 1,
            "integer selector must address the physical FITS extension");
    checkImage(numeric[0].output_paths.front(), 44, "SCI");
    checkImage(numeric[1].output_paths.front(), 44, "RMS");
    auto missing = fqinit::extractArchive(archive,
        {{ProductKind::Image, std::string("UNKNOWN"), root / "missing", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(!missing[0].success && !missing[0].error.empty(), "missing selector must report failure");
    auto collision = fqinit::extractArchive(archive,
        {{ProductKind::Science, std::string("SCI"), root / "collision", {}},
         {ProductKind::Image, std::string("RMS"), root / "collision", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(!collision[0].success && !collision[1].success && !fs::exists(root / "collision"),
            "conflicting product paths must fail before extraction");

    const auto compressed_archive = root / "compressed.fits.fz";
    createLayers(compressed_archive, false, true);
    const auto compressed = fqinit::extractArchive(compressed_archive,
        {{ProductKind::Science, std::string("SCI"), root / "compressed_science", {}},
         {ProductKind::DqMask, std::string("DQ"), root / "compressed_dq", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(compressed[0].output_paths.size() == 16 && compressed[1].output_paths.size() == 16,
            "tile-compressed archives must support the same layer selectors");
    checkImage(compressed[0].output_paths.front(), 44, "SCI");
    checkImage(compressed[1].output_paths.back(), 11, "DQ");

    // Force the optional-card salvage branch without changing physical structure.
    std::string bytes = readText(archive);
    const auto note = bytes.find("TESTNOTE");
    require(note != std::string::npos, "fixture has no optional card");
    std::string damaged = "BROKEN  = 'unterminated";
    damaged.resize(80, ' ');
    std::fstream patch(archive, std::ios::in | std::ios::out | std::ios::binary);
    patch.seekp(static_cast<std::streamoff>(note));
    patch.write(damaged.data(), damaged.size());
    patch.close();
    auto salvaged = fqinit::extractArchive(archive,
        {{ProductKind::Image, std::string("RMS"), root / "salvaged", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(salvaged[0].output_paths.size() == 16, "salvage must preserve extension selection");
    checkImage(salvaged[0].output_paths.front(), 44, "RMS");
    require(!fs::exists(root / "stage"), "shared extraction must clean temporary files");
}

// ==========================================
// Function: Verify one identified detector in an extension or primary image
// Method: Supply mismatched names/numbers and preserve the stored detector ID.
// ==========================================
void testSingleImages(const fs::path& root) {
    for (const std::string filename : {"single.fits", "single.fits.fz", "primary.fits"}) {
        const auto archive = root / filename;
        fitsfile* file = nullptr;
        int status = 0;
        fits_create_file(&file, ("!" + archive.string()).c_str(), &status);
        if (filename != "primary.fits") fits_create_img(file, BYTE_IMG, 0, nullptr, &status);
        if (filename == "single.fits.fz") {
            fits_set_compression_type(file, GZIP_1, &status);
            fits_set_quantize_level(file, 0.0f, &status);
        }
        appendLayer(file, 7, "SCI");
        closeFits(file, status);
        const auto selected = fqinit::extractArchive(archive,
            {{ProductKind::Science, std::string("UNMATCHED"), root / (filename + "_out") / "science", {}},
             {ProductKind::DqMask, 999, root / (filename + "_out") / "dq", {}}},
            root / "stage", ExistingPolicy::Fail);
        require(selected[0].success && selected[1].success
                && selected[0].output_paths.size() == 1 && selected[1].output_paths.size() == 1,
                "sole image must bypass selector names and indices");
        checkImage(selected[0].output_paths.front(), 7, "SCI");
        checkImage(selected[1].output_paths.front(), 7, "SCI");
    }
}

// ==========================================
// Function: Create one image layer for each of sixteen identified detectors
// Method: Store explicit CCDNUM values with plain or compressed image pixels.
// ==========================================
void createSingleLayerArchive(const fs::path& path, const std::string& layer,
                              bool compressed = false) {
    fs::create_directories(path.parent_path());
    fitsfile* file = nullptr;
    int status = 0;
    fits_create_file(&file, ("!" + path.string()).c_str(), &status);
    fits_create_img(file, BYTE_IMG, 0, nullptr, &status);
    if (compressed) {
        fits_set_compression_type(file, GZIP_1, &status);
        fits_set_quantize_level(file, 0.0f, &status);
    }
    for (int row = 4; row >= 1; --row) {
        for (int column = 4; column >= 1; --column) {
            int detector = row * 10 + column;
            appendLayer(file, detector, layer);
            fits_update_key(file, TINT, "CCDNUM", &detector, nullptr, &status);
        }
    }
    closeFits(file, status);
}

// ==========================================
// Function: Verify selector bypass for each detector's only image
// Method: Exercise sixteen-detector archives and a mixed single/multilayer
//         archive with mismatched names and out-of-range extension numbers.
// ==========================================
void testSingleLayerPerDetector(const fs::path& root) {
    for (bool compressed : {false, true}) {
        const std::string label = compressed ? "one_per_ccd_compressed" : "one_per_ccd";
        const auto archive = root / (label + (compressed ? ".fits.fz" : ".fits"));
        createSingleLayerArchive(archive, "SCI", compressed);
        const auto results = fqinit::extractArchive(archive,
            {{ProductKind::Science, std::string("UNMATCHED"), root / label / "science", {}},
             {ProductKind::Image, 999, root / label / "copy", {}}},
            root / "stage", ExistingPolicy::Fail);
        require(results[0].success && results[1].success
                && results[0].output_paths.size() == 16 && results[1].output_paths.size() == 16,
                "one image per CCD must bypass selectors for all sixteen CCDs");
        require(results[0].skipped_hdus == 0 && results[1].skipped_hdus == 0,
                "single-layer detector groups must not be skipped");
        checkImage(results[0].output_paths.front(), 44, "SCI");
        checkImage(results[1].output_paths.back(), 11, "SCI");
    }

    const auto mixed = root / "mixed.fits";
    fitsfile* file = nullptr;
    int status = 0;
    fits_create_file(&file, ("!" + mixed.string()).c_str(), &status);
    fits_create_img(file, BYTE_IMG, 0, nullptr, &status);
    appendLayer(file, 11, "RMS");
    appendLayer(file, 7, "SCI");
    appendLayer(file, 11, "DQ");
    appendLayer(file, 11, "SCI");
    closeFits(file, status);
    const auto selected = fqinit::extractArchive(mixed,
        {{ProductKind::Science, std::string("SCI"), root / "mixed_science", {}},
         {ProductKind::Image, std::string("DQ"), root / "mixed_dq", {}},
         {ProductKind::Image, std::string("UNMATCHED"), root / "mixed_name_bypass", {}},
         {ProductKind::Image, 999, root / "mixed_number_bypass", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(selected[0].output_paths.size() == 2 && selected[1].output_paths.size() == 2,
            "mixed archive must apply selection independently to each CCD");
    checkImage(selected[0].output_paths[0], 7, "SCI");
    checkImage(selected[0].output_paths[1], 11, "SCI");
    checkImage(selected[1].output_paths[0], 7, "SCI");
    checkImage(selected[1].output_paths[1], 11, "DQ");
    require(selected[2].output_paths.size() == 1 && selected[3].output_paths.size() == 1,
            "mismatched selectors must retain only the single-layer CCD");
    checkImage(selected[2].output_paths.front(), 7, "SCI");
    checkImage(selected[3].output_paths.front(), 7, "SCI");
}

// ==========================================
// Function: Verify that image extraction requires a stored detector identity
// Method: Supply a sole unnumbered SCI image and check the failed result.
// ==========================================
void testMissingDetectorIdentity(const fs::path& root) {
    const auto archive = root / "missing_detector.fits";
    fitsfile* file = nullptr;
    int status = 0;
    fits_create_file(&file, ("!" + archive.string()).c_str(), &status);
    fits_create_img(file, BYTE_IMG, 0, nullptr, &status);
    appendLayer(file, 1, "SCI", false);
    closeFits(file, status);
    const auto selected = fqinit::extractArchive(archive,
        {{ProductKind::Science, std::string{}, root / "missing_detector_out", {}}},
        root / "stage", ExistingPolicy::Fail);
    require(!selected[0].success && selected[0].output_paths.empty()
            && selected[0].skipped_hdus == 1,
            "missing detector identity must be reported as a skipped image");
    require(!fs::exists(root / "missing_detector_out"), "unidentified image must produce no output");
}

// ==========================================
// Function: Run the public process_init entry point from INI-resolved options
// Method: Apply a dataset-specific expression through production configuration
//         parsing and verify the generated list.
// ==========================================
void runInit(const fs::path& root, const std::string& label, const std::string& options,
             const std::string& filename_match = "\"expo\"") {
    RuntimeConfig config = makeDefaultRuntimeConfig();
    const auto output = root / label;
    const std::string ini = "[process]\nrun_process_init=true\n[init]\nscience_root="
        + (root / "science").string() + "\ndq_root=" + (root / "dq").string()
        + "\noutput_root=" + output.string()
        + "\ndatasets=target:" + filename_match + "\nScience_Ext=SCI\nDq_Ext=DQ\n" + options;
    if (MPIScheduler::state.rank == 0) {
        std::ofstream saved(root / (label + ".ini"));
        saved << ini;
    }
    std::string error;
    require(applyRuntimeConfigText(ini, label, config, error), error);
    require(validateRuntimeConfig(config, error), error);
    std::string list;
    require(process_init(config, config.init.datasets.front(), list) == 0,
            "process_init failed for " + label);
    require(list == (output / "expo_target.list").string(), "generated list path mismatch");
}

// ==========================================
// Function: Exercise extraction modes and current-run exposure selection
// Method: Share fixtures across MPI ranks and inspect paired products, manifests,
//         and lists after narrowing an expression during resume and overwrite.
// ==========================================
void testInitializer(const fs::path& root) {
    const bool leader = MPIScheduler::state.rank == 0;
    if (leader) {
        createLayers(root / "science" / "expo_ooi.fits");
        createLayers(root / "dq" / "expo_ood.fits");
        createLayers(root / "science" / "expo_two_ooi.fits");
        createLayers(root / "dq" / "expo_two_ood.fits");
        fs::create_directories(root / "science" / "expo_two_parent");
        fs::create_directories(root / "dq" / "expo_two_parent");
        createLayers(root / "science" / "expo_two_parent" / "unrelated_ooi.fits");
        createLayers(root / "dq" / "expo_two_parent" / "unrelated_ood.fits");
        createLayers(root / "science" / "expo_unsupported.txt");
    }
    MPIScheduler::barrier();
    runInit(root, "paired", "DecomType=1\ndq_root=/missing/ignored/dq\nInit_Dq=1\n");
    runInit(root, "separate", "DecomType=2\nInit_Dq=1\n");
    runInit(root, "integer", "DecomType=2\nInit_Dq=1\nScience_Ext=3\nDq_Ext=2\n");
    for (int mode : {1, 2})
        runInit(root, "science_only_" + std::to_string(mode),
                "DecomType=" + std::to_string(mode) + "\nInit_Dq=0\ndq_root=\n");
    for (const std::string policy : {"resume", "overwrite"}) {
        const auto label = "selection_" + policy;
        runInit(root, label, "DecomType=2\nInit_Dq=1\n",
                R"("expo" && ("expo" || "two") && ("ooi" || "ood"))");
        runInit(root, label, "DecomType=2\nInit_Dq=1\nexisting=" + policy + "\n",
                R"("two" && ("ooi" || "ood"))");
        if (leader) {
            const auto output = root / label;
            const auto exposures = readText(output / "expo_target.list");
            require(exposures.find("expo_two_ooi.list") != std::string::npos
                    && exposures.find("expo_ooi.list") == std::string::npos,
                    "narrowed selection must publish only current-run exposures");
            const auto chips = readText(output / "fits_target.list");
            require(chips.find("expo_two_ooi") != std::string::npos
                    && chips.find("expo_ooi") == std::string::npos,
                    "flat FITS list must follow the narrowed selection");
        }
        MPIScheduler::barrier();
    }
    if (leader) {
        for (const std::string label : {"paired", "separate"}) {
            const auto target = root / label / "target";
            checkImage(target / "science/expo_ooi/expo_ooi_44.fits", 44, "SCI");
            checkImage(target / "dqmask/expo_ooi/expo_ooi_44.fits", 44, "DQ");
            const auto manifest = readText(root / label / "init_target_manifest.json");
            require(manifest.find("\"science_images\": 32") != std::string::npos
                    && manifest.find("\"dq_images\": 32") != std::string::npos,
                    "manifest must count selected layers");
        }
        for (int mode : {1, 2}) {
            const auto output = root / ("science_only_" + std::to_string(mode));
            require(fs::is_empty(output / "target/dqmask"), "Science-only run must produce no DQ files");
            require(readText(output / "init_target_manifest.json").find("\"dq_sources\": 0") != std::string::npos,
                    "Science-only run must schedule no DQ archives");
        }
        checkImage(root / "integer/target/science/expo_ooi/expo_ooi_44.fits", 44, "SCI");
        checkImage(root / "integer/target/dqmask/expo_ooi/expo_ooi_44.fits", 44, "DQ");
        createLayers(root / "science" / "expo_ooi.fits", true);
    }
    MPIScheduler::barrier();
    runInit(root, "missing_pair", "DecomType=1\nInit_Dq=1\n");
    if (leader) {
        const auto list = root / "missing_pair/target/expolists/expo_ooi.list";
        require(readText(list).find("expo_ooi_11.fits") == std::string::npos,
                "Science without a matching DQ must stay out of paired lists");
        createLayers(root / "science" / "expo_ooi.fits");
    }
    MPIScheduler::barrier();
    runInit(root, "missing_pair", "DecomType=1\nInit_Dq=1\nexisting=resume\n");
    if (leader)
        require(readText(root / "missing_pair/target/expolists/expo_ooi.list").find("expo_ooi_11.fits")
                    != std::string::npos, "resume must restore a newly available detector pair");

    const auto single_layer_root = root / "single_layer_init";
    if (leader) {
        createSingleLayerArchive(single_layer_root / "science/expo_ooi.fits", "SCI");
        createSingleLayerArchive(single_layer_root / "dq/expo_ood.fits.fz", "DQ", true);
    }
    MPIScheduler::barrier();
    runInit(single_layer_root, "separate_bypass",
            "DecomType=2\nInit_Dq=1\nScience_Ext=UNMATCHED\nDq_Ext=999\n");
    if (leader) {
        const auto output = single_layer_root / "separate_bypass";
        const auto manifest = readText(output / "init_target_manifest.json");
        require(manifest.find("\"science_images\": 16") != std::string::npos
                && manifest.find("\"dq_images\": 16") != std::string::npos,
                "initializer must publish every single-layer Science/DQ detector");
        checkImage(output / "target/science/expo_ooi/expo_ooi_44.fits", 44, "SCI");
        checkImage(output / "target/dqmask/expo_ooi/expo_ooi_11.fits", 11, "DQ");
    }
}

// ==========================================
// Function: Verify Science-led scheduling for separate DQ archives
// Method: Check usable Science with absent or damaged DQ, skip DQ when Science
//         fails, and recover DQ on resume without rewriting Science FITS.
// ==========================================
void testSeparateDqAfterScience(const fs::path& root) {
    const bool leader = MPIScheduler::state.rank == 0;
    const auto science = root / "science";
    const auto dq = root / "dq";
    const auto dq_partial = dq / "nested/expo_partial_ood.fits.fz";
    const auto dq_bad = dq / "expo_bad_mask_ood.fits";
    if (leader) {
        createLayers(science / "expo_partial_ooi.fits");
        createLayers(science / "expo_missing_ooi.fits");
        createLayers(science / "expo_bad_mask_ooi.fits");
        std::ofstream(science / "expo_bad_science_ooi.fits") << "not FITS";
        createLayers(dq_partial, false, true, true);
        std::ofstream(dq_bad) << "not FITS";
        createLayers(dq / "expo_bad_science_ood.fits");
        createLayers(dq / "expo_unmatched_ood.fits");
    }
    MPIScheduler::barrier();

    const std::string options = "DecomType=2\nInit_Dq=1\n";
    const std::string expression = R"("ooi")";
    runInit(root, "no_dq", options + "dq_root=" + (root / "absent").string() + '\n', expression);
    runInit(root, "separate_dq", options, expression);

    const auto output = root / "separate_dq";
    const auto target = output / "target";
    const auto science_chip = target / "science/expo_partial_ooi/expo_partial_ooi_11.fits";
    fs::file_time_type science_mtime;
    std::string original_list;
    if (leader) {
        original_list = readText(output / "expo_target.list");
        for (const std::string exposure : {"expo_partial_ooi", "expo_missing_ooi", "expo_bad_mask_ooi"}) {
            const auto name = exposure + ".list";
            require(original_list.find(name) != std::string::npos,
                    "DQ problems must not exclude Science exposures");
            require(readText(target / "expolists" / name).find(exposure + "_11.fits") != std::string::npos,
                    "DQ problems must not remove usable Science CCDs");
            require(readText(root / "no_dq/expo_target.list").find(name) != std::string::npos,
                    "missing DQ root must still permit Science exposure publication");
        }
        require(fs::is_empty(root / "no_dq/target/dqmask"), "missing DQ root produced mask files");
        require(original_list.find("expo_bad_science_ooi.list") == std::string::npos,
                "unusable Science exposure must stay out of the exposure list");
        require(!fs::exists(target / "dqmask/expo_bad_science_ooi")
                && !fs::exists(target / "dqmask/expo_unmatched_ooi"),
                "DQ must be gated by a usable Science exposure");
        require(!fs::exists(target / "dqmask/expo_partial_ooi/expo_partial_ooi_11.fits"),
                "DQ CCD with invalid identity must stay absent");
        checkImage(target / "dqmask/expo_partial_ooi/expo_partial_ooi_44.fits", 44, "DQ");
        checkImage(science_chip, 11, "SCI");
        science_mtime = fs::last_write_time(science_chip);
        const auto manifest = readText(output / "init_target_manifest.json");
        require(manifest.find("\"science_images\": 48") != std::string::npos
                && manifest.find("\"dq_sources\": 2") != std::string::npos
                && manifest.find("\"dq_images\": 15") != std::string::npos
                && manifest.find("\"unavailable_dq_exposures\": [\"expo_missing_ooi\"]") != std::string::npos
                && manifest.find(dq_bad.string()) != std::string::npos
                && manifest.find("\"partial_sources\": [\"" + dq_partial.string() + "\"]") != std::string::npos,
                "manifest lost distinct absent, failed, or partial DQ results");

        createLayers(dq_partial, false, true);
        createLayers(dq / "expo_missing_ood.fits");
        createLayers(dq_bad);
    }
    MPIScheduler::barrier();
    runInit(root, "separate_dq", options + "existing=resume\n", expression);
    if (leader) {
        require(fs::last_write_time(science_chip) == science_mtime,
                "resume rewrote an existing valid Science FITS");
        require(readText(output / "expo_target.list") == original_list,
                "DQ recovery changed the Science exposure list");
        checkImage(target / "dqmask/expo_partial_ooi/expo_partial_ooi_11.fits", 11, "DQ");
        checkImage(target / "dqmask/expo_missing_ooi/expo_missing_ooi_11.fits", 11, "DQ");
        checkImage(target / "dqmask/expo_bad_mask_ooi/expo_bad_mask_ooi_11.fits", 11, "DQ");
    }
}
} // namespace

// ==========================================
// Function: Run focused extraction and MPI initialization regressions
// Method: Build native temporary fixtures, exercise all entry points, and clean
//         unless the caller supplies a directory for executable smoke checks.
// ==========================================
int main(int argc, char** argv) {
    MPIScheduler::init(argc, argv);
    std::string root;
    if (MPIScheduler::state.rank == 0)
        root = argc == 2 ? fs::absolute(argv[1]).string()
            : (fs::temp_directory_path() / ("fq_init_extensions_"
                + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    int length = static_cast<int>(root.size());
    MPI_Bcast(&length, 1, MPI_INT, 0, MPIScheduler::state.communicator);
    root.resize(static_cast<std::size_t>(length));
    MPI_Bcast(root.data(), length, MPI_CHAR, 0, MPIScheduler::state.communicator);
    if (MPIScheduler::state.rank == 0) {
        fs::create_directories(root);
        testCore(root);
        testSingleImages(root);
        testSingleLayerPerDetector(root);
        testMissingDetectorIdentity(root);
    }
    MPIScheduler::barrier();
    testInitializer(root);
    testSeparateDqAfterScience(fs::path(root) / "science_led");
    MPIScheduler::barrier();
    if (MPIScheduler::state.rank == 0) {
        if (argc != 2) fs::remove_all(root);
        std::cout << "Initializer extension tests passed\n";
    }
    MPIScheduler::finalize();
    return EXIT_SUCCESS;
}
