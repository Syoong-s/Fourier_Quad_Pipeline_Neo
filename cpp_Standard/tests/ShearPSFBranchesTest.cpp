#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "general/OutputLayout.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/ShearMeasurement.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace fs = std::filesystem;
namespace lc = LensingConfig;
constexpr int side = lc::step_psf;
constexpr int ns = lc::ns;
constexpr int stars = lc::nstar_min_local;
constexpr int center = ns / 2;

// ==========================================
// Function: Check the cached cutoff grid against the exhaustive minimum
// Method: Change the grid size, cross the center and include ties, missing
//         crossings and NaNs. Revisit the original size after a resize.
// ==========================================
bool verifyWindows() {
    for (const int n : {7, 12, ns, 7}) {
        std::vector<float> map(n * n, 2.0f);
        for (int step = -1; step < n * n; step += 3) {
            if (step >= 0) map[step] = step % 2 ? 1.0f : std::numeric_limits<float>::quiet_NaN();
            float expected = 1.0e10f;
            for (int j = 0; j < n * n; ++j) {
                if (map[j] > 1.0f) continue;
                const float x = j % n - n / 2;
                const float y = j / n - n / 2;
                expected = std::min(expected, x * x + y * y);
            }
            float actual = 0;
            ShearMeasurement::getWindowMinK(n, map, 1.0f, actual);
            if (actual != std::sqrt(expected)) return false;
        }
    }
    return true;
}

// ==========================================
// Function: Exercise one real Stage 7 invocation for a single prepared source
// Method: Write a polynomial with a known one-pixel difference from its
//         reference. Use a separate, broader hybrid map for the measurement.
// ==========================================
bool exercise(const std::string& root, const std::string& mode) {
    const auto chip = [&](const std::string& folder, const std::string& suffix) {
        const auto path = OutputLayout::chipPath(root, "stamps/" + folder, "exp_1", suffix);
        fs::create_directories(fs::path(path).parent_path());
        return path;
    };
    const auto file = chip("dat_Shear", "_shear.dat");
    const auto coe = chip("dat_PsfFit", "_PSF_coe_local.dat");
    fs::create_directories(root + "/astrometry/Head");
    {
        std::ofstream head(root + "/astrometry/Head/exp.head");
        head << "31 -1.5\n";
        for (int i = 0; i < lc::npd; ++i) head << "0 0\n";
        head << "1 1 50 50 -7.2e-5 0 0 7.2e-5\n";
        std::ofstream info(chip("dat_SrcInfo", "_source_info.dat"));
        info << "header\n1 " << side / 2.0 << " " << side / 2.0
             << " 2 80 10 10 400 36 0 6 25\n";
    }
    if (!FitsIO::writeImage(chip("Norm", "_norm.fits"), 1, 1, {-1.0f})) return false;
    std::vector<float> power(ns * ns), local(ns * ns);
    for (int i = 0; i < ns * ns; ++i) {
        double x = i % ns - center, y = i / ns - center;
        power[i] = std::exp(-(2 * x * x + y * y) / 32.0);
        local[i] = std::exp(-(x * x + y * y) / 90.0);
    }
    if (!FitsIO::writeStampCube(chip("fits_SrcP", "_source_p.fits"), ns, ns, 1, power)) return false;
    if (mode == "external") {
        if (!FitsIO::writeImage(root + "/PSF.fits", ns, ns, power)) return false;
    } else if (mode == "pca") {
        fs::create_directories(root + "/stamps/dat_Rescale");
        std::ofstream(root + "/stamps/dat_Rescale/exp_factor.dat") << "1\n";
        PSFModel::pca_cache.detector_slots.assign(1, -1);
        PSFModel::pca_cache.data_loaded = true;
    } else if (mode == "hybrid") {
        std::vector<float> map(side * side);
        for (int i = 0; i < ns * ns; ++i) map[(i / ns) * side + i % ns] = local[i];
        map.back() = 1.0f;
        map[(side - 2) * side + side - 2] = stars;
        if (!FitsIO::writeImage(chip("fits_PsfLocal", "_PSF_local.fits"), side, side, map)) return false;
    }
    const auto measure = [&](bool offset, float mean, float deviation, float expected) {
        if (mode != "external") {
            std::ofstream table(coe);
            table << std::setprecision(17) << stars << " 1 " << mean << " " << deviation << "\n";
            for (int i = 0; i < ns * ns; ++i) {
                const bool bump = offset && i == center * ns + center;
                const double level = power[i];
                table << (level + (bump && mode != "hybrid" ? 1.0 : 0.0));
                for (int k = 1; k < lc::npl; ++k) {
                    table << " " << (bump && mode == "hybrid" && k == 1 ? 2.0 / side : 0.0);
                }
                table << " " << level << "\n";
            }
        }
        ShearMeasurement::expoShear(1, {root + "/science/exp/exp_1.fits"}, root, side, side);
        std::ifstream output(file);
        std::string header;
        std::getline(output, header);
        std::array<float, lc::shear_cat_ncols> row{};
        for (float& value : row) if (!(output >> value) || !std::isfinite(value)) return false;
        if (row[0] != expected) return false;
        if (expected == -99999.0f) {
            for (float value : row) if (value != expected) return false;
            return true;
        }
        if (mode == "hybrid") {
            float width = 0;
            ShearMeasurement::getPSFArea(local.data(), width);
            if (row[lc::iPSF] != width) return false;
        }
        return row[lc::istar] == (mode == "external" ? 0 : stars) && row[lc::iPSF] > 0;
    };
    if (mode == "external") return measure(false, 0, 0, 0);
    return measure(true, 0.5f, 0.25f, 2.0f)
        && measure(false, 0, 0, 0)
        && measure(true, 0, 0, -99999.0f);
}
}  // namespace

// ==========================================
// Function: Check the fixed, local, hybrid or hierarchical PSF branch
// Method: Initialize the process-wide runtime once and isolate every fixture.
// ==========================================
int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "hybrid";
    std::string root = (fs::temp_directory_path() / "fq-shear-XXXXXX").string();
    if (!mkdtemp(root.data())) return 1;
    auto config = makeDefaultRuntimeConfig();
    config.lensing.chipnx = config.lensing.chipny = side;
    config.lensing.nmax_chip = 1;
    config.lensing.psf_type = mode == "hybrid" ? 2 : 1;
    config.lensing.psf_ms = mode == "pca";
    config.lensing.ext_psf = mode == "external";
    config.lensing.psf_path = root;
    std::string error;
    const bool ok = RuntimeConfigStore::initialize(std::move(config), error)
                 && verifyWindows() && exercise(root, mode);
    fs::remove_all(root);
    std::cout << "Stage 7 " << mode << (ok ? " passed" : " failed ") << error << "\n";
    return ok ? 0 : 1;
}
