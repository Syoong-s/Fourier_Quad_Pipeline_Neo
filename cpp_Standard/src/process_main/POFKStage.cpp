#include "process_main/POFKStage.hpp"

#include "RuntimeConfig.hpp"
#include "general/OutputLayout.hpp"
#include "process_main/MPIFailure.hpp"
#include "process_main/POFKInference.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/UniversalUtils.hpp"

#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

extern char** environ;

namespace POFKStage {
namespace {
namespace fs = std::filesystem;

// These quality bits prevent total-flux inference.
constexpr int invalidSource = 4;
constexpr int unavailableCalibration = 32, measurementFailure = 64;
constexpr int fatalFlags = invalidSource | unavailableCalibration | measurementFailure;

// ==========================================
// Class: Own temporary files for one attempt at measuring a CCD.
// Method: Use a private sibling directory to allow atomic catalogue publication.
// ==========================================
class ChipScratch {
public:
    // ==========================================
    // Function: Isolate each detector in a batch
    // Method: Create a unique scratch directory next to its destination catalogue.
    // ==========================================
    explicit ChipScratch(const fs::path& output) : catalogue(output) {
        auto pattern = (output.parent_path() / ("." + output.filename().string() + ".XXXXXX")).string();
        if (!mkdtemp(pattern.data())) throw std::runtime_error("create POFK scratch: " + std::string(std::strerror(errno)));
        directory = pattern;
    }
    ~ChipScratch() {
        std::error_code ignored;
        fs::remove_all(directory, ignored);
    }
    ChipScratch(const ChipScratch&) = delete;
    ChipScratch& operator=(const ChipScratch&) = delete;
    fs::path directory;
    const fs::path catalogue;
};

// ==========================================
// Function: Resolve an optional stage runtime setting.
// Method: Use the process environment when the variable contains a value.
// ==========================================
std::string environmentOr(const char* name, const std::string& fallback) {
    const char* value = std::getenv(name);
    return value && *value ? value : fallback;
}

// ==========================================
// Function: Run the CCD pixel measurement and check its exit status.
// Method: Pass paths as argv entries, wait for the child, and report failures.
// ==========================================
void runWorker(std::vector<std::string>& arguments) {
    std::vector<char*> argv;
    for (auto& argument : arguments) argv.push_back(argument.data());
    argv.push_back(nullptr);
    pid_t child;
    const int error = posix_spawnp(&child, argv.front(), nullptr, nullptr, argv.data(), environ);
    if (error) throw std::runtime_error("launch " + arguments.front() + ": " + std::strerror(error));
    int status = 0;
    while (waitpid(child, &status, 0) == -1) {
        if (errno != EINTR) throw std::runtime_error("wait for POFK pixel worker: " + std::string(std::strerror(errno)));
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        const auto reason = WIFEXITED(status) ? "exit " + std::to_string(WEXITSTATUS(status))
                                               : "signal " + std::to_string(WTERMSIG(status));
        throw std::runtime_error("POFK pixel worker failed (" + reason + ")");
    }
}

// ==========================================
// Function: Write a measured catalogue field or its missing-value marker.
// Method: Preserve finite signed values and spell the sentinel exactly at any stream precision.
// ==========================================
void writeMeasurement(std::ostream& catalogue, double value) {
    catalogue << ' ';
    if (std::isfinite(value)) catalogue << value;
    else catalogue << "-99999.9";
}

// ==========================================
// Function: Infer total flux and publish a complete calibrated catalogue.
// Method: Scale by sky RMS for inference, restore all four outputs together,
//         and rename the temporary catalogue only after a successful close.
// ==========================================
void writeCatalogue(const fs::path& packets, const fs::path& temporary, const fs::path& output) {
    std::ifstream source(packets);
    if (!source) throw std::runtime_error("missing worker output " + packets.string());
    std::ofstream catalogue(temporary);
    catalogue.exceptions(std::ios::failbit | std::ios::badbit);
    catalogue << "# flags y1 y2 y3 y4 y5 y6";
    for (int i = 1; i <= 6; ++i) for (int j = 1; j <= i; ++j) catalogue << " C" << i << j;
    catalogue << " flux error lo68 hi68 mag\n" << std::setprecision(17);
    std::string line;
    std::size_t row = 0, measured = 0, positive = 0;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    while (std::getline(source, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            catalogue << line << '\n';
            continue;
        }
        ++row;
        std::size_t offset;
        int flags = std::stoi(line, &offset);
        // Unit, six flux readings, then the 21 lower-triangular covariance entries.
        std::array<double, 28> packet;
        const char* cursor = line.c_str() + offset;
        for (double& value : packet) {
            char* end;
            value = std::strtod(cursor, &end);
            if (end == cursor) throw std::runtime_error("read POFK measurement: " + packets.string());
            cursor = end;
        }
        std::array<double, 5> result{nan, nan, nan, nan, nan};
        if (!(flags & fatalFlags)) {
            const double unit = packet[0];
            if (std::isfinite(unit) && unit > 0) {
                std::array<double, 6> y;
                std::array<double, 21> cov;
                for (std::size_t i = 0; i < y.size(); ++i) y[i] = packet[1+i] / unit;
                for (std::size_t i = 0; i < cov.size(); ++i) cov[i] = packet[7+i] / (unit*unit);
                const auto estimate = pofk::infer(y, cov);
                if (estimate.valid) {
                    result = {unit*estimate.flux, unit*estimate.error, unit*estimate.lo68, unit*estimate.hi68, nan};
                    if (!std::all_of(result.begin(), result.begin()+4, [](double v){return std::isfinite(v);})) result.fill(nan);
                }
            }
            if (std::isfinite(result[0])) {
                ++measured;
                if (result[0] > 0) {
                    result[4] = 22.5 - 2.5*std::log10(result[0]);
                    ++positive;
                }
            } else {
                flags |= measurementFailure;
            }
        }
        catalogue << flags;
        for (std::size_t i = 1; i < packet.size(); ++i) writeMeasurement(catalogue, packet[i]);
        for (double value : result) writeMeasurement(catalogue, value);
        catalogue << '\n';
    }
    if (source.bad()) throw std::runtime_error("read failed: " + packets.string());
    catalogue.close();
    fs::rename(temporary, output);
    std::cout << "POFK " << output << " rows=" << row << " signed=" << measured << " positive=" << positive << '\n';
}

// ==========================================
// Function: Measure a bounded set of detectors with one interpreter startup
// Method: Keep per-chip scratch files and catalog publication independent.
//         External worker overrides retain the original single-chip interface.
// ==========================================
void measureChips(const std::vector<std::string>& images, const std::string& root) {
    if (images.empty()) return;
    const std::string overridePath = environmentOr("FQ_POFK_WORKER", "");
    const auto worker = overridePath.empty()
        ? fs::read_symlink("/proc/self/exe").parent_path() / "src/process_main/pofk/worker.py"
        : fs::path(overridePath);
    if (!fs::is_regular_file(worker)) throw std::runtime_error("missing POFK pixel worker " + worker.string());

    const std::size_t batch = overridePath.empty() ? 16 : 1;
    for (std::size_t start = 0; start < images.size(); start += batch) {
        std::deque<ChipScratch> chips;
        std::vector<std::string> arguments{environmentOr("FQ_POFK_PYTHON", "python3"), "-B", worker.string()};
        for (std::size_t i = start; i < std::min(images.size(), start + batch); ++i) {
            const auto prefix = UniversalUtils::getPrefix(images[i]);
            const auto path = [&](const char* product, const char* suffix) {
                return OutputLayout::chipPath(root, product, prefix, suffix);
            };
            chips.emplace_back(path(OutputLayout::PHOTOMETRY_CATALOGUE_DIRECTORY, "_photometry.cat"));
            const auto stamps = path(OutputLayout::PHOTOMETRY_STAMP_DIRECTORY, "_photometry.fits");
            const auto info = path("stamps/dat_SrcInfo", "_source_info.dat");
            const auto psf = path(OutputLayout::REAL_PSF_DIRECTORY, "_PSF_real_cubic.dat");
            const auto packets = (chips.back().directory / "measurements").string();
            if (i == start) {
                arguments.insert(arguments.end(), {
                    "--stamps", stamps, "--source-info", info, "--psf", psf,
                    "--mask-radius", std::to_string(RuntimeConfigStore::get().lensing.pofk_mask_radius),
                    "--output", packets});
            } else {
                arguments.insert(arguments.end(), {"--next-chip", stamps, info, psf, packets});
            }
        }
        runWorker(arguments);
        for (const auto& chip : chips) {
            writeCatalogue(chip.directory / "measurements", chip.directory / "catalogue", chip.catalogue);
        }
    }
}
}  // namespace

// ==========================================
// Function: Run Stage 8 for a single MPI-assigned exposure.
// Method: Read its native chip list and propagate fatal errors to every MPI rank.
// ==========================================
void processExposure(int exposure_index) {
    std::string location;
    try {
        location = ProcessMain::state.exposure_files.at(exposure_index-1);
        std::vector<std::string> images;
        std::string root;
        UniversalUtils::getImageList(location, images, root);
        measureChips(images, root);
    } catch (const std::exception& e) {
        MPIFailure::abortWorld("Stage 8 POFK", location + ": " + e.what());
    }
}
}  // namespace POFKStage
