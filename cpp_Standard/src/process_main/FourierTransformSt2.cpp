#include "process_main/FourierTransformSt2.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/MPIFailure.hpp"
#include "process_main/OutputFile.hpp"
#include "general/OutputLayout.hpp"
#include "general/NumericRow.hpp"
#include <array>
#include <limits>
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Universalblock.hpp"
#include "process_main/PowerCube.hpp"
#include "process_main/ImageProcessing.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <utility>


namespace FourierTransformSt2 {

// ==========================================
// Function: Transform one chip's source stamps into Fourier-space products
// Method: Gate on the Stage-1 norm, require the Stage-3 catalog and header, keep
//         batched real FFTs, central smooth-2 SNR, and checked output writers.
// ==========================================
static void chipProcessFourierTSt2(
    const std::string& imageFile, const std::string& dirOutput,
    const ImageProcessing::HoleSmoothingWeights& smoothing_weights) {
    const LensingRuntimeConfig& lensing =
        RuntimeConfigStore::get().lensing;
    const Universalblock::NormStatus normStatus =
        Universalblock::checkNorm(imageFile, dirOutput);
    if (normStatus == Universalblock::NormStatus::Invalid) {
        return;
    }
    if (normStatus != Universalblock::NormStatus::Valid) {
        MPIFailure::abortWorld(
            "check Stage 1 norm before galaxy FFT",
            Universalblock::normErrorDetail(normStatus, imageFile, dirOutput));
    }

    int ns = LensingConfig::ns;

    std::string raw_prefix = UniversalUtils::getPrefix(imageFile);
    // PREFIX inlined: per-type stamps/ subdirs (reorganized layout)

    int nsource = 0;
    std::string info_filename = OutputLayout::chipPath(
        dirOutput, "stamps/dat_SrcInfo", raw_prefix, "_source_info.dat");
    std::vector<std::array<float, LensingConfig::src_npara>> source_para;
    std::vector<bool> bad_source_para;

    std::ifstream fin(info_filename);
    if (!fin.is_open()) {
        MPIFailure::abortWorld(
            "read source info for galaxy FFT", info_filename);
    }

    std::string header;
    if (!std::getline(fin, header)) {
        MPIFailure::abortWorld(
            "read source-info header for galaxy FFT", info_filename);
    }

    std::string line;
    constexpr int columns = LensingConfig::iflag + 1;
    std::vector<float> values;
    while (std::getline(fin, line)) {
        if (line.empty()) continue;
        auto& row = source_para.emplace_back();
        bool bad_source = false;
        if (NumericRow::tryDecimal(line, columns, values)) {
            std::copy(values.begin(), values.end(), row.begin());
        } else {
            // Replay accepts the two additional Stage 6 fields and preserves
            // the established handling of non-finite source metadata.
            std::istringstream fallback(line);
            std::string token;
            for (int i = 0; i < columns; ++i) {
                if (!(fallback >> token)) {
                    MPIFailure::abortWorld("parse Stage-3 source-info row", info_filename);
                }
                char* end = nullptr;
                row[i] = std::strtof(token.c_str(), &end);
                if (end != token.c_str() + token.size()) {
                    MPIFailure::abortWorld("parse Stage-3 source-info token", info_filename);
                }
                bad_source = bad_source || !std::isfinite(row[i]);
            }
            if (bad_source) row.fill(-99999.0f);
        }
        bad_source_para.push_back(bad_source);
    }
    if (fin.bad() || source_para.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        MPIFailure::abortWorld("read Stage 3 source table", info_filename);
    }
    fin.close();

    nsource = static_cast<int>(source_para.size());
    if (nsource == 0) {
        // Write header and return
        MainIO::OutputFile fout(info_filename);
        fout << "ig xp yp sigma peak imax jmax half_light_flux half_light_area flag flux2 SNR_F\n";
        fout.close();
        return;
    }

    PowerCube::transform<PowerCube::Kind::Sources>(
        OutputLayout::chipPath(dirOutput, "stamps/fits_Src", raw_prefix, "_source.fits"),
        OutputLayout::chipPath(dirOutput, "stamps/fits_Noise", raw_prefix, "_noise.fits"),
        OutputLayout::chipPath(dirOutput, "stamps/fits_SrcP", raw_prefix, "_source_p.fits"),
        ns, nsource, lensing.gal_smooth, smoothing_weights,
        [&](int i, const std::vector<float>& raw, double dc) {
            if (bad_source_para[i]) return false;
            const float center = ImageProcessing::logSmoothedPowerCenter(
                ns, ns, raw, &smoothing_weights);
            const float pc = static_cast<float>(dc);
            source_para[i][10] = std::sqrt(std::max(pc, center));
            source_para[i][11] = source_para[i][10] / source_para[i][3] * ns;
            for (int j = 0; j <= LensingConfig::iSNR_F; ++j) {
                if (!std::isfinite(source_para[i][j])) {
                    std::fill(source_para[i].begin(), source_para[i].end(), -99999.0f);
                    return false;
                }
            }
            return true;
        });

    MainIO::OutputFile fout(info_filename);
    fout << "ig xp yp sigma peak imax jmax half_light_flux half_light_area flag flux2 SNR_F\n";
    for (int i = 0; i < nsource; ++i) {
        for (int j = 0; j <= LensingConfig::iSNR_F; ++j) {
            fout << source_para[i][j] << (j == LensingConfig::iSNR_F ? "" : " ");
        }
        fout << "\n";
    }
    fout.close();
}

// ==========================================
// Function: Preserve standalone chip-level galaxy FFT processing
// Method: Own weights and indices for this call and delegate to the chip worker.
// ==========================================
void chipProcessFourierTSt2(const std::string& imageFile, const std::string& dirOutput) {
    const ImageProcessing::HoleSmoothingWeights smoothing_weights(
        LensingConfig::ns, LensingConfig::ns);
    chipProcessFourierTSt2(imageFile, dirOutput, smoothing_weights);
}

// ==========================================
// Function: Run the Stage-6 galaxy FFT for one exposure
// Method: Prepare smoothing weights and indices once per exposure and share them
//         across its serial chip processing.
// ==========================================
void procFourierTSt2(int iexpo) {
    if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
        std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
        return;
    }
    const ImageProcessing::HoleSmoothingWeights smoothing_weights(
        LensingConfig::ns, LensingConfig::ns);
    std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
    std::vector<std::string> image_files;
    std::string dir_output;
    UniversalUtils::getImageList(expo_file_path, image_files, dir_output);

    for (const auto& image_file : image_files) {
        chipProcessFourierTSt2(image_file, dir_output, smoothing_weights);
    }
}

} // namespace FourierTransformSt2
