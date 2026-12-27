#include "process_main/FourierTransformSt1.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/MPIFailure.hpp"
#include "general/OutputLayout.hpp"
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
#include <algorithm>
#include <cmath>


namespace FourierTransformSt1 {

    static void chipProcessFourierTSt1(
        const std::string& imageFile, const std::string& dirOutput,
        const ImageProcessing::HoleSmoothingWeights& smoothing_weights);

    // ==========================================
    // Function: Run the Stage-4 star FFT for one exposure
    // Method: Prepare smoothing weights and indices once per exposure and share them
    //         across its serial chip processing.
    // ==========================================
    void procFourierTSt1(int iexpo) {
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
            chipProcessFourierTSt1(image_file, dir_output, smoothing_weights);
        }
    }

    // ==========================================
    // Function: Transform one chip's star-candidate stamps to Fourier power
    // Method: Gate on the Stage-1 norm, require the Stage-3 candidate catalog and
    //         header, batch real FFTs, then correct and regularize each star power.
    // ==========================================
    static void chipProcessFourierTSt1(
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
                "check Stage 1 norm before star FFT",
                Universalblock::normErrorDetail(
                    normStatus, imageFile, dirOutput));
        }

        if (lensing.ext_psf == 1) {
            return;
        }

        std::string raw_prefix = UniversalUtils::getPrefix(imageFile);
        // PREFIX inlined: per-type stamps/ subdirs (reorganized layout)

        int nsource = 0;
        std::string filename = OutputLayout::chipPath(
            dirOutput, "stamps/dat_StarCanInfo", raw_prefix, "_star_can_info.dat");

        std::ifstream fin(filename);
        if (!fin.is_open()) {
            MPIFailure::abortWorld("read star-candidate info", filename);
        }

        std::string header;
        if (!std::getline(fin, header)) {
            MPIFailure::abortWorld("read star-candidate header", filename);
        }

        double val1, val2, val3, val4;
        while (fin >> val1 >> val2 >> val3 >> val4) {
            nsource++;
        }
        fin.close();

        if (nsource > 0) {
            PowerCube::transform<PowerCube::Kind::Stars>(
                OutputLayout::chipPath(dirOutput, "stamps/fits_StarCan", raw_prefix, "_star_can.fits"),
                OutputLayout::chipPath(dirOutput, "stamps/fits_StarCanN", raw_prefix, "_star_can_noise.fits"),
                OutputLayout::chipPath(dirOutput, "stamps/fits_StarCanP", raw_prefix, "_star_can_power.fits"),
                LensingConfig::ns, nsource, lensing.star_smooth, smoothing_weights, nullptr);
        }
    }
    // ==========================================
    // Function: Preserve standalone chip-level star FFT processing
    // Method: Own weights and indices for this call and delegate to the chip worker.
    // ==========================================
    void chipProcessFourierTSt1(const std::string& imageFile,
                                const std::string& dirOutput) {
        const ImageProcessing::HoleSmoothingWeights smoothing_weights(
            LensingConfig::ns, LensingConfig::ns);
        chipProcessFourierTSt1(imageFile, dirOutput, smoothing_weights);
    }
}
