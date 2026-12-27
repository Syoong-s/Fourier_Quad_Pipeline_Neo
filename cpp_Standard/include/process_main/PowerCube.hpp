#pragma once

#include "LensingConfig.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/ImageProcessing.hpp"
#include "process_main/MPIFailure.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace PowerCube {

// ==========================================
// Type: Select the power correction for a matched stamp pair
// Method: Apply the final stellar normalization only for candidate stars.
// ==========================================
enum class Kind { Stars, Sources };

// ==========================================
// Function: Transform matched image and noise cubes in catalog order
// Method: Limit all pixel arrays to one FFT batch. Let Stage 6 inspect the
//         uncorrected center and keep zero planes for its rejected rows.
//         Stage 4 alone applies the final star normalization.
// ==========================================
template<Kind kind, class Inspect>
void transform(const std::string& sourcePath, const std::string& noisePath,
               const std::string& outputPath, int ns, int total, int smooth,
               const ImageProcessing::HoleSmoothingWeights& weights, Inspect inspect) {
    FitsIO::StampCubeReader images, noise;
    FitsIO::StampCubeShape shape;
    if (!images.open(sourcePath, shape) || !shape.matches(ns, ns, total)) {
        MPIFailure::abortWorld("read source cube with expected shape", sourcePath);
    }
    if (!noise.open(noisePath, shape) || !shape.matches(ns, ns, total)) {
        MPIFailure::abortWorld("read noise cube with expected shape", noisePath);
    }
    FitsIO::StampCubeWriter output(outputPath, ns, ns, total);
    const std::size_t plane = static_cast<std::size_t>(ns) * ns;
    std::vector<float> imageBatch, noiseBatch, powers, noisePowers;
    std::vector<float> raw(plane), noisePower(plane);
    std::vector<double> centers;
    for (int first = 0; first < total;) {
        const int count = std::min(ImageProcessing::power_fft_batch_size, total - first);
        if (!images.read(first, count, imageBatch)) {
            MPIFailure::abortWorld("read source stamp batch", sourcePath);
        }
        if (!noise.read(first, count, noiseBatch)) {
            MPIFailure::abortWorld("read noise stamp batch", noisePath);
        }
        ImageProcessing::getPowerBatch(ns, ns, imageBatch, 0, count, powers,
                                       kind == Kind::Sources ? &centers : nullptr);
        const float* prepared = noiseBatch.data();
        if constexpr (LensingConfig::NstampType != 3) {
            ImageProcessing::getPowerBatch(ns, ns, noiseBatch, 0, count, noisePowers);
            prepared = noisePowers.data();
        }
        for (int k = 0; k < count; ++k) {
            const std::size_t offset = k * plane;
            float* current = powers.data() + offset;
            std::copy_n(current, plane, raw.data());
            if constexpr (kind == Kind::Sources) {
                if (!inspect(first + k, raw, centers[k])) {
                    std::fill_n(current, plane, 0.0f);
                    continue;
                }
            }
            std::copy_n(prepared + offset, plane, noisePower.data());
            if (!std::all_of(noisePower.begin(), noisePower.end(),
                             [](float v) { return std::isfinite(v); })) {
                MPIFailure::abortWorld("prepare noise power", noisePath);
            }
            if (!ImageProcessing::correctPower(ns, raw, noisePower, smooth, raw, &weights)) {
                MPIFailure::abortWorld("build corrected power", sourcePath);
            }
            if constexpr (kind == Kind::Stars) {
                ImageProcessing::regularizePower(ns, ns, raw, smooth);
            }
            std::copy_n(raw.data(), plane, current);
        }
        output.append(powers);
        first += count;
    }
    if (!images.close()) MPIFailure::abortWorld("close source cube", sourcePath);
    if (!noise.close()) MPIFailure::abortWorld("close noise cube", noisePath);
    output.finish(total);
}

}  // namespace PowerCube
