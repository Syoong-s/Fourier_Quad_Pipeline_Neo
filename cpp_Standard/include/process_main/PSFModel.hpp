#ifndef PSF_MODEL_HPP
#define PSF_MODEL_HPP

#include <string>
#include <vector>
#include <array>
#include "LensingConfig.hpp"
#include "process_main/LinearSolve.hpp"

namespace PSFModel {
    namespace Internal {
        // ==========================================
        // Function: Fit a polynomial and a constant to a common set of stars
        // Method: Use one optional positive weight per star and return the
        //         leverage of that same design for analytic deletion tests.
        // ==========================================
        LinearSolve::SolveStatus fitPSFCoefficients(
            int nsam, const std::vector<float>& image,
            const std::vector<std::array<double, 2>>& posi,
            int ns, int npp, int nx, int ny, bool normalize_positions,
            std::vector<double>& coefficients, LinearSolve::SolveDiagnostics* diagnostics,
            std::vector<double>* leverage, const std::vector<double>& weights = {});
    }

    struct PcaCacheState {
        // Physical CCDNUM minus one maps to a compact model slot, or -1
        // when the detector uses the local polynomial alone.
        std::vector<int> detector_slots;
        std::vector<double> components;
        std::vector<double> mean_psf;
        std::vector<float> poly_coefs;
        bool data_loaded = false;

        // ==========================================
        // Function: Release the loaded PCA model cache
        // Method: Clear every aligned array and reset the load marker together.
        // ==========================================
        void clear() {
            std::vector<int>().swap(detector_slots);
            std::vector<double>().swap(components);
            std::vector<double>().swap(mean_psf);
            std::vector<float>().swap(poly_coefs);
            data_loaded = false;
        }
    };

    extern PcaCacheState pca_cache;

    // Load and broadcast PSF PCA components
    void initAndLoadAllPSF(const std::string& dirOutput);
    void freePSFMemory();

    // Stage 5 main entry
    void procPSF(int iexpo);

    // Coordinate scaling helpers (used by both PSFModel and PSFRecons)
    void PSF_rescale(std::vector<float>& resi, float refactor);
    void PSF_unscale(std::vector<float>& model_in, float scale_factor);

    LinearSolve::SolveStatus itpNormPSF(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, int nx, int ny, std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics = nullptr,
        std::vector<double>* leverage = nullptr);
    void getPSFModel(int ns, int npp, const std::vector<double>& PSF_coe, double xx, double yy, std::vector<float>& modelp, std::vector<float>& model0);
    void getPSFModelVeryLocal(const std::vector<float>& psfmap, double x,
                              double y, std::vector<float>& model,
                              double& dmax, int stride);
    void getPowerAll(int nx, int ny, const std::vector<float>& power, std::array<double, 2>& e, double& size, float thresh_ratio);

    // ==========================================
    // Function: Share the existing detector exclusions between PCA passes
    // Method: Use physical CCD identifiers consistently on writer and reader.
    // ==========================================
    inline bool skipPcaDetector(int ccd) {
        return ccd == 2 || ccd == 61;
    }

    // ==========================================
    // Function: Identify the spatial block in a PCA coefficient file
    // Method: Preserve single-digit suffixes and delimit longer block indices.
    // ==========================================
    inline std::string pcaBlockSuffix(int bx, int by) {
        return std::to_string(bx) + (LensingConfig::nblocks > 9 ? "_" : "") + std::to_string(by);
    }

    // ==========================================
    // Function: Address a component in the flat PCA cache
    // Method: Promote the first index before multiplying the runtime extents.
    // ==========================================
    inline size_t getCompIndex(int ccd_idx, int k_idx, int j_idx) {
        return (static_cast<size_t>(ccd_idx) * LensingConfig::nsns + k_idx) * LensingConfig::n_pcs + j_idx;
    }

    // ==========================================
    // Function: Address a mean image pixel in the flat PCA cache
    // Method: Use one complete stamp per physical detector.
    // ==========================================
    inline size_t getMeanIndex(int ccd_idx, int k_idx) {
        return static_cast<size_t>(ccd_idx) * LensingConfig::nsns + k_idx;
    }

    // ==========================================
    // Function: Address a spatial coefficient in the flat PCA cache
    // Method: Match the configured block grid and the mode-major disk order.
    // ==========================================
    inline size_t getPolyIndex(int ccd_idx, int bx_idx, int by_idx, int u_idx, int j_idx) {
        constexpr size_t side = LensingConfig::nblocks;
        const auto block = (static_cast<size_t>(ccd_idx) * side + bx_idx) * side + by_idx;
        return (block * LensingConfig::n_pcs + u_idx) * LensingConfig::npp6th + j_idx;
    }
}

#endif // PSF_MODEL_HPP
