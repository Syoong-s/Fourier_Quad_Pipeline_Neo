#ifndef SOURCE_EXTRACTOR_HPP
#define SOURCE_EXTRACTOR_HPP

#include <string>
#include <vector>
#include "LensingConfig.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/ImageProcessing.hpp"
#include "process_main/LocalBlankNoise.hpp"

namespace SourceExtractor {
    void procSource(int iexpo);
    void chipProcessSource(const std::string& imageFile, const std::string& dirOutput);

    // Reconstruct the full CCD sigma map from the serialized per-amplifier planes.
    bool buildSigmaMap(int nx, int ny, int ccdSplit, const std::vector<double>& coefficients,
                       std::vector<float>& sigmap);
    
    void deBlending(const std::vector<std::string>& sortFile, int sortNum, int nx, int ny, std::vector<int>& weight,
                    const double cRPIX[2], const double cD[2][2], const double cRVAL[2],
                    const double PU[2][LensingConfig::npd], int& procError);
                    
    void fillPatch(int nx, int ny, std::vector<int>& map, int ix, int iy, int old_v, int new_v);
    
    // Blind detection and its catalogue use the same significance.
    // The Stage 1 image and the original per-amplifier planes stay unchanged.
    void getExpoCatalog(const std::string& dirOutput, const std::string& prefix, int nx, int ny,
                        int ccdSplit, int detectionSigmaType, StampNoise& sigmap,
                        std::vector<int>& weight, const std::vector<float>& normap, int& ierror);
                        
    void genSourceCatalog(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                          std::vector<int>& weight, const StampNoise& sigmap,
                          int& ngal, int& procError);
                          
    // Smooth only the local residual used for external position checks.
    double projectedCheckSigma(double plane, double factor, double tau);

    void genSourceExtCatalog(const std::string& dirOutput, const std::vector<std::string>& sortFile, int sortNum, const std::string& prefix,
                             int nx, int ny, const std::vector<float>& array, std::vector<int>& weight,
                             const StampNoise& sigmap, const double cRPIX[2], const double cD[2][2],
                             const double cRVAL[2], const double PU[2][LensingConfig::npd], int& ngal, int& procError);
                             
    // Type 2 returns the local target sigma for decorating both stamps, or zero on failure.
    double findNoise(
        std::vector<float>& stamps,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const StampNoise& sigmap,
        double xp, double yp, double sourceSig);

    void findNoiseF77(
        int& flag, std::vector<float>& stamps,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, double xp, double yp,
        double sourceSig, int& imax, int& jmax);

    // Blind peak coordinates must remain on their original island after
    // the local sky correction. Forced coordinates can be subpixel offsets.
    void checkSource(
        int& flag, std::vector<float>& stamps,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, double xp, double yp, double sig,
        int& imax, int& jmax, double& peak,
        double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor = {}, double fillSigma = 0.);

    // ==========================================
    // Structure: Keep source thresholds separate from noise construction
    // Method: Pass both widths through the dispatch to avoid a second
    //         correction of the blank or a change to the covariance gate.
    // ==========================================
    struct SourceSigma {
        double detection;
        double plane;
    };

    void BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const StampNoise& sigmap,
        double xp, double yp, SourceSigma sigma, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor = {});

    void F77BlankSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noiseStamp,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, double xp, double yp, SourceSigma sigma,
        int& imax, int& jmax, double& peak, double& half_light_flux,
        int& half_light_area);

    void CovarSrcStamp(
        int& flag, std::vector<float>& sourceStamp, std::vector<float>& noisePower,
        int nx, int ny, const std::vector<float>& array, const std::vector<int>& weight,
        double xp, double yp, SourceSigma sigma, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor = {});

    // sig is the effective catalogue/detection width in science units.
    void extractSourceAndNoise(
        int& flag, std::vector<float>& sourceProduct, std::vector<float>& noiseProduct,
        int nx, int ny, const std::vector<float>& array,
        const std::vector<int>& weight, const StampNoise& sigmap,
        double xp, double yp, double sig, int& imax, int& jmax,
        double& peak, double& half_light_flux, int& half_light_area,
        ImageProcessing::SourceAnchor anchor = {});
                     
    void genStarCandidate(const std::string& dirOutput, const std::string& prefix, int& nstar, int& procError);
    
    void genStarCandidateDirect(const std::string& dirOutput, const std::string& prefix, int nx, int ny, const std::vector<float>& array,
                                const std::vector<int>& weight,
                                const StampNoise& sigmap,
                                int& nstar, int& procError);

    void generateGalCatFileName(const double cRVAL[2], std::string& filename,
                                std::vector<std::string>& sortfile, int& sortnum);
}

#endif // SOURCE_EXTRACTOR_HPP
