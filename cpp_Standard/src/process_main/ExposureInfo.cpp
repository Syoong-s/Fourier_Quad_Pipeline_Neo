#include "process_main/ExposureInfo.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/OutputFile.hpp"
#include "process_main/MPIFailure.hpp"
#include "LensingConfig.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Astrometry.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <iomanip>


namespace ExposureInfo {

State state;

// ==========================================
// Function: Aggregate exposure-level chip diagnostics
// Method: Treat the StarInfo first column as physical CCDNUM and resolve matching keyed
//         astrometry rows independent of either file's order.
// ==========================================
void getExpoInfo(const std::vector<std::string>& imageFiles, int nchip, const std::string& dirOutput, float para[6]) {
    std::string prefix_expo = UniversalUtils::getPrefixExpo(imageFiles[0]);
    std::string fstar = dirOutput + "/stamps/dat_StarInfo/" + prefix_expo + "_star_info_expo.dat";
    std::string fastro = dirOutput + "/astrometry/Head/" + prefix_expo + ".head";
    std::string fexpo = dirOutput + "/stamps/dat_ExpoInfo/" + prefix_expo + "_expo_info.dat";

    MainIO::OutputFile fout10(fexpo);
    fout10 << "# ccdnum nstar FWHM e1 e2 chi_d cRPIX_1 cRPIX_2 cD_11 cD_12 cD_21 cD_22\n";

    std::ifstream fin20(fstar);
    if (!fin20.is_open()) {
        MPIFailure::abortWorld("read exposure star info", fstar);
    }
    
    std::string header;
    std::getline(fin20, header); // skip header line

    int nvalid = 0;
    float FWHM_AVE = 0.0f;
    float chi_d_AVE = 0.0f;
    float nstar_AVE = 0.0f;
    double cRVAL1 = 0.0;
    double cRVAL2 = 0.0;

    for (int ichip = 0; ichip < nchip; ++ichip) {
        int ccdnum = 0;
        int nstar = 0;
        float FWHM = 0.0f, e1 = 0.0f, e2 = 0.0f, chi_d = 0.0f;
        
        if (!(fin20 >> ccdnum >> nstar >> FWHM >> e1 >> e2 >> chi_d)
            || ccdnum <= 0) {
            MPIFailure::abortWorld(
                "parse exposure star info",
                fstar + " row=" + std::to_string(ichip + 1));
        }

        if (nstar == 0) {
            fout10 << ccdnum << " 0 -99.0 -99.0 -99.0 -99.0 -99.0 -99.0 -99.0 -99.0 -99.0 -99.0\n";
            continue;
        }

        nvalid++;
        FWHM_AVE += FWHM;
        chi_d_AVE += chi_d;
        nstar_AVE += static_cast<float>(nstar);

        double cRPIX[2] = {0.0, 0.0};
        double cD[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
        double cRVAL[2] = {0.0, 0.0};
        double PU[2][LensingConfig::npd] = {{0.0}, {0.0}};
        if (Astrometry::readAstrometryPara(fastro, ccdnum, cRPIX, cD, cRVAL, PU,
                                           LensingConfig::npd) != Astrometry::HeaderStatus::Valid) {
            MPIFailure::abortWorld(
                "read exposure astrometry",
                fastro + " ccdnum=" + std::to_string(ccdnum));
        }
        
        cRVAL1 = cRVAL[0];
        cRVAL2 = cRVAL[1];

        fout10 << std::setprecision(10)
               << ccdnum << " " << nstar << " " << FWHM << " " << e1 << " " << e2 << " " << chi_d << " "
               << std::setprecision(17)
               << cRPIX[0] << " " << cRPIX[1] << " "
               << cD[0][0] << " " << cD[0][1] << " "
               << cD[1][0] << " " << cD[1][1] << "\n";
    }
    fin20.close();
    fout10.close();

    if (nvalid > 0) {
        FWHM_AVE /= nvalid;
        chi_d_AVE /= nvalid;
        nstar_AVE /= nvalid;
    }

    para[0] = static_cast<float>(nvalid);
    para[1] = FWHM_AVE;
    para[2] = chi_d_AVE;
    para[3] = nstar_AVE;
    para[4] = static_cast<float>(cRVAL1);
    para[5] = static_cast<float>(cRVAL2);
}

// ==========================================
// Function: Compute and store Stage-9 diagnostics for one exposure
// Method: Aggregate the assigned exposure and grow only to the current
//         exposure's six-value slot when the orchestrator buffer is absent.
// ==========================================
void procInfo(int iexpo) {
    if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
        std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
        return;
    }
    std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
    std::vector<std::string> image_files;
    std::string dir_output;
    UniversalUtils::getImageList(expo_file_path, image_files, dir_output);

    float para[6] = {0.0f};
    getExpoInfo(image_files, image_files.size(), dir_output, para);

    const std::size_t required_parameter_count =
        static_cast<std::size_t>(iexpo) * 6;
    if (state.parameters.size() < required_parameter_count) {
        state.parameters.resize(required_parameter_count, 0.0f);
    }

    for (int i = 0; i < 6; ++i) {
        // F77: expo_para(i,iexpo)=para(i)
        // Memory index: (iexpo - 1) * 6 + i
        state.parameters[(iexpo - 1) * 6 + i] = para[i];
    }
}

} // namespace ExposureInfo
