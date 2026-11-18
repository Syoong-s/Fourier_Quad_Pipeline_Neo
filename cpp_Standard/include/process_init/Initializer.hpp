#ifndef FQ_INIT_INITIALIZER_HPP
#define FQ_INIT_INITIALIZER_HPP

#include "InitConfig.hpp"
#include "process_init/FitsExtractor.hpp"

#include <filesystem>
#include <string>

namespace fqinit {

struct Config {
    std::filesystem::path science_root;
    std::filesystem::path dq_root;
    std::filesystem::path output_root;
    std::string target;
    std::string filename_match;
    ExistingPolicy existing_policy = ExistingPolicy::Fail;
    int f77_max_path = InitConfig::F77_MAX_PATH;
    int max_chip = 62;
    int decom_type = InitConfig::DecomType;
    int init_dq = InitConfig::Init_Dq;
    InitConfig::ExtensionSelector science_ext = InitConfig::Science_Ext;
    InitConfig::ExtensionSelector dq_ext = InitConfig::Dq_Ext;
};

// ==========================================
// Function: Normalize and validate one initializer configuration
// Method: Resolve all paths and enforce the same required-field and target-name
//         contract for integrated workflow execution.
// ==========================================
void normalizeAndValidateConfig(Config& config);

// ==========================================
// Function: Build the pipeline input layout from the original FITS/FZ archives
// Method: Dispatch Science exposures from rank zero, then publish lists from
//         the reported results. Workers look up separate DQ archives locally.
// ==========================================
int runInitializer(const Config& config);

}  // namespace fqinit

#endif
