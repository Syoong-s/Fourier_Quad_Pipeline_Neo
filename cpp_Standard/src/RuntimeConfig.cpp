#include "RuntimeConfig.hpp"
#include "AstroCatConfig.hpp"
#include "ExtCatConfig.hpp"
#include "LensingConfig.hpp"
#include "ProcessConfig.hpp"
#include "process_init/FilenameMatcher.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {
struct StoreState { std::unique_ptr<const RuntimeConfig> config; };
StoreState store_state;
std::string trim(const std::string& value) {
    std::size_t first=0, last=value.size();
    while (first<last && std::isspace(static_cast<unsigned char>(value[first]))) ++first;
    while (last>first && std::isspace(static_cast<unsigned char>(value[last-1]))) --last;
    return value.substr(first,last-first);
}
std::string lowercase(std::string value) {
    std::transform(value.begin(),value.end(),value.begin(),
        [](unsigned char c){ return static_cast<char>(std::tolower(c)); });
    return value;
}
std::string stripInlineComment(const std::string& value) {
    char quote='\0'; bool escaped=false;
    for (std::size_t i=0;i<value.size();++i) {
        const char c=value[i];
        if (escaped) { escaped=false; continue; }
        if (c=='\\' && quote!='\0') { escaped=true; continue; }
        if (c=='\'' || c=='"') { if (!quote) quote=c; else if (quote==c) quote='\0'; continue; }
        if (!quote && (c=='#' || c==';')) return value.substr(0,i);
    }
    return value;
}
bool decodeString(const std::string& input,std::string& output,std::string& reason) {
    const std::string value=trim(stripInlineComment(input));
    if (value.empty()) { output.clear(); return true; }
    if (value.front()!='\'' && value.front()!='"') { output=value; return true; }
    if (value.size()<2 || value.back()!=value.front()) {
        reason="unterminated quoted string"; return false;
    }
    output.clear(); bool escaped=false; const char quote=value.front();
    for (std::size_t i=1;i+1<value.size();++i) {
        const char c=value[i];
        if (escaped) { if (c!=quote && c!='\\') output+='\\'; output+=c; escaped=false; }
        else if (c=='\\') escaped=true;
        else output+=c;
    }
    if (escaped) { reason="quoted string ends with an incomplete escape"; return false; }
    return true;
}
bool splitList(const std::string& input,std::vector<std::string>& items,std::string& reason) {
    const std::string value=trim(stripInlineComment(input));
    items.clear(); if (value.empty()) return true;
    char quote='\0'; bool escaped=false; std::size_t start=0;
    for (std::size_t i=0;i<=value.size();++i) {
        const bool end=i==value.size(); const char c=end?',':value[i];
        if (!end && escaped) { escaped=false; continue; }
        if (!end && c=='\\' && quote) { escaped=true; continue; }
        if (!end && (c=='\'' || c=='"')) { if (!quote) quote=c; else if (quote==c) quote='\0'; continue; }
        if (c==',' && !quote) {
            std::string decoded;
            if (!decodeString(value.substr(start,i-start),decoded,reason)) return false;
            if (decoded.empty()) { reason="list entries must not be empty"; return false; }
            items.push_back(std::move(decoded)); start=i+1;
        }
    }
    if (quote) { reason="unterminated quote in list"; return false; }
    return true;
}
bool parseBoolean(const std::string& input,bool& result) {
    std::string v,r; if (!decodeString(input,v,r)) return false; v=lowercase(v);
    if (v=="true" || v=="1" || v=="yes" || v=="on") { result=true; return true; }
    if (v=="false" || v=="0" || v=="no" || v=="off") { result=false; return true; }
    return false;
}
template<typename T> bool parseSignedInteger(const std::string& input,T& result,bool positive,bool nonnegative) {
    std::string v,r; if (!decodeString(input,v,r) || v.empty()) return false;
    std::size_t consumed=0; long long n;
    try { n=std::stoll(v,&consumed); } catch (const std::exception&) { return false; }
    if (consumed!=v.size() || (positive && n<=0) || (nonnegative && n<0)
        || n<static_cast<long long>(std::numeric_limits<T>::min())
        || n>static_cast<long long>(std::numeric_limits<T>::max())) return false;
    result=static_cast<T>(n); return true;
}
template<typename T> bool parseUnsignedInteger(const std::string& input,T& result,bool positive) {
    std::string v,r; if (!decodeString(input,v,r) || v.empty() || v.front()=='-') return false;
    std::size_t consumed=0; unsigned long long n;
    try { n=std::stoull(v,&consumed); } catch (const std::exception&) { return false; }
    if (consumed!=v.size() || (positive && !n)
        || n>static_cast<unsigned long long>(std::numeric_limits<T>::max())) return false;
    result=static_cast<T>(n); return true;
}
bool parseDouble(const std::string& input,double& result) {
    std::string v,r; if (!decodeString(input,v,r) || v.empty()) return false;
    std::size_t consumed=0;
    try { result=std::stod(v,&consumed); } catch (const std::exception&) { return false; }
    return consumed==v.size() && std::isfinite(result);
}
// ==========================================
// Function: Parse per-dataset basename selection expressions
// Method: Split entries outside quotes, preserve expression text, and validate
//         each complete expression before replacing the configured dataset list.
// ==========================================
bool parseDatasets(const std::string& input,std::vector<InitConfig::DatasetSpec>& datasets,std::string& reason) {
    const auto value = trim(stripInlineComment(input));
    if (value.empty()) {
        datasets.clear();
        return true;
    }
    std::vector<std::string> values;
    char quote = '\0';
    bool escaped = false;
    std::size_t start = 0;
    for (std::size_t index = 0; index < value.size(); ++index) {
        const char character = value[index];
        if (escaped) { escaped = false; continue; }
        if (character == '\\' && quote) { escaped = true; continue; }
        if (character == '\'' || character == '"') {
            if (!quote) quote = character;
            else if (quote == character) quote = '\0';
        }
        if (character == ',' && !quote) {
            values.push_back(trim(value.substr(start, index - start)));
            start = index + 1;
        }
    }
    values.push_back(trim(value.substr(start)));
    std::vector<InitConfig::DatasetSpec> parsed;
    for (const auto& v: values) {
        const auto i=v.find(':');
        if (i==std::string::npos || trim(v.substr(0,i)).empty()) {
            reason="dataset must use TARGET:EXPRESSION with a non-empty target"; return false;
        }
        InitConfig::DatasetSpec dataset{trim(v.substr(0,i)),trim(v.substr(i+1))};
        try {
            fqinit::FilenameMatcher matcher(dataset.filename_match);
        } catch (const std::invalid_argument& exception) {
            reason="dataset " + dataset.target + ": " + exception.what();
            return false;
        }
        parsed.push_back(std::move(dataset));
    }
    datasets=std::move(parsed); return true;
}
bool parseColumnList(const std::string& input,std::vector<std::size_t>& columns,std::string& reason) {
    std::vector<std::string> values;
    if (!splitList(input,values,reason) || values.empty()) {
        reason="expected one or more positive one-based indices"; return false;
    }
    std::vector<std::size_t> parsed;
    for (const auto& v: values) {
        std::size_t n=0;
        if (!parseUnsignedInteger(v,n,true)) { reason="expected positive one-based indices"; return false; }
        parsed.push_back(n);
    }
    columns=std::move(parsed); return true;
}
std::string formatConfigError(const std::string& source,const std::string& section,
    const std::string& key,const std::string& value,const std::string& reason) {
    return "file: "+source+"\n  section: "+(section.empty()?"<none>":section)
        +"\n  key: "+(key.empty()?"<none>":key)+"\n  value: "+value+"\n  reason: "+reason;
}
bool valueInSet(int value,std::initializer_list<int> values) {
    return std::find(values.begin(),values.end(),value)!=values.end();
}
// ==========================================
// Function: Parse one typed FITS extension selector
// Method: Preserve quoted names and decode unquoted integer extension numbers.
// ==========================================
bool parseExtensionSelector(const std::string& input,
                            InitConfig::ExtensionSelector& selector,
                            std::string& reason) {
    const std::string raw = trim(stripInlineComment(input));
    std::string value;
    if (!decodeString(input, value, reason)) return false;
    if (!raw.empty() && raw.find_first_not_of("+-0123456789") == std::string::npos) {
        int number = 0;
        if (!parseSignedInteger(raw, number, false, true)) {
            reason = "expected a non-negative FITS extension number or a quoted EXTNAME";
            return false;
        }
        selector = number;
    } else {
        selector = std::move(value);
    }
    return true;
}

// ==========================================
// Function: Apply a supported INI field to a candidate runtime configuration
// Method: Decode fields by section before transactional publication.
// ==========================================
bool applyIniValue(const std::string& section,const std::string& key,const std::string& raw,RuntimeConfig& config,std::string& reason) {
    if (section=="process") {
        if (key=="run_process_astrocat") return parseBoolean(raw,config.process.run_process_astrocat) || (reason="expected boolean",false);
        if (key=="run_process_extcat") return parseBoolean(raw,config.process.run_process_extcat) || (reason="expected boolean",false);
        if (key=="run_process_init") return parseBoolean(raw,config.process.run_process_init) || (reason="expected boolean",false);
        if (key=="run_process_main") return parseBoolean(raw,config.process.run_process_main) || (reason="expected boolean",false);
        if (key=="run_process_rearr") return parseBoolean(raw,config.process.run_process_rearr) || (reason="expected boolean",false);
        if (key=="run_process_fd") return parseBoolean(raw,config.process.run_process_fd) || (reason="expected boolean",false);
        if (key=="expo_list") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.expo_list=v; return true; }
        if (key=="rearr_output_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.rearr_output_directory=v; return true; }
        if (key=="rearr_output_base_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.rearr_output_base_directory=v; return true; }
        if (key=="rearranged_expo_list_filename") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.rearranged_expo_list_filename=v; return true; }
        if (key=="rearranged_expo_list_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.rearranged_expo_list_directory=v; return true; }
        if (key=="fd_expo_list") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.fd_expo_list=v; return true; }
        if (key=="fd_output_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.fd_output_directory=v; return true; }
        if (key=="fd_output_base_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.process.fd_output_base_directory=v; return true; }
        reason="unknown key"; return false;
    }
    if (section=="astrocat") {
        if (key=="input_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.astrocat.input_directory=v; return true; }
        if (key=="output_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.astrocat.output_directory=v; return true; }
        if (key=="add_header") return parseBoolean(raw,config.astrocat.add_header) || (reason="expected boolean",false);
        if (key=="existing_policy") { std::string v; if (!decodeString(raw,v,reason)) return false; config.astrocat.existing_policy=lowercase(v); return true; }
        reason="unknown key"; return false;
    }
    if (section=="extcat") {
        if (key=="input_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.input_directory=v; return true; }
        if (key=="output_directory") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.output_directory=v; return true; }
        if (key=="filename_tokens") return splitList(raw,config.extcat.filename_tokens,reason);
        if (key=="recursive") return parseBoolean(raw,config.extcat.recursive) || (reason="expected boolean",false);
        if (key=="delimiter") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.delimiter=lowercase(v); return true; }
        if (key=="header_mode") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.header_mode=lowercase(v); return true; }
        if (key=="malformed_policy") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.malformed_policy=lowercase(v); return true; }
        if (key=="existing_policy") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.existing_policy=lowercase(v); return true; }
        if (key=="chunk_mib") return parseUnsignedInteger(raw,config.extcat.chunk_mib,true) || (reason="expected positive integer",false);
        if (key=="total_columns") return parseUnsignedInteger(raw,config.extcat.total_columns,true) || (reason="expected positive integer",false);
        if (key=="use_explicit_columns") return parseBoolean(raw,config.extcat.use_explicit_columns) || (reason="expected boolean",false);
        if (key=="input_columns") return parseColumnList(raw,config.extcat.input_columns_one_based,reason);
        if (key=="use_explicit_coordinate_columns") return parseBoolean(raw,config.extcat.use_explicit_coordinate_columns) || (reason="expected boolean",false);
        if (key=="ra_column") return parseUnsignedInteger(raw,config.extcat.ra_column_one_based,true) || (reason="expected positive integer",false);
        if (key=="dec_column") return parseUnsignedInteger(raw,config.extcat.dec_column_one_based,true) || (reason="expected positive integer",false);
        if (key=="mag_g_column") return parseUnsignedInteger(raw,config.extcat.mag_g_column_one_based,false) || (reason="expected nonnegative integer",false);
        if (key=="mag_r_column") return parseUnsignedInteger(raw,config.extcat.mag_r_column_one_based,false) || (reason="expected nonnegative integer",false);
        if (key=="mag_i_column") return parseUnsignedInteger(raw,config.extcat.mag_i_column_one_based,false) || (reason="expected nonnegative integer",false);
        if (key=="mag_z_column") return parseUnsignedInteger(raw,config.extcat.mag_z_column_one_based,false) || (reason="expected nonnegative integer",false);
        if (key=="mag_y_column") return parseUnsignedInteger(raw,config.extcat.mag_y_column_one_based,false) || (reason="expected nonnegative integer",false);
        if (key=="zp_column") return parseUnsignedInteger(raw,config.extcat.zp_column_one_based,true) || (reason="expected positive integer",false);
        reason="unknown key"; return false;
    }
    if (section=="init") {
        if (key=="decomtype") return parseSignedInteger(raw,config.init.decom_type,false,false) || (reason="expected 1 or 2",false);
        if (key=="init_dq") return parseSignedInteger(raw,config.init.init_dq,false,false) || (reason="expected 0 or 1",false);
        if (key=="science_ext") return parseExtensionSelector(raw,config.init.science_ext,reason);
        if (key=="dq_ext") return parseExtensionSelector(raw,config.init.dq_ext,reason);
        if (key=="science_root") { std::string v; if (!decodeString(raw,v,reason)) return false; config.init.science_root=v; return true; }
        if (key=="dq_root") { std::string v; if (!decodeString(raw,v,reason)) return false; config.init.dq_root=v; return true; }
        if (key=="output_root") { std::string v; if (!decodeString(raw,v,reason)) return false; config.init.output_root=v; return true; }
        if (key=="datasets") return parseDatasets(raw,config.init.datasets,reason);
        if (key=="existing") { std::string v; if (!decodeString(raw,v,reason)) return false; config.init.existing=lowercase(v); return true; }
        if (key=="f77_max_path") return parseSignedInteger(raw,config.init.f77_max_path,false, true) || (reason="expected nonnegative integer",false);
        reason="unknown key"; return false;
    }
    if (section=="lensing") {
        if (key=="process_stage") return parseSignedInteger(raw,config.lensing.process_stage,true, false) || (reason="expected positive integer",false);
        if (key=="pofk_mask_radius") return parseSignedInteger(raw,config.lensing.pofk_mask_radius,false, false) || (reason="expected 1 or 2",false);
        if (key=="astrometry_cat") { std::string v; if (!decodeString(raw,v,reason)) return false; config.lensing.astrometry_cat=v; return true; }
        if (key=="source_cat") { std::string v; if (!decodeString(raw,v,reason)) return false; config.extcat.output_directory=v; return true; }
        if (key=="ccd_split") return parseSignedInteger(raw,config.lensing.ccd_split,false, false) || (reason="expected int integer",false);
        if (key=="detection_sigma_type" || key=="detectionsigmatype")
            return parseSignedInteger(raw,config.lensing.detection_sigma_type,false,false) || (reason="expected 1 or 2",false);
        if (key=="projected_sigma_tau" || key=="projectedsigmatau")
            return parseDouble(raw,config.lensing.projected_sigma_tau) || (reason="expected a finite nonnegative number",false);
        if (key=="gal_smooth") return parseSignedInteger(raw,config.lensing.gal_smooth,false, true) || (reason="expected nonnegative integer",false);
        if (key=="star_smooth") return parseSignedInteger(raw,config.lensing.star_smooth,false, true) || (reason="expected nonnegative integer",false);
        if (key=="pixel_size") return parseDouble(raw,config.lensing.pixel_size) || (reason="expected finite number",false);
        if (key=="nmax_chip") return parseSignedInteger(raw,config.lensing.nmax_chip,true, false) || (reason="expected positive integer",false);
        if (key=="chipnx") return parseSignedInteger(raw,config.lensing.chipnx,true, false) || (reason="expected positive integer",false);
        if (key=="chipny") return parseSignedInteger(raw,config.lensing.chipny,true, false) || (reason="expected positive integer",false);
        if (key=="astrometry_trivial") return parseSignedInteger(raw,config.lensing.astrometry_trivial,false, false) || (reason="expected int integer",false);
        if (key=="astrometry_use_sip") return parseSignedInteger(raw,config.lensing.astrometry_use_sip,false, false) || (reason="expected 0 or 1",false);
        if (key=="astrometry_cat_type") return parseSignedInteger(raw,config.lensing.astrometry_cat_type,false, false) || (reason="expected int integer",false);
        if (key=="include_flat") return parseSignedInteger(raw,config.lensing.include_flat,false, false) || (reason="expected int integer",false);
        if (key=="include_mask") return parseSignedInteger(raw,config.lensing.include_mask,false, false) || (reason="expected int integer",false);
        if (key=="flat_path") { std::string v; if (!decodeString(raw,v,reason)) return false; config.lensing.flat_path=v; return true; }
        if (key=="psf_path") { std::string v; if (!decodeString(raw,v,reason)) return false; config.lensing.psf_path=v; return true; }
        if (key=="ext_cat") return parseSignedInteger(raw,config.lensing.ext_cat,false, false) || (reason="expected int integer",false);
        if (key=="ext_psf") return parseSignedInteger(raw,config.lensing.ext_psf,false, false) || (reason="expected int integer",false);
        if (key=="deblending") return parseSignedInteger(raw,config.lensing.deblending,false, false) || (reason="expected int integer",false);
        if (key=="psf_type") return parseSignedInteger(raw,config.lensing.psf_type,false, false) || (reason="expected int integer",false);
        if (key=="psf_ms") return parseSignedInteger(raw,config.lensing.psf_ms,false, false) || (reason="expected int integer",false);
        reason="unknown key"; return false;
    }
    reason="unknown section"; return false;
}
} // namespace
// ==========================================
// Function: Seed the unified runtime configuration from compiled defaults
// Method: Copy each owning configuration header before applying INI overrides.
// ==========================================
RuntimeConfig makeDefaultRuntimeConfig() {
    RuntimeConfig config;
    config.process.run_process_astrocat = ProcessConfig::RUN_PROCESS_ASTROCAT;
    config.process.run_process_extcat = ProcessConfig::RUN_PROCESS_EXTCAT;
    config.process.run_process_init = ProcessConfig::RUN_PROCESS_INIT;
    config.process.run_process_main = ProcessConfig::RUN_PROCESS_MAIN;
    config.process.run_process_rearr = ProcessConfig::RUN_PROCESS_REARR;
    config.process.run_process_fd = ProcessConfig::RUN_PROCESS_FD;
    config.process.expo_list = ProcessConfig::EXPO_LIST;
    config.process.rearr_output_directory = ProcessConfig::REARR_OUTPUT_DIRECTORY;
    config.process.rearr_output_base_directory = ProcessConfig::REARR_OUTPUT_BASE_DIRECTORY;
    config.process.rearranged_expo_list_filename = ProcessConfig::REARRANGED_EXPO_LIST_FILENAME;
    config.process.rearranged_expo_list_directory = ProcessConfig::REARRANGED_EXPO_LIST_DIRECTORY;
    config.process.fd_expo_list = ProcessConfig::FD_EXPO_LIST;
    config.process.fd_output_directory = ProcessConfig::FD_OUTPUT_DIRECTORY;
    config.process.fd_output_base_directory = ProcessConfig::FD_OUTPUT_BASE_DIRECTORY;
    config.astrocat.input_directory = AstroCatConfig::ASTROCAT_INPUT_DIRECTORY;
    config.astrocat.output_directory = AstroCatConfig::ASTROCAT_OUTPUT_DIRECTORY;
    config.astrocat.add_header = AstroCatConfig::ASTROCAT_ADD_HEADER;
    config.astrocat.existing_policy = AstroCatConfig::ASTROCAT_EXISTING_POLICY;
    config.extcat.input_directory = ExtCatConfig::EXTCAT_INPUT_DIRECTORY;
    config.extcat.output_directory = ExtCatConfig::EXTCAT_OUTPUT_DIRECTORY;
    config.extcat.filename_tokens = ExtCatConfig::EXTCAT_FILENAME_TOKENS;
    config.extcat.recursive = ExtCatConfig::EXTCAT_RECURSIVE;
    config.extcat.delimiter = ExtCatConfig::EXTCAT_DELIMITER;
    config.extcat.header_mode = ExtCatConfig::EXTCAT_HEADER_MODE;
    config.extcat.malformed_policy = ExtCatConfig::EXTCAT_MALFORMED_POLICY;
    config.extcat.existing_policy = ExtCatConfig::EXTCAT_EXISTING_POLICY;
    config.extcat.chunk_mib = ExtCatConfig::EXTCAT_CHUNK_MIB;
    config.extcat.total_columns = ExtCatConfig::EXTCAT_TOTAL_COLUMNS;
    config.extcat.use_explicit_columns = ExtCatConfig::EXTCAT_USE_EXPLICIT_COLUMNS;
    config.extcat.input_columns_one_based = ExtCatConfig::EXTCAT_INPUT_COLUMNS_ONE_BASED;
    config.extcat.use_explicit_coordinate_columns = ExtCatConfig::EXTCAT_USE_EXPLICIT_COORDINATE_COLUMNS;
    config.extcat.ra_column_one_based = ExtCatConfig::EXTCAT_RA_COLUMN_ONE_BASED;
    config.extcat.dec_column_one_based = ExtCatConfig::EXTCAT_DEC_COLUMN_ONE_BASED;
    config.extcat.mag_g_column_one_based = ExtCatConfig::EXTCAT_MAG_G_COLUMN_ONE_BASED;
    config.extcat.mag_r_column_one_based = ExtCatConfig::EXTCAT_MAG_R_COLUMN_ONE_BASED;
    config.extcat.mag_i_column_one_based = ExtCatConfig::EXTCAT_MAG_I_COLUMN_ONE_BASED;
    config.extcat.mag_z_column_one_based = ExtCatConfig::EXTCAT_MAG_Z_COLUMN_ONE_BASED;
    config.extcat.mag_y_column_one_based = ExtCatConfig::EXTCAT_MAG_Y_COLUMN_ONE_BASED;
    config.extcat.zp_column_one_based = ExtCatConfig::EXTCAT_ZP_COLUMN_ONE_BASED;
    config.init.science_root = InitConfig::SCIENCE_ROOT;
    config.init.dq_root = InitConfig::DQ_ROOT;
    config.init.output_root = InitConfig::OUTPUT_ROOT;
    config.init.datasets = InitConfig::DATASETS;
    config.init.existing = InitConfig::EXISTING;
    config.init.f77_max_path = InitConfig::F77_MAX_PATH;
    config.init.decom_type = InitConfig::DecomType;
    config.init.init_dq = InitConfig::Init_Dq;
    config.init.science_ext = InitConfig::Science_Ext;
    config.init.dq_ext = InitConfig::Dq_Ext;
    config.lensing.process_stage = LensingConfig::PROCESS_stage;
    config.lensing.pofk_mask_radius = LensingConfig::pofk_mask_radius;
    config.lensing.astrometry_cat = LensingConfig::ASTROMETRY_CAT;
    config.lensing.ccd_split = LensingConfig::CCD_split;
    config.lensing.detection_sigma_type = LensingConfig::DetectionSigmaType;
    config.lensing.projected_sigma_tau = LensingConfig::ProjectedSigmaTau;
    config.lensing.gal_smooth = LensingConfig::gal_smooth;
    config.lensing.star_smooth = LensingConfig::star_smooth;
    config.lensing.pixel_size = LensingConfig::pixel_size;
    config.lensing.nmax_chip = LensingConfig::DEFAULT_CHIP_COUNT;
    config.lensing.chipnx = LensingConfig::chipnx;
    config.lensing.chipny = LensingConfig::chipny;
    config.lensing.astrometry_trivial = LensingConfig::ASTROMETRY_trivial;
    config.lensing.astrometry_use_sip = LensingConfig::ASTROMETRY_use_sip;
    config.lensing.astrometry_cat_type = LensingConfig::AstroCatType;
    config.lensing.include_flat = LensingConfig::include_FLAT;
    config.lensing.include_mask = LensingConfig::include_Mask;
    config.lensing.flat_path = LensingConfig::FLAT_PATH;
    config.lensing.psf_path = LensingConfig::PSF_PATH;
    config.lensing.ext_cat = LensingConfig::ext_cat;
    config.lensing.ext_psf = LensingConfig::ext_PSF;
    config.lensing.deblending = LensingConfig::deblending;
    config.lensing.psf_type = LensingConfig::PSF_type;
    config.lensing.psf_ms = LensingConfig::PSF_Ms;
    return config;
}
// No implicit file discovery: argc==1 means compiled configuration only.
bool findRuntimeConfigPath(int argc,char* argv[],std::string& path,std::string& error) {
    path.clear(); error.clear(); bool seen=false;
    if (argc<1 || !argv) { error="invalid argument vector"; return false; }
    for (int i=1;i<argc;++i) {
        const std::string arg=argv[i];
        if (arg!="--config" && arg.rfind("--config=",0)!=0) {
            error="unsupported argument: "+arg+"; only --config PATH is supported; set other parameters in INI";
            return false;
        }
        if (seen) { error="--config may be specified only once"; return false; }
        seen=true;
        if (arg=="--config") {
            if (i+1>=argc || std::string(argv[i+1]).rfind("--",0)==0) {
                error="missing value after --config"; return false;
            }
            path=argv[++i];
        } else path=arg.substr(9);
        if (path.empty()) { error="--config path must not be empty"; return false; }
    }
    return true;
}
bool applyRuntimeConfigText(const std::string& text,const std::string& source,
                            RuntimeConfig& config,std::string& error) {
    RuntimeConfig candidate=config;
    std::istringstream input(text); std::string section,line; std::size_t number=0;
    while (std::getline(input,line)) {
        ++number; const auto clean=trim(stripInlineComment(line));
        if (clean.empty()) continue;
        if (clean.front()=='[') {
            if (clean.size()<3 || clean.back()!=']') {
                error=formatConfigError(source,section,"<section>",clean,"malformed section at line "+std::to_string(number));
                return false;
            }
            section=lowercase(trim(clean.substr(1,clean.size()-2)));
            if (section!="process" && section!="astrocat" && section!="extcat" && section!="init" && section!="lensing") {
                error=formatConfigError(source,section,"<section>",clean,"unknown section at line "+std::to_string(number));
                return false;
            }
            continue;
        }
        const auto eq=clean.find('=');
        if (eq==std::string::npos || section.empty()) {
            error=formatConfigError(source,section,"<none>",clean,"expected [section] and key=value at line "+std::to_string(number));
            return false;
        }
        const auto key=lowercase(trim(clean.substr(0,eq))); const auto raw=clean.substr(eq+1);
        std::string reason;
        if (key.empty() || !applyIniValue(section,key,raw,candidate,reason)) {
            error=formatConfigError(source,section,key,trim(raw),(reason.empty()?"empty key":reason)+" at line "+std::to_string(number));
            return false;
        }
    }
    config=std::move(candidate); error.clear(); return true;
}

// ==========================================
// Function: Identify a main-phase run requiring the external catalogue layout
// Method: Stage 8 reads prepared source rows in either upstream selection mode.
// ==========================================
bool mainUsesExternalCatalog(const LensingRuntimeConfig& lensing) {
    return lensing.ext_cat == 1 && lensing.process_stage != LensingConfig::POFK_STAGE_PRIME;
}

// ==========================================
// Function: Validate runtime option domains before MPI phase execution
// Method: Check independent fields and coupled workflow requirements.
// ==========================================
bool validateRuntimeConfig(const RuntimeConfig& config,std::string& error) {
    error.clear();
    const auto& process=config.process; const auto& astrocat=config.astrocat;
    const auto& extcat=config.extcat; const auto& init=config.init; const auto& lensing=config.lensing;
    if (!process.run_process_astrocat && !process.run_process_extcat && !process.run_process_init
        && !process.run_process_main && !process.run_process_rearr && !process.run_process_fd)
        error="all process phases cannot be disabled";
    else if (process.run_process_astrocat && astrocat.input_directory.empty())
        error="astrometry-catalog input directory must not be empty";
    else if (process.run_process_astrocat && astrocat.output_directory.empty())
        error="astrometry-catalog output directory must not be empty";
    else if (process.run_process_astrocat && astrocat.existing_policy!="fail" && astrocat.existing_policy!="overwrite")
        error="astrocat.existing_policy must be fail or overwrite";
    else if (process.run_process_extcat && extcat.input_directory.empty()) error="external source-catalog input directory must not be empty";
    else if ((process.run_process_extcat || (process.run_process_main && mainUsesExternalCatalog(lensing))) && extcat.output_directory.empty()) error="external source-catalog output directory must not be empty";
    else if (process.run_process_fd && lensing.ext_cat!=1) error="process_fd currently requires ext_cat=1";
    else if ((process.run_process_init || process.run_process_main || process.run_process_rearr || process.run_process_fd) && init.datasets.empty())
        error="at least one dataset must be configured";
    else if (!valueInSet(lensing.astrometry_trivial,{0,1})) error="invalid lensing.astrometry_trivial";
    else if (!valueInSet(lensing.astrometry_use_sip,{0,1})) error="lensing.astrometry_use_sip must be 0 or 1";
    else if (!valueInSet(lensing.astrometry_cat_type,{1,2})) error="invalid lensing.astrometry_cat_type";
    else if (!valueInSet(lensing.include_flat,{0,1})) error="invalid lensing.include_flat";
    else if (!valueInSet(lensing.include_mask,{0,1,2,3})) error="invalid lensing.include_mask";
    else if (!valueInSet(lensing.ext_cat,{0,1})) error="invalid lensing.ext_cat";
    else if (!valueInSet(lensing.ext_psf,{0,1})) error="invalid lensing.ext_psf";
    else if (!valueInSet(lensing.deblending,{0,1})) error="invalid lensing.deblending";
    else if (!valueInSet(lensing.psf_type,{1,2})) error="invalid lensing.psf_type";
    else if (!valueInSet(lensing.psf_ms,{0,1})) error="invalid lensing.psf_ms";
    else if (!valueInSet(lensing.ccd_split,{1,2})) error="lensing.ccd_split must be 1 or 2";
    else if (!valueInSet(lensing.detection_sigma_type,{1,2})) error="lensing.detection_sigma_type must be 1 or 2";
    else if (!std::isfinite(lensing.projected_sigma_tau) || lensing.projected_sigma_tau<0.)
        error="lensing.projected_sigma_tau must be finite and nonnegative";
    else if (!valueInSet(lensing.pofk_mask_radius,{1,2})) error="lensing.pofk_mask_radius must be 1 or 2";
    else if (lensing.process_stage<=0) error="lensing.process_stage must be positive";
    else if (lensing.process_stage % LensingConfig::CATALOG_COMBINE_STAGE_PRIME == 0
             && lensing.process_stage % LensingConfig::EXPOSURE_INFO_STAGE_PRIME != 0)
        error="Stage 10 requires Stage 9: process_stage has factor 29 without 23";
    else if (lensing.gal_smooth<0 || lensing.star_smooth<0) error="lensing smoothing parameters must be non-negative";
    else if (!(lensing.pixel_size>0) || !std::isfinite(lensing.pixel_size)) error="lensing.pixel_size must be finite and positive";
    else if (lensing.nmax_chip<=0 || lensing.chipnx<=0 || lensing.chipny<=0) error="lensing chip geometry must be positive";
    else if (!extcat.chunk_mib || !extcat.total_columns) error="extcat.chunk_mib and total_columns must be positive";
    else if (!extcat.ra_column_one_based || !extcat.dec_column_one_based || !extcat.zp_column_one_based)
        error="extcat RA, Dec, and ZP columns must be positive";
    else if (extcat.delimiter!="auto" && extcat.delimiter!="whitespace" && extcat.delimiter!="comma" && extcat.delimiter!="tab")
        error="extcat.delimiter must be auto, whitespace, comma, or tab";
    else if (extcat.header_mode!="auto" && extcat.header_mode!="present" && extcat.header_mode!="absent")
        error="extcat.header_mode must be auto, present, or absent";
    else if (extcat.malformed_policy!="fail" && extcat.malformed_policy!="skip") error="extcat.malformed_policy must be fail or skip";
    else if (extcat.existing_policy!="fail" && extcat.existing_policy!="overwrite") error="extcat.existing_policy must be fail or overwrite";
    else if (extcat.use_explicit_columns && extcat.input_columns_one_based.empty()) error="extcat explicit input column list must not be empty";
    else if (init.existing!="fail" && init.existing!="resume" && init.existing!="overwrite") error="init.existing must be fail, resume, or overwrite";
    else if (init.f77_max_path<0) error="init.f77_max_path must be non-negative";
    else if (!valueInSet(init.decom_type,{1,2})) error="init.DecomType must be 1 or 2";
    else if (!valueInSet(init.init_dq,{0,1})) error="init.Init_Dq must be 0 or 1";
    else if ((std::holds_alternative<int>(init.science_ext) && std::get<int>(init.science_ext)<0)
             || (std::holds_alternative<int>(init.dq_ext) && std::get<int>(init.dq_ext)<0))
        error="init extension numbers must be non-negative";
    if (!error.empty()) return false;
    std::set<std::string> targets;
    for (const auto& ds:init.datasets) {
        if (ds.target.empty() || ds.target=="." || ds.target==".." || ds.target.find('/')!=std::string::npos || ds.target.find('\\')!=std::string::npos) {
            error="each dataset target must be one non-empty directory name"; return false;
        }
        try {
            fqinit::FilenameMatcher matcher(ds.filename_match);
        } catch (const std::invalid_argument& exception) {
            error="dataset " + ds.target + ": " + exception.what();
            return false;
        }
        if (!targets.insert(ds.target).second) { error="dataset target is duplicated: "+ds.target; return false; }
    }
    for (const auto& v:extcat.filename_tokens) if (v.empty()) { error="extcat filename tokens must be non-empty"; return false; }
    if ((process.run_process_main || process.run_process_rearr) && !process.run_process_init
        && init.datasets.size()>1 && !process.expo_list.empty()) {
        error="one expo_list cannot serve multiple downstream-only datasets"; return false;
    }
    return true;
}
namespace RuntimeConfigStore {
bool initialize(RuntimeConfig config,std::string& error) {
    if (store_state.config) { error="RuntimeConfigStore is already initialized"; return false; }
    store_state.config=std::make_unique<const RuntimeConfig>(std::move(config)); error.clear(); return true;
}
bool isInitialized() { return static_cast<bool>(store_state.config); }
const RuntimeConfig& get() {
    if (!store_state.config) throw std::logic_error("RuntimeConfigStore is not initialized");
    return *store_state.config;
}
}
