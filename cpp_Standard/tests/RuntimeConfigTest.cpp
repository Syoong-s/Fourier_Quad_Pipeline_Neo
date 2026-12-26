#include "RuntimeConfig.hpp"
#include "ProcessConfig.hpp"
#include "AstroCatConfig.hpp"
#include "ExtCatConfig.hpp"
#include "LensingConfig.hpp"
#include "process_init/FilenameMatcher.hpp"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int assertions=0, failures=0;
void expect(bool ok,const std::string& message) {
    ++assertions;
    if (!ok) { ++failures; std::cerr<<"FAIL: "<<message<<'\n'; }
}
template<typename Lens>
auto checkAlias(const RuntimeConfig& c,const Lens& lens,int) -> decltype((void)lens.source_cat) {
    expect(c.extcat.output_directory=="/catalog/a" && lens.source_cat=="/catalog/b",
           "Lite independent producer/consumer");
}
template<typename Lens>
void checkAlias(const RuntimeConfig& c,const Lens&,long) {
    expect(c.extcat.output_directory=="/catalog/b","Standard source_cat alias");
}
bool scan(std::vector<std::string> words,std::string& path) {
    std::vector<char*> argv;
    for (auto& word:words) argv.push_back(&word[0]);
    std::string error;
    return findRuntimeConfigPath(static_cast<int>(argv.size()),argv.data(),path,error);
}

// ==========================================
// Function: Exercise filename expression matching and positional syntax errors
// Method: Cover literal substrings, precedence, grouping, escaping, and malformed
//         expressions through the production matcher.
// ==========================================
void testFilenameMatcher() {
    struct MatchCase {
        std::string expression;
        std::string basename;
        bool expected;
    };
    const std::vector<MatchCase> cases = {
        {R"("abc")", "abc_file.fits", true},
        {R"("abc")", "file_abc_v1.fits", true},
        {R"("abc")", "file.fits.abc", true},
        {R"("abc")", "file_ABC.fits", false},
        {R"("abc" || "def")", "file_def.fits", true},
        {R"("abc" && "def")", "file_abc.fits", false},
        {R"("abc" && "def")", "def_abc.fits", true},
        {R"("abc" || "def" && "ghi")", "abc.fits", true},
        {R"(("abc" || "def") && "ghi")", "abc.fits", false},
        {R"("_g_" && ("v1" || "v2"))", "survey_g_v2.fits.fz", true},
        {R"("_g_" && ("v1" || "v2"))", "survey_r_v2.fits.fz", false},
        {R"("a.*[b]")", "file_a.*[b].fits", true},
        {R"("a.*[b]")", "file_axxb.fits", false},
        {R"('a,b:#;' && "v1")", "a,b:#;_v1.fits", true},
        {R"("a\"b\\c")", "a\"b\\c.fits", true},
        {R"('a\'b')", "a'b.fits", true}
    };
    for (const auto& test : cases) {
        const fqinit::FilenameMatcher matcher(test.expression);
        expect(matcher.matches(test.basename) == test.expected,
               "filename expression " + test.expression + " on " + test.basename);
    }
    for (const std::string expression : {"", "bare", "\"\"", "()", "\"a\" &&", "|| \"a\"",
             "\"a\" | \"b\"", "\"a\" & \"b\"", "\"a\" \"b\"", "(\"a\"", "\"a\")",
             "\"unterminated", "\"a\\q\"", "\"a\\", "\"a\" || ()"}) {
        try {
            const fqinit::FilenameMatcher matcher(expression);
            expect(false, "invalid expression accepted: " + expression);
        } catch (const std::invalid_argument& exception) {
            expect(std::string(exception.what()).find("column ") != std::string::npos,
                   "syntax error includes expression column");
        }
    }
}
}
// ==========================================
// Function: Exercise runtime defaults, typed INI overrides, and validation
// Method: Apply valid and invalid configurations through the production parser.
// ==========================================
int main(int argc,char* argv[]) {
    testFilenameMatcher();
    std::string path,error;
    setenv("FQ_PIPELINE_CONFIG","/must/not/be/read.ini",1);
    expect(scan({"pipeline"},path) && path.empty(),"no arguments retain compiled configuration");
    expect(scan({"pipeline","--config","/data/my file.ini"},path) && path=="/data/my file.ini","explicit config separated");
    expect(scan({"pipeline","--config=/data/file.ini"},path) && path=="/data/file.ini","explicit config equals");
    for (const auto& args:std::vector<std::vector<std::string>>{
         {"pipeline","--config"},{"pipeline","--config="},{"pipeline","--config",""},
         {"pipeline","--config","a","--config","b"}, {"pipeline","a.list"},
         {"pipeline","--config","a","trailing"}})
        expect(!scan(args,path),"invalid argument sequence is rejected");
    for (const std::string option:{"--help","-h","--run-astrocat","--astrocat-input","--astrocat-output",
        "--astrocat-add-header","--astrocat-existing","--run-extcat","--run-init","--run-main",
        "--run-rearr","--run-fd","--extcat-input","--extcat-output","--extcat-contains",
        "--extcat-recursive","--extcat-delimiter","--extcat-header","--extcat-columns",
        "--extcat-ra-column","--extcat-dec-column","--extcat-zp-column","--extcat-chunk-mib",
        "--extcat-malformed","--extcat-existing","--science-root","--dq-root","--output-root",
        "--dataset","--target","--prefix","--contains","--existing","--f77-max-path","--expo-list",
        "--rearr-output-dir","--rearr-output-base","--rearr-list-name","--rearr-list-dir",
        "--fd-expo-list","--fd-output-dir","--fd-output-base"})
        expect(!scan({"pipeline",option,"value"},path),"removed CLI rejected: "+option);
    auto defaults=makeDefaultRuntimeConfig();
    expect(defaults.lensing.detection_sigma_type == LensingConfig::DetectionSigmaType,
           "detection sigma defaults to the compiled setting");
    {
        auto detection=defaults;
        detection.process.run_process_fd=false;
        detection.process.run_process_main=true;
        for (int ext : {0,1}) {
            detection.lensing.ext_cat=ext;
            for (int type : {1,2}) {
                const std::string key=ext ? "DetectionSigmaType" : "detection_sigma_type";
                expect(applyRuntimeConfigText("[lensing]\n"+key+"="+std::to_string(type)+"\n",
                                              "detection.ini",detection,error),error);
                expect(validateRuntimeConfig(detection,error) && detection.lensing.detection_sigma_type==type
                       && detection.lensing.ext_cat==ext, "independent Stage 3 detection selector");
            }
        }
        for (const std::string value : {"", "true", "1.5", "abc", "2147483648"})
            expect(!applyRuntimeConfigText("[lensing]\ndetection_sigma_type="+value+"\n",
                                         "bad-detection.ini",detection,error)
                   && detection.lensing.detection_sigma_type==2, "reject malformed detection values atomically");
        for (int type : {-1,0,3}) {
            detection.lensing.detection_sigma_type=type;
            expect(!validateRuntimeConfig(detection,error) && error.find("detection_sigma_type")!=std::string::npos,
                   "reject unsupported Stage 3 detection modes");
        }
    }
    expect(defaults.lensing.projected_sigma_tau == LensingConfig::ProjectedSigmaTau,
           "projection scale defaults to the compiled value");
    {
        auto check=defaults;
        check.process.run_process_fd=false;
        check.process.run_process_main=true;
        for (int ext : {0,1}) {
            check.lensing.ext_cat=ext;
            for (int type : {1,2}) {
                check.lensing.detection_sigma_type=type;
                for (const std::string key : {"projected_sigma_tau","ProjectedSigmaTau"}) {
                    expect(applyRuntimeConfigText("[lensing]\n"+key+"=1e-2\n","tau.ini",check,error)
                           && validateRuntimeConfig(check,error)
                           && check.lensing.projected_sigma_tau==.01 && check.lensing.ext_cat==ext
                           && check.lensing.detection_sigma_type==type,
                           "tau is fractional and independent of catalogue and detection modes");
                    expect(applyRuntimeConfigText("[lensing]\n"+key+"=0\n","tau.ini",check,error)
                           && validateRuntimeConfig(check,error) && check.lensing.projected_sigma_tau==0.,
                           "explicit zero turns off projection shrinkage");
                }
            }
        }
        check.lensing.projected_sigma_tau=.01;
        for (const std::string value : {"","true","1%","nan","inf","1e309","1e-999"})
            expect(!applyRuntimeConfigText("[lensing]\nprojected_sigma_tau="+value+"\n","bad.ini",check,error)
                   && check.lensing.projected_sigma_tau==.01, "invalid projection scale is rejected atomically");
        expect(applyRuntimeConfigText("[lensing]\nprojected_sigma_tau=-0.01\n","bad.ini",check,error)
               && !validateRuntimeConfig(check,error) && error.find("projected_sigma_tau")!=std::string::npos,
               "negative shrinkage scales fail validation");
        for (double value : {std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()}) {
            check.lensing.projected_sigma_tau=value;
            expect(!validateRuntimeConfig(check,error) && error.find("projected_sigma_tau")!=std::string::npos,
                   "nonfinite programmatic scales fail validation");
        }
    }
    expect(defaults.lensing.astrometry_use_sip == LensingConfig::ASTROMETRY_use_sip,
           "SIP default originates in the compiled lensing config");
    expect(defaults.lensing.pofk_mask_radius == LensingConfig::pofk_mask_radius,
           "POFK mask radius default originates in the compiled lensing config");
    RuntimeConfig placeholder{};
    expect(!validateRuntimeConfig(placeholder,error),
           "a raw value-initialized RuntimeConfig is not a runnable configuration");
    // Headers are the sole source of compiled defaults, including values that
    // differ between the runtime value type's zero initialization and the
    // initialized, usable configuration.
    expect(defaults.process.run_process_init == ProcessConfig::RUN_PROCESS_INIT
           && defaults.process.run_process_main == ProcessConfig::RUN_PROCESS_MAIN
           && defaults.process.run_process_rearr == ProcessConfig::RUN_PROCESS_REARR,
           "workflow defaults originate in ProcessConfig");
    expect(defaults.astrocat.add_header == AstroCatConfig::ASTROCAT_ADD_HEADER
           && defaults.extcat.total_columns == ExtCatConfig::EXTCAT_TOTAL_COLUMNS
           && defaults.extcat.ra_column_one_based == ExtCatConfig::EXTCAT_RA_COLUMN_ONE_BASED,
           "catalog defaults originate in compiled config headers");
    expect(defaults.lensing.process_stage == LensingConfig::PROCESS_stage
           && defaults.lensing.pixel_size == LensingConfig::pixel_size
           && defaults.lensing.nmax_chip == LensingConfig::DEFAULT_CHIP_COUNT
           && defaults.lensing.chipnx == LensingConfig::chipnx,
           "lensing defaults originate in compiled config headers");
    // An INI must only replace specified keys; omitted fields retain their
    // compiled defaults, not a placeholder value from RuntimeConfig.hpp.
    {
        RuntimeConfig partial=makeDefaultRuntimeConfig();
        expect(applyRuntimeConfigText("[lensing]\npixel_size=0.31\n", "partial.ini", partial,error),error);
        expect(partial.lensing.pixel_size==0.31
               && partial.lensing.process_stage==LensingConfig::PROCESS_stage
               && partial.lensing.pofk_mask_radius==LensingConfig::pofk_mask_radius
               && partial.lensing.nmax_chip==LensingConfig::DEFAULT_CHIP_COUNT,
               "partial INI overrides one field without resetting others");
    }
    auto c=defaults;
    {
        RuntimeConfig photometry=defaults;
        photometry.process.run_process_main=true;
        photometry.lensing.process_stage=LensingConfig::POFK_STAGE_PRIME;
        for (const int radius : {1,2}) {
            expect(applyRuntimeConfigText("[lensing]\npofk_mask_radius="+std::to_string(radius)+"\n",
                                          "POFK radius",photometry,error),error);
            expect(validateRuntimeConfig(photometry,error) && photometry.lensing.pofk_mask_radius==radius,
                   "POFK accepts the configured 3x3 or 5x5 radius");
        }
        for (const int radius : {-1,0,3,5}) {
            expect(applyRuntimeConfigText("[lensing]\npofk_mask_radius="+std::to_string(radius)+"\n",
                                          "POFK radius domain",photometry,error),error);
            expect(!validateRuntimeConfig(photometry,error) && error.find("pofk_mask_radius")!=std::string::npos,
                   "POFK rejects radii outside one and two");
        }
        for (const std::string value : {"", "true", "1.5", "abc", "2147483648"})
            expect(!applyRuntimeConfigText("[lensing]\npofk_mask_radius="+value+"\n",
                                           "POFK radius syntax",photometry,error),
                   "POFK radius requires an in-range integer token");
    }
    {
        RuntimeConfig photometry=defaults;
        expect(applyRuntimeConfigText("[lensing]\nprocess_stage=6469693230\n",
                                      "with-pofk.ini",photometry,error),error);
        expect(defaults.lensing.process_stage==340510170
               && photometry.lensing.process_stage==defaults.lensing.process_stage*19,
               "all ten stage factors fit in the selector and photometry is opt-in");
        photometry.process.run_process_main=true;
        photometry.process.run_process_extcat=false;
        photometry.process.run_process_fd=false;
        photometry.process.run_process_rearr=false;
        photometry.lensing.process_stage=19;
        photometry.lensing.ext_cat=1;
        photometry.extcat.output_directory.clear();
        expect(validateRuntimeConfig(photometry,error),
               "standalone Stage 8 needs no external catalogue directory");
        photometry.lensing.ext_cat=0;
        photometry.lensing.process_stage=23;
        expect(validateRuntimeConfig(photometry,error),
               "Stage 9 exposure diagnostics can run independently");
        photometry.lensing.process_stage=19*29;
        expect(!validateRuntimeConfig(photometry,error) && error.find("29 without 23")!=std::string::npos,
               "Stage 10 needs Stage 9 even when Stage 8 photometry is enabled");
        photometry.lensing.process_stage=23*29;
        expect(validateRuntimeConfig(photometry,error),
               "Stage 9 and Stage 10 can run together with photometry disabled");
    }
    expect(defaults.init.decom_type == InitConfig::DecomType
           && defaults.init.init_dq == InitConfig::Init_Dq
           && defaults.init.science_ext == InitConfig::Science_Ext
           && defaults.init.dq_ext == InitConfig::Dq_Ext,
           "initializer defaults originate in InitConfig");
    expect(applyRuntimeConfigText("[init]\nDecomType=1\nInit_Dq=0\nScience_Ext=SCI\nDq_Ext=3\n",
                                  "extensions", c, error), error);
    expect(c.init.decom_type == 1 && c.init.init_dq == 0
           && std::get<std::string>(c.init.science_ext) == "SCI"
           && std::get<int>(c.init.dq_ext) == 3, "typed extension selectors are preserved");
    expect(applyRuntimeConfigText("[init]\nScience_Ext=\"1\"\nDq_Ext=DET11.DQ\n",
                                  "quoted extensions", c, error), error);
    expect(std::get<std::string>(c.init.science_ext) == "1"
           && std::get<std::string>(c.init.dq_ext) == "DET11.DQ", "quoted numeric EXTNAME stays a string");
    expect(applyRuntimeConfigText("[init]\nScience_Ext=1-1.SCI\n", "digit-prefixed name", c, error)
           && std::get<std::string>(c.init.science_ext) == "1-1.SCI", "digit-prefixed EXTNAME stays a string");
    for (const std::string entry : {"Science_Ext=-1", "Dq_Ext=+", "Dq_Ext=99999999999999"})
        expect(!applyRuntimeConfigText("[init]\n" + entry + "\n", "invalid extension", c, error),
               "invalid extension number rejected");
    c = defaults;
    c.process.run_process_init = true;
    c.init.decom_type = 3;
    expect(!validateRuntimeConfig(c, error), "invalid DecomType rejected");
    c.init.decom_type = 2;
    c.init.init_dq = 2;
    expect(!validateRuntimeConfig(c, error), "invalid Init_Dq rejected");
    c = defaults;
    expect(applyRuntimeConfigText("[process]\n# run_process_init =\n[lensing]\n# chipnx =\n", "comments", c,error),error);
    expect(c.process.run_process_init==defaults.process.run_process_init && c.lensing.chipnx==defaults.lensing.chipnx,
           "commented blanks inherit defaults");
    expect(applyRuntimeConfigText("[init]\nscience_root = /new/path\n", "paths",c,error),error);
    expect(c.init.science_root=="/new/path" && c.lensing.chipnx==defaults.lensing.chipnx,"paths do not replace scientific defaults");
    expect(applyRuntimeConfigText("[init]\nscience_root =\n", "empty",c,error),error);
    expect(c.init.science_root.empty(),"active empty string clears, not inherits");
    c=defaults;
    expect(!applyRuntimeConfigText("[init]\nscience_root=/changed\n[process]\nrun_process_init=\n","bad",c,error),"empty bool fails");
    expect(c.init.science_root==defaults.init.science_root,"INI application is transactional");
    for (const std::string entry:{"chipnx=", "chipnx=no", "pixel_size=", "pixel_size=nan", "pixel_size=1abc"})
        expect(!applyRuntimeConfigText("[lensing]\n"+entry+"\n","bad scalar",c,error),"malformed scalar rejected");
    expect(applyRuntimeConfigText("[init]\ndatasets=\n","empty list",c,error) && c.init.datasets.empty(),"empty dataset list clears defaults");
    expect(!applyRuntimeConfigText("[extcat]\ninput_columns=\n","empty projection",c,error),"projection requires values");
    expect(applyRuntimeConfigText("[process]\nexpo_list=\"/data/a # b.list\" ; comment\n", "quoted",c,error),error);
    expect(c.process.expo_list=="/data/a # b.list","INI exposure list is applied");
    expect(applyRuntimeConfigText("[extcat]\nuse_explicit_columns=true\ninput_columns=17,5,6\nuse_explicit_coordinate_columns=true\nra_column=5\ndec_column=6\n", "columns",c,error),error);
    expect(c.extcat.use_explicit_columns && c.extcat.use_explicit_coordinate_columns
        && c.extcat.input_columns_one_based==std::vector<std::size_t>({17,5,6}),"projection flags preserved in INI");
    expect(applyRuntimeConfigText("[init]\ndatasets=g: \"_g_\" && (\"v1\" || \"v2\"), r: \"other_\"\n", "datasets",c,error),error);
    expect(c.init.datasets.size()==2 && c.init.datasets[1].target=="r"
        && c.init.datasets[1].filename_match=="\"other_\"", "per-dataset expressions replace the configured list");
    expect(applyRuntimeConfigText("[init]\ndatasets=g: 'a,b:#;' && \"v1\" ; comment\n", "quoted datasets",c,error),error);
    expect(c.init.datasets.size()==1 && c.init.datasets[0].filename_match=="'a,b:#;' && \"v1\"",
           "quoted punctuation and expression text are preserved");
    const auto configured_match = c.init.datasets[0].filename_match;
    const auto configured_science_root = c.init.science_root;
    expect(!applyRuntimeConfigText("[init]\nscience_root=/changed\ndatasets=broken: \"v1\" &&\n", "bad expression",c,error),
           "incomplete dataset expression rejected");
    expect(c.init.datasets[0].filename_match==configured_match && c.init.science_root==configured_science_root,
           "invalid dataset expression leaves the complete configuration unchanged");
    expect(error.find("broken")!=std::string::npos && error.find("column ")!=std::string::npos
        && error.find("line 3")!=std::string::npos, "dataset error identifies target, expression column, and INI line");
    expect(!applyRuntimeConfigText("[init]\ndatasets=broken: \"unterminated\n", "bad quote",c,error)
        && error.find("broken")!=std::string::npos && error.find("column ")!=std::string::npos,
        "unterminated dataset literal identifies target and expression column");
    expect(!applyRuntimeConfigText("[init]\ndatasets=g: \"a\",\n", "empty entry",c,error),
           "trailing dataset separator rejected");
    expect(!applyRuntimeConfigText("[init]\ndatasets=bad\n","dataset error",c,error),"invalid dataset rejected");
    expect(!applyRuntimeConfigText("[unknown]\nx=1\n","section",c,error),"unknown section rejected");
    expect(!applyRuntimeConfigText("[init]\nunknown=1\n","key",c,error),"unknown key rejected");
    c=defaults;
    expect(applyRuntimeConfigText("[extcat]\noutput_directory=/catalog/a\n[lensing]\nsource_cat=/catalog/b\n", "alias",c,error),error);
    checkAlias(c,c.lensing,0);
    c=defaults;
    expect(applyRuntimeConfigText("[lensing]\nccd_split=99\n","domain",c,error),error);
    expect(!validateRuntimeConfig(c,error),"invalid branch domain fails validation");
    c=defaults;
    c.process.run_process_init=true;
    c.init.datasets.front().filename_match="\"v1\" &&";
    expect(!validateRuntimeConfig(c,error) && error.find("column ")!=std::string::npos,
           "compiled dataset expressions receive startup syntax validation");
    if (argc==2) {
        std::ifstream f(argv[1]); std::ostringstream buffer; buffer<<f.rdbuf();
        expect(f.is_open(),"generated template readable");
        c=defaults;
        expect(applyRuntimeConfigText(buffer.str(),argv[1],c,error),"generated INI accepted by production parser: "+error);
        expect(c.process.run_process_init==defaults.process.run_process_init
            && c.process.run_process_main==defaults.process.run_process_main
            && c.process.run_process_fd==defaults.process.run_process_fd
            && c.lensing.process_stage==defaults.lensing.process_stage
            && c.lensing.pofk_mask_radius==defaults.lensing.pofk_mask_radius
            && c.lensing.projected_sigma_tau==defaults.lensing.projected_sigma_tau
            && c.lensing.chipnx==defaults.lensing.chipnx,"generated template preserves compiled science settings");
    }
    c=defaults;
    c.process.run_process_rearr=true;
    expect(!applyRuntimeConfigText("[lensing]\nastrometry_use_sip=true\n","SIP syntax",c,error),
           "SIP switch requires an integer");
    expect(applyRuntimeConfigText("[lensing]\nastrometry_use_sip=2\n","SIP domain",c,error)
           && !validateRuntimeConfig(c,error) && error.find("astrometry_use_sip")!=std::string::npos,
           "SIP values outside zero and one fail validation");
    expect(applyRuntimeConfigText("[lensing]\nastrometry_use_sip=0\n","SIP off",c,error)
           && validateRuntimeConfig(c,error) && c.lensing.astrometry_use_sip==0,
           "zero selects the linear Gaia projection");
    expect(applyRuntimeConfigText("[lensing]\nastrometry_use_sip=1\n","SIP on",c,error)
           && validateRuntimeConfig(c,error),"one enables the SIP Gaia projection");
    expect(applyRuntimeConfigText("[lensing]\npofk_mask_radius=2\n","POFK radius store",c,error)
           && validateRuntimeConfig(c,error),"five-pixel POFK neighborhood can be frozen");
    expect(RuntimeConfigStore::initialize(c,error),"freeze runtime configuration");
    expect(RuntimeConfigStore::isInitialized(),"store initialized");
    expect(RuntimeConfigStore::get().lensing.astrometry_use_sip==1,
           "the active SIP option reaches science consumers through the frozen store");
    expect(RuntimeConfigStore::get().lensing.pofk_mask_radius==2,
           "the active POFK radius reaches the Stage 8 worker through the frozen store");
    expect(!RuntimeConfigStore::initialize(c,error),"store cannot be replaced");
    std::cout<<assertions<<" assertions, "<<failures<<" failures\n";
    return failures?1:0;
}
