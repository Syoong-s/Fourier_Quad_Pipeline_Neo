#include "process_extcat/process_extcat.hpp"

#include "general/CatalogTileNaming.hpp"
#include "general/MPIUtils.hpp"
#include "general/MPIScheduler.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

namespace {

namespace fs = std::filesystem;

// ==========================================
// Function: Report a failed extcat regression
// Method: Abort the MPI test collectively before a rank can wait in another phase.
// ==========================================
void require(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "ExtCatProcessTest: " << message << '\n';
        MPI_Abort(MPIScheduler::state.communicator, 1);
    }
}

// ==========================================
// Function: Write a raw test catalog
// Method: Use binary mode to preserve CRLF and unterminated final records.
// ==========================================
void writeFixture(const fs::path& path, const std::string& content) {
    fs::create_directories(path.parent_path());
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    output << content;
    output.close();
    require(output.good(), "cannot write fixture " + path.string());
}

// ==========================================
// Function: Load complete published tiles for byte comparison
// Method: Require a clean result directory and retain exact names and contents.
// ==========================================
std::map<std::string, std::string> readTiles(const fs::path& directory) {
    std::map<std::string, std::string> tiles;
    for (const auto& entry : fs::directory_iterator(directory)) {
        require(entry.is_regular_file() && entry.path().extension() == ".dat",
                "unexpected output after publication: " + entry.path().string());
        std::ifstream input(entry.path(), std::ios::binary);
        require(input.is_open(), "cannot open tile " + entry.path().string());
        std::ostringstream bytes;
        bytes << input.rdbuf();
        tiles.emplace(entry.path().filename().string(), bytes.str());
    }
    return tiles;
}

// ==========================================
// Function: Build an expected extcat tile filename
// Method: Use the downstream one-degree naming contract for the expected coordinates.
// ==========================================
std::string tileName(int ra, int dec) {
    return CatalogTileNaming::tileFilename(ExtCatConfig::SOURCE_CAT_TILE_PREFIX, ra, dec);
}

}  // namespace

// ==========================================
// Function: Verify extcat reading strategies and MPI tile merging
// Method: Exercise ordered projection, repeated flushes, mixed delimiters,
//         exact and ULP duplicates, and transactional publication.
// ==========================================
int main(int argc, char** argv) {
    MPIScheduler::init(argc, argv);
    const bool leader = MPIScheduler::state.rank == 0;
    std::string root_path;
    if (leader) {
        root_path = (fs::temp_directory_path() / ("fq_extcat_"
            + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    }
    std::string error;
    require(MPIUtils::broadcastString(root_path, 0, error), error);
    const fs::path root(root_path);
    const fs::path input = root / "raw";
    const std::string header = "# flux ra dec\n";
    const std::string long_value(173, 'x');
    if (leader) {
        writeFixture(input / "a.csv", "# id,ra,dec,flux\r\n"
                     "a,10.1,-1.2,first\r\n# comment\r\n\r\n"
                     "bad,not-ra,-1.2,skip\r\n"
                     "duplicate,10.1,-1.2,second-exact\r\n"
                     "near,15.250000000000002,0.4,larger-key\r\n"
                     "edge,180,10.25,larger-ra-tile\r\n"
                     "edge,40.25,20,larger-dec-tile\r\n"
                     "edge,25,35,larger-diagonal-tile\r\n"
                     "b,10.4,-1.7,second\r\n"
                     "c,11.5,0.1,third\r\n"
                     "d,10.5,-1.9," + long_value);
        writeFixture(input / "nested" / "b.tsv", "# id\tra\tdec\tflux\n"
                     "duplicate\t10.1\t-1.2\tthird-exact\n"
                     "near\t15.25\t0.4\tsmaller-key\n"
                     "edge\t179.99999999999997\t10.25\tsmaller-ra-tile\n"
                     "edge\t40.25\t19.999999999999996\tsmaller-dec-tile\n"
                     "edge\t24.999999999999996\t34.999999999999993\tsmaller-diagonal-tile\n"
                     "a\t10.8\t-1.1\tfourth\n"
                     "b\t360\t90\tpole\n"
                     "c\t11.1\t0.3\tfifth");
        writeFixture(root / "single" / "one.csv", "# id,ra,dec,flux\n"
                     "a,10.1,-1.2,only");
    }
    MPIScheduler::barrier();

    ProcessExtcat::Config config;
    config.input_directory = input;
    config.use_explicit_columns = true;
    config.input_columns = {3, 1, 2};
    config.expected_output_columns = 3;
    config.chunk_bytes = 40;
    config.malformed_policy = ProcessExtcat::MalformedPolicy::Skip;
    const std::map<std::string, std::string> expected = {
        {tileName(10, -2), header + "first 10.1 -1.2\nsecond 10.4 -1.7\n"
                        + long_value + " 10.5 -1.9\nfourth 10.8 -1.1\n"},
        {tileName(11, 0), header + "third 11.5 0.1\nfifth 11.1 0.3\n"},
        {tileName(0, 89), header + "pole 360 90\n"},
        {tileName(15, 0), header + "smaller-key 15.25 0.4\n"},
        {tileName(179, 10), header + "smaller-ra-tile 179.99999999999997 10.25\n"},
        {tileName(40, 19), header + "smaller-dec-tile 40.25 19.999999999999996\n"},
        {tileName(24, 34), header + "smaller-diagonal-tile 24.999999999999996 34.999999999999993\n"},
    };
    for (const auto strategy : {ProcessExtcat::ReadStrategy::ByteRanges,
                                ProcessExtcat::ReadStrategy::WholeFiles}) {
        config.read_strategy = strategy;
        config.output_directory = root / ("tiles_" + std::to_string(static_cast<int>(strategy)));
        require(process_extcat(config) == 0, "catalog tiling failed");
        if (leader) {
            require(readTiles(config.output_directory) == expected, "tile names, bytes, or row order differ");
        }
    }

    auto projected = config;
    projected.output_directory = root / "flux_only";
    projected.input_columns = {3};
    projected.expected_output_columns = 1;
    require(process_extcat(projected) == 0, "tiling a projection without coordinates failed");
    if (leader) {
        const auto tiles = readTiles(projected.output_directory);
        require(tiles.size() == expected.size()
                && tiles.at(tileName(10, -2)) == "# flux\nfirst\nsecond\n" + long_value + "\nfourth\n"
                && tiles.at(tileName(179, 10)) == "# flux\nsmaller-ra-tile\n",
                "deduplication depended on projected coordinate columns");
    }

    config.malformed_policy = ProcessExtcat::MalformedPolicy::Fail;
    config.existing_policy = ProcessExtcat::ExistingPolicy::Overwrite;
    require(process_extcat(config) == 1, "bad row must fail the read phase");
    if (leader) {
        require(readTiles(config.output_directory) == expected, "failed read changed published tiles");
    }

    config.input_directory = root / "single";
    require(process_extcat(config) == 0, "single input or single merge task failed");
    if (leader) {
        require(readTiles(config.output_directory) == std::map<std::string, std::string>{
            {tileName(10, -2), header + "only 10.1 -1.2\n"}}, "overwrite left stale or malformed tiles");
        fs::remove_all(root);
        std::cout << "ExtCatProcessTest passed\n";
    }
    MPIScheduler::finalize();
    return 0;
}
