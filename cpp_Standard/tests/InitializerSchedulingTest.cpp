#include "../src/process_init/Initializer.cpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

// ==========================================
// Function: Verify deterministic byte-weighted archive scheduling
// Method: Exercise the private production planner with unequal files, metadata
//         failures, tied sizes, and more ranks than jobs.
// ==========================================
int main() {
    namespace fs = std::filesystem;
    const auto root = fs::temp_directory_path() / ("fq_init_schedule_"
        + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(root);
    try {
        std::vector<fs::path> sources;
        for (int size : {100, 1, 100, 1}) {
            const auto path = root / std::to_string(sources.size());
            std::ofstream file(path, std::ios::binary);
            file << std::string(size, 'x');
            sources.push_back(path);
        }
        const auto schedule = fqinit::buildArchiveSchedule(sources, 2);
        if (schedule.job_indices != std::vector<int>{0, 2, 1, 3}
            || schedule.ranks != std::vector<int>{0, 1, 0, 1})
            throw std::runtime_error("large archives were not evenly assigned first");
        const auto serial = fqinit::buildArchiveSchedule(sources, 1);
        if (serial.job_indices != schedule.job_indices
            || serial.ranks != std::vector<int>(sources.size(), 0))
            throw std::runtime_error("single-rank schedule lost jobs");
        sources.push_back(root / "missing");
        const auto sparse = fqinit::buildArchiveSchedule(sources, 8);
        const std::set<int> indices(sparse.job_indices.begin(), sparse.job_indices.end());
        if (indices != std::set<int>{0, 1, 2, 3, 4}
            || sparse.ranks != std::vector<int>{0, 1, 2, 3, 4})
            throw std::runtime_error("metadata failure or idle ranks lost a job");
        const auto empty = fqinit::buildArchiveSchedule({}, 2);
        if (!empty.job_indices.empty() || !empty.ranks.empty())
            throw std::runtime_error("empty input produced jobs");
    } catch (const std::exception& error) {
        fs::remove_all(root);
        std::cerr << error.what() << '\n';
        return 1;
    }
    fs::remove_all(root);
    std::cout << "Initializer scheduling tests passed\n";
    return 0;
}
