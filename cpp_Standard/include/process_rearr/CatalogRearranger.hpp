#ifndef PROCESS_REARR_CATALOG_REARRANGER_HPP
#define PROCESS_REARR_CATALOG_REARRANGER_HPP

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ProcessRearr {

// ==========================================
// Class: Own numeric catalog rows during reading and redistribution
// Method: Append to fixed-size pages so growth never copies existing rows.
//         MPI receives use one exact-size contiguous allocation. Both layouts
//         expose the same row pointers to the partition sorter and writer.
// ==========================================
class CatalogRows {
public:
    // ==========================================
    // Function: Start an empty row store of fixed width
    // Method: Defer allocation until the first append or collective receive.
    // ==========================================
    explicit CatalogRows(std::size_t columns) : columns_(columns) {}
    void append(const std::vector<double>& values);
    double* prepareReceive(std::size_t rows);
    void releaseBefore(std::size_t row);
    static constexpr std::size_t pageRows = 4096;
    // ==========================================
    // Function: Expose the two dimensions of the logical catalogue
    // Method: Row count includes indices whose sending pages have been released.
    // ==========================================
    std::size_t size() const { return rows_; }
    std::size_t columns() const { return columns_; }
    // ==========================================
    // Function: Locate an unreleased row without materializing a copy
    // Method: Use the flat receive array or split the row index into page and offset.
    // ==========================================
    const double* operator[](std::size_t row) const {
        if (received_) return received_.get() + row * columns_;
        return pages_[row / pageRows].data() + (row % pageRows) * columns_;
    }

private:
    std::size_t released_ = 0;
    std::unique_ptr<double[]> received_;
    std::size_t columns_;
    std::size_t rows_ = 0;
    std::vector<std::vector<double>> pages_;
};

// ==========================================
// Function: Parse one complete numeric _all.cat row
// Method: Require exactly the configured number of finite numeric tokens and
//         retain double precision for MPI redistribution and output.
// ==========================================
bool parseCatalogRow(const std::string& line,
                     std::size_t column_count,
                     std::vector<double>& values,
                     std::string& error);

// ==========================================
// Function: Map one celestial coordinate to the legacy full-sky grid
// Method: Apply the F77 single-step RA wrap, pole clamping, floor-based
//         0.1-degree bins, and final integer bounds checks.
// ==========================================
bool skyTileIndex(double ra,
                  double dec,
                  std::size_t& tile_index,
                  std::string& error);

// ==========================================
// Function: Choose the requested number of target subcatalogs
// Method: Compute ceil(total rows / target rows), with one empty partition for
//         an otherwise valid header-only input set.
// ==========================================
std::size_t partitionCount(std::uint64_t total_rows);

// ==========================================
// Function: Assign populated sky tiles to deterministic k-d partitions
// Method: Split the sorted occupied tile IDs with their global weights.
//         Return one assignment per occupied tile, in the same order.
// ==========================================
bool buildTilePartitions(const std::vector<int>& tile_ids,
                         const std::vector<std::uint64_t>& tile_counts,
                         std::size_t partition_count,
                         std::vector<int>& tile_partitions,
                         std::string& error);

// ==========================================
// Function: Sort selected catalog rows by celestial position
// Method: Order by Dec then RA, using exposure and source-row keys only to make
//         equal-coordinate output deterministic across MPI process counts.
// ==========================================
void sortRowIndices(const CatalogRows& row_values,
                    std::size_t ra_column,
                    std::size_t dec_column,
                    const std::vector<std::uint64_t>& source_exposures,
                    const std::vector<std::uint64_t>& source_rows,
                    std::vector<std::size_t>& row_indices);

}  // namespace ProcessRearr

#endif  // PROCESS_REARR_CATALOG_REARRANGER_HPP
