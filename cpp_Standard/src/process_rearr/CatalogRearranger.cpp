#include "process_rearr/CatalogRearranger.hpp"

#include "ProcessRearrConfig.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ProcessRearr {
namespace {

// ==========================================
// Function: Convert one catalog token to a finite double
// Method: Use strtod with full-token and range checks so NaN, infinity,
//         overflow, suffixes, and empty values are rejected uniformly.
// ==========================================
bool parseFiniteDouble(const std::string& token, double& value) {
    errno = 0;
    char* end = nullptr;
    const double parsed = std::strtod(token.c_str(), &end);
    if (token.empty() || end != token.c_str() + token.size()
        || errno == ERANGE || !std::isfinite(parsed)) {
        return false;
    }
    value = parsed;
    return true;
}

// ==========================================
// Function: Compare two populated sky tiles along a k-d split dimension
// Method: Tile centers increase strictly with their bin index. The flat
//         index is already in Dec/RA order. For RA/Dec compare the RA bin
//         first and keep the same flat index to break ties.
// ==========================================
bool tileLess(int left, int right, int dimension) {
    if (dimension != 0) {
        const int left_ra = left % ProcessRearrConfig::RA_BIN_COUNT;
        const int right_ra = right % ProcessRearrConfig::RA_BIN_COUNT;
        if (left_ra != right_ra) return left_ra < right_ra;
    }
    return left < right;
}

// ==========================================
// Function: Recursively assign active tiles to weighted k-d partitions
// Method: Sort the current slice, split k into floor(k/2) and the remainder,
//         then choose the closest cumulative-weight boundary before recursing.
// ==========================================
void partitionRecursive(const std::vector<int>& tile_ids,
                        const std::vector<std::uint64_t>& weights,
                        std::vector<int>& order,
                        std::size_t left,
                        std::size_t right,
                        std::size_t partition_count,
                        int dimension,
                        int first_partition,
                        std::vector<int>& active_partitions) {
    if (left > right) {
        return;
    }
    if (partition_count <= 1 || left >= right) {
        for (std::size_t index = left; index <= right; ++index) {
            active_partitions[order[index]] = first_partition;
        }
        return;
    }

    std::sort(order.begin() + static_cast<std::ptrdiff_t>(left),
              order.begin() + static_cast<std::ptrdiff_t>(right + 1),
              [&](std::size_t first, std::size_t second) {
                  return tileLess(tile_ids[first], tile_ids[second], dimension);
              });

    long double total_weight = 0.0L;
    for (std::size_t index = left; index <= right; ++index) {
        total_weight += static_cast<long double>(weights[order[index]]);
    }

    const std::size_t left_partition_count = partition_count / 2;
    const std::size_t right_partition_count =
        partition_count - left_partition_count;
    const long double target_weight =
        total_weight * static_cast<long double>(left_partition_count)
        / static_cast<long double>(partition_count);

    long double running_weight = 0.0L;
    std::size_t middle = left;
    for (std::size_t index = left; index < right; ++index) {
        const long double previous_weight = running_weight;
        running_weight +=
            static_cast<long double>(weights[order[index]]);
        if (running_weight >= target_weight) {
            if (index > left
                && std::fabs(previous_weight - target_weight)
                       < std::fabs(running_weight - target_weight)) {
                middle = index - 1;
            } else {
                middle = index;
            }
            break;
        }
        middle = index;
    }

    partitionRecursive(tile_ids, weights, order, left, middle,
                       left_partition_count, 1 - dimension, first_partition,
                       active_partitions);
    partitionRecursive(tile_ids, weights, order, middle + 1, right,
                       right_partition_count, 1 - dimension,
                       first_partition + static_cast<int>(left_partition_count),
                       active_partitions);
}

}  // namespace

// ==========================================
// Function: Append one validated catalog row
// Method: Reserve storage once per page. Existing pages remain in place
//         across exposures, including the last partial page.
// ==========================================
void CatalogRows::append(const std::vector<double>& values) {
    if (!columns_ || columns_ != values.size() || received_ || released_)
        throw std::logic_error("invalid width or layout for catalog append");
    if (rows_ % pageRows == 0) {
        pages_.emplace_back();
        auto& page = pages_.back();
        if (columns_ > page.max_size() / pageRows)
            throw std::length_error("catalog page exceeds addressable memory");
        page.reserve(columns_ * pageRows);
    }
    auto& page = pages_.back();
    page.insert(page.end(), values.begin(), values.end());
    ++rows_;
}

// ==========================================
// Function: Allocate the exact receive extent for MPI_Alltoallv
// Method: Each receive span is filled by MPI before the table is consumed.
//         Avoid touching all destination pages while local rows are live.
// ==========================================
double* CatalogRows::prepareReceive(std::size_t rows) {
    if (!columns_ || rows > std::vector<double>().max_size() / columns_)
        throw std::length_error("catalog receive exceeds addressable memory");
    pages_.clear();
    received_.reset(rows ? new double[rows * columns_] : nullptr);
    rows_ = rows;
    released_ = 0;
    return received_.get();
}

// ==========================================
// Function: Release fully packed pages of local input
// Method: Consume rows in order. Keep later page offsets stable, including
//         the last partial page until its final row has been read.
// ==========================================
void CatalogRows::releaseBefore(std::size_t row) {
    const auto end = row >= rows_ ? pages_.size() : row / pageRows;
    while (released_ < end) std::vector<double>().swap(pages_[released_++]);
}

// ==========================================
// Function: Parse one complete numeric _all.cat row
// Method: Require exactly the configured number of finite numeric tokens and
//         retain double precision for MPI redistribution and output.
// ==========================================
bool parseCatalogRow(const std::string& line,
                     std::size_t column_count,
                     std::vector<double>& values,
                     std::string& error) {
    if (column_count == 0) {
        error = "catalog row width must be positive";
        return false;
    }

    std::istringstream input(line);
    std::vector<double> parsed_values;
    parsed_values.reserve(column_count);
    for (std::size_t column = 0; column < column_count; ++column) {
        std::string token;
        if (!(input >> token)) {
            error = "catalog row has fewer than " + std::to_string(column_count)
                    + " columns";
            return false;
        }
        double value = 0.0;
        if (!parseFiniteDouble(token, value)) {
            error = "catalog row column " + std::to_string(column + 1)
                    + " is not a finite number";
            return false;
        }
        parsed_values.push_back(value);
    }

    std::string extra;
    if (input >> extra) {
        error = "catalog row has more than " + std::to_string(column_count)
                + " columns";
        return false;
    }

    values = std::move(parsed_values);
    error.clear();
    return true;
}

// ==========================================
// Function: Map one celestial coordinate to the legacy full-sky grid
// Method: Apply the F77 single-step RA wrap, pole clamping, floor-based
//         0.1-degree bins, and final integer bounds checks.
// ==========================================
bool skyTileIndex(double ra,
                  double dec,
                  std::size_t& tile_index,
                  std::string& error) {
    if (!std::isfinite(ra) || !std::isfinite(dec)) {
        error = "RA and Dec must be finite";
        return false;
    }

    if (ra >= 360.0) {
        ra -= 360.0;
    }
    if (ra < 0.0) {
        ra += 360.0;
    }
    if (dec >= 90.0) {
        dec = 89.999;
    }
    if (dec < -90.0) {
        dec = -90.0;
    }

    const double bins_per_degree = 1.0 / ProcessRearrConfig::SKY_GRID_DEGREES;
    int dec_bin = static_cast<int>(std::floor(dec * bins_per_degree));
    // Clamp before converting a finite but extremely large coordinate to int.
    const int ra_bin = static_cast<int>(std::clamp(std::floor(ra * bins_per_degree), 0.0,
                              static_cast<double>(ProcessRearrConfig::RA_BIN_COUNT - 1)));
    dec_bin = std::clamp(dec_bin, -900, 899);
    tile_index = static_cast<std::size_t>(dec_bin + 900)
                     * ProcessRearrConfig::RA_BIN_COUNT
                 + static_cast<std::size_t>(ra_bin);
    error.clear();
    return true;
}

// ==========================================
// Function: Choose the requested number of target subcatalogs
// Method: Compute ceil(total rows / target rows), with one empty partition for
//         an otherwise valid header-only input set.
// ==========================================
std::size_t partitionCount(std::uint64_t total_rows) {
    static_assert(ProcessRearrConfig::TARGET_SUBCAT_ROWS > 0,
                  "TARGET_SUBCAT_ROWS must be positive");
    if (total_rows == 0) {
        return 1;
    }
    return static_cast<std::size_t>(
        1 + (total_rows - 1) / ProcessRearrConfig::TARGET_SUBCAT_ROWS);
}

// ==========================================
// Function: Assign populated sky tiles to deterministic k-d partitions
// Method: Alternate Dec/RA sorting and split cumulative tile weight nearest
//         the proportional target used by the F77 recursive bisection.
// ==========================================
bool buildTilePartitions(const std::vector<int>& tile_ids,
                         const std::vector<std::uint64_t>& tile_counts,
                         std::size_t partition_count,
                         std::vector<int>& tile_partitions,
                         std::string& error) {
    if (tile_ids.size() != tile_counts.size()
        || partition_count == 0
        || partition_count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        error = "invalid tile counts or partition count";
        return false;
    }
    int previous = -1;
    for (std::size_t i = 0; i < tile_ids.size(); ++i) {
        if (tile_ids[i] <= previous || static_cast<std::size_t>(tile_ids[i]) >= ProcessRearrConfig::SKY_TILE_COUNT
            || tile_counts[i] == 0) {
            error = "expected ordered, unique, populated sky tiles";
            return false;
        }
        previous = tile_ids[i];
    }
    tile_partitions.assign(tile_ids.size(), 0);
    if (!tile_ids.empty()) {
        std::vector<int> order(tile_ids.size());
        std::iota(order.begin(), order.end(), 0);
        partitionRecursive(tile_ids, tile_counts, order, 0, tile_ids.size() - 1,
                           partition_count, 0, 1, tile_partitions);
    }
    error.clear();
    return true;
}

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
                    std::vector<std::size_t>& row_indices) {
    if (ra_column >= row_values.columns() || dec_column >= row_values.columns()) {
        return;
    }
    const std::size_t row_count = row_values.size();
    if (source_exposures.size() < row_count || source_rows.size() < row_count) {
        return;
    }

    std::sort(row_indices.begin(), row_indices.end(),
              [&](std::size_t first, std::size_t second) {
                  const double first_dec = row_values[first][dec_column];
                  const double second_dec = row_values[second][dec_column];
                  if (first_dec != second_dec) {
                      return first_dec < second_dec;
                  }
                  const double first_ra = row_values[first][ra_column];
                  const double second_ra = row_values[second][ra_column];
                  if (first_ra != second_ra) {
                      return first_ra < second_ra;
                  }
                  if (source_exposures[first] != source_exposures[second]) {
                      return source_exposures[first] < source_exposures[second];
                  }
                  if (source_rows[first] != source_rows[second]) {
                      return source_rows[first] < source_rows[second];
                  }
                  return first < second;
              });
}

}  // namespace ProcessRearr
