#include "process_main/ExternalCatalogReader.hpp"
#include "general/NumericRow.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <string>

namespace ExternalCatalogReader {
namespace {

// ==========================================
// Structure: Locate the numerical fields consumed from generated catalog rows
// Method: Store one-based positions derived only from the shared runtime layout.
// ==========================================
struct ColumnSelection {
    std::size_t ra_column_one_based = 0;
    std::size_t dec_column_one_based = 0;
    std::size_t zp_column_one_based = 0;
};

struct ReaderState {
    ColumnSelection active_columns;
};

ReaderState state;

// ==========================================
// Function: Convert one selected catalog token to a finite double
// Method: Consume decimals directly from the source string. Retain strtod
//         for leading plus signs, hexadecimal input and range diagnostics.
// ==========================================
bool parseFiniteDouble(const char*& cursor, const char* end, double& value) {
    if (NumericRow::consumeDecimal(cursor, end, value)) return true;
    errno = 0;
    char* next = nullptr;
    const double parsed = std::strtod(cursor, &next);
    if (next == cursor || (next != end && !NumericRow::space(*next))
        || errno == ERANGE || !std::isfinite(parsed)) {
        return false;
    }
    cursor = next;
    value = parsed;
    return true;
}

}  // namespace

// ==========================================
// Function: Configure the numerical external-catalog reader
// Method: Consume and store effective RA, Dec, and ZP positions from the shared layout.
// ==========================================
bool configure(const PipelineCatalog::CatalogLayout& layout,
               std::string& error) {
    if (layout.external_columns == 0
        || layout.external.ra >= layout.external_columns
        || layout.external.dec >= layout.external_columns
        || layout.external.zp >= layout.external_columns) {
        error = "external-catalog reader positions lie outside the shared layout";
        return false;
    }
    if (layout.external.ra == layout.external.dec
        || layout.external.ra == layout.external.zp
        || layout.external.dec == layout.external.zp) {
        error = "external-catalog reader RA, Dec, and ZP positions must be distinct";
        return false;
    }
    state.active_columns.ra_column_one_based = layout.external.ra + 1;
    state.active_columns.dec_column_one_based = layout.external.dec + 1;
    state.active_columns.zp_column_one_based = layout.external.zp + 1;
    error.clear();
    return true;
}

// ==========================================
// Function: Read one external-catalog row at the configured positions
// Method: Scan whitespace-delimited tokens through the highest requested column and convert
//         only RA, Dec, and ZP, allowing arbitrary text in every unselected field.
// ==========================================
bool parseRecord(const std::string& line, Record& record) {
    const std::size_t final_column = std::max(
        state.active_columns.ra_column_one_based,
        std::max(state.active_columns.dec_column_one_based,
                 state.active_columns.zp_column_one_based));
    if (final_column == 0) {
        return false;
    }

    const char* cursor = line.c_str();
    const char* const end = cursor + line.size();
    Record parsed;
    for (std::size_t column = 1; column <= final_column; ++column) {
        while (cursor != end && NumericRow::space(*cursor)) ++cursor;
        if (cursor == end) return false;
        if (column == state.active_columns.ra_column_one_based) {
            if (!parseFiniteDouble(cursor, end, parsed.ra)) return false;
        } else if (column == state.active_columns.dec_column_one_based) {
            if (!parseFiniteDouble(cursor, end, parsed.dec)) return false;
        } else if (column == state.active_columns.zp_column_one_based) {
            if (!parseFiniteDouble(cursor, end, parsed.zp)) return false;
        } else {
            while (cursor != end && !NumericRow::space(*cursor)) ++cursor;
        }
    }
    record = parsed;
    return true;
}

}  // namespace ExternalCatalogReader
