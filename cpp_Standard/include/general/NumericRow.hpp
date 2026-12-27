#pragma once

#include <charconv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace NumericRow {

// ==========================================
// Function: Identify separators in the pipeline's whitespace-delimited rows
// Method: Match the six whitespace characters in the default C locale.
// ==========================================
inline bool space(char c) {
    return c == ' ' || (c >= '\t' && c <= '\r');
}

// ==========================================
// Function: Consume one decimal field at the current cursor
// Method: Preserve the cursor for the caller's original parser on unusual
//         syntax, range errors, non-finite numbers or partial tokens.
// ==========================================
template<typename T>
bool consumeDecimal(const char*& p, const char* end, T& value) {
#if (defined(__GLIBCXX__) && _GLIBCXX_RELEASE >= 11) || defined(_MSC_VER)
    const auto result = std::from_chars(p, end, value);
    if (result.ec != std::errc{} || (result.ptr != end && !space(*result.ptr))
        || !std::isfinite(value)
        || (value != 0 && std::abs(value) < std::numeric_limits<T>::min())) {
        return false;
    }
    p = result.ptr;
    return true;
#else
    // Earlier standard libraries may only implement integer from_chars.
    (void)p;
    (void)end;
    (void)value;
    return false;
#endif
}

// ==========================================
// Function: Parse a plain decimal catalog row into reusable scratch storage
// Method: Read finite normal numbers or zeros with exact column boundaries.
//         On failure the scratch buffer is unspecified. Callers retry their
//         own parser for unusual syntax, range errors and diagnostics.
// ==========================================
template<typename T>
bool tryDecimal(const std::string& line, std::size_t columns,
                std::vector<T>& scratch, T limit = std::numeric_limits<T>::max()) {
    if (columns == 0) return false;
    scratch.resize(columns);
    const char* p = line.data();
    const char* const end = p + line.size();
    for (T& x : scratch) {
        while (p < end && space(*p)) ++p;
        if (p == end || !consumeDecimal(p, end, x) || std::abs(x) > limit) return false;
    }
    while (p < end && space(*p)) ++p;
    return p == end;
}

// ==========================================
// Function: Format a default-float catalog row as one buffered write
// Method: Use general format with the stream's significant-digit precision.
//         Fall back to the configured stream when formatting is unavailable.
// ==========================================
inline bool tryFormat(const double* values, std::size_t columns, int precision,
                      std::string& scratch) {
#if (defined(__GLIBCXX__) && _GLIBCXX_RELEASE >= 11) || defined(_MSC_VER)
    scratch.clear();
    char number[64];
    for (std::size_t j = 0; j < columns; ++j) {
        auto result = std::to_chars(number, number + sizeof(number), values[j],
                                    std::chars_format::general, precision);
        if (result.ec != std::errc{}) return false;
        if (j) scratch.push_back(' ');
        scratch.append(number, result.ptr);
    }
    scratch.push_back('\n');
    return true;
#else
    (void)values;
    (void)columns;
    (void)precision;
    (void)scratch;
    return false;
#endif
}

}  // namespace NumericRow
