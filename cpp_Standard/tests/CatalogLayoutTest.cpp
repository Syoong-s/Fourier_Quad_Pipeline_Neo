#include "CatalogLayout.hpp"
#include "LensingConfig.hpp"
#include "general/NumericRow.hpp"
#include "process_fd/FDMagnitudeSelector.hpp"
#include "process_fd/ShearCatalogReader.hpp"
#include "process_main/ExternalCatalogReader.hpp"
#include "process_rearr/CatalogRearranger.hpp"

#include <cstdio>
#include <cstring>
#include <iomanip>
#include <limits>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// ==========================================
// Function: Record one test expectation
// Method: Count failures and print only violated invariants for concise test output.
// ==========================================
void expect(bool condition, const std::string& message, int& failures) {
    if (!condition) {
        std::cerr << "FAIL: " << message << '\n';
        ++failures;
    }
}

// ==========================================
// Function: Create explicit projection options
// Method: Start from production defaults and replace only projection controls.
// ==========================================
RuntimeConfig projectionOptions(
    std::vector<std::size_t> columns) {
    RuntimeConfig options = makeDefaultRuntimeConfig();
    options.extcat.use_explicit_columns = true;
    options.extcat.input_columns_one_based = std::move(columns);
    return options;
}

// ==========================================
// Function: Build one whitespace-delimited numeric row
// Method: Emit a deterministic sequence with exactly the requested number of columns.
// ==========================================
std::string numericRow(std::size_t columns) {
    std::ostringstream output;
    for (std::size_t column = 0; column < columns; ++column) {
        if (column != 0) {
            output << ' ';
        }
        output << column + 1;
    }
    return output.str();
}

// ==========================================
// Function: Build one numeric row from explicit values
// Method: Preserve the supplied order for synthetic FD reader coverage.
// ==========================================
std::string numericRow(const std::vector<float>& values) {
    std::ostringstream output;
    for (std::size_t column = 0; column < values.size(); ++column) {
        if (column != 0) {
            output << ' ';
        }
        output << values[column];
    }
    return output.str();
}

// ==========================================
// Function: Mark every configured magnitude as absent
// Method: Apply the raw one-based zero sentinel to all five extcat fields.
// ==========================================
void clearMagnitudeColumns(RuntimeConfig& options) {
    options.extcat.mag_g_column_one_based = 0;
    options.extcat.mag_r_column_one_based = 0;
    options.extcat.mag_i_column_one_based = 0;
    options.extcat.mag_z_column_one_based = 0;
    options.extcat.mag_y_column_one_based = 0;
}

// ==========================================
// Function: Verify the default pass-through schema
// Method: Check the 18 + 2 + 25 contract and its terminal source field.
// ==========================================
void testDefaultLayout(int& failures) {
    RuntimeConfig options = makeDefaultRuntimeConfig();
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "default layout should resolve: " + error, failures);
    expect(layout.external_columns == 18, "legacy external width should be 18",
           failures);
    expect(layout.expo == 18, "default exposure index should be 18", failures);
    expect(layout.ccd == 19, "default CCD index should be 19", failures);
    expect(layout.source_base == 20, "default source base should be 20",
           failures);
    expect(layout.source_columns == 25,
           "process_main suffix should contain 25 fields", failures);
    expect(layout.all_columns == 45, "default row width should be 45", failures);
    expect(layout.source.chi2 == 44, "default chi2 index should be 44", failures);
    expect(PipelineCatalog::describeCatalogLayout(layout).find("all_columns=45")
               != std::string::npos,
           "layout description should contain the total width", failures);
}

// ==========================================
// Function: Verify a compact pass-through schema with every magnitude present
// Method: Place all eight named fields in an eight-column raw catalog.
// ==========================================
void testCompactPassThroughLayout(int& failures) {
    RuntimeConfig options = makeDefaultRuntimeConfig();
    options.extcat.total_columns = 8;
    options.extcat.ra_column_one_based = 1;
    options.extcat.dec_column_one_based = 2;
    options.extcat.mag_g_column_one_based = 3;
    options.extcat.mag_r_column_one_based = 4;
    options.extcat.mag_i_column_one_based = 5;
    options.extcat.mag_z_column_one_based = 6;
    options.extcat.mag_y_column_one_based = 7;
    options.extcat.zp_column_one_based = 8;

    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "compact pass-through layout should resolve: " + error, failures);
    expect(layout.external_columns == 8,
           "compact pass-through external width should be 8", failures);
    expect(layout.expo == 8 && layout.ccd == 9 && layout.source_base == 10,
           "compact pass-through exposure/CCD/source offsets should be 8/9/10",
           failures);
    expect(layout.all_columns == 35,
           "compact pass-through row width should be 35", failures);
    expect(layout.external.ra == 0 && layout.external.dec == 1
               && layout.external.mag_g == std::size_t{2}
               && layout.external.mag_r == std::size_t{3}
               && layout.external.mag_i == std::size_t{4}
               && layout.external.mag_z == std::size_t{5}
               && layout.external.mag_y == std::size_t{6}
               && layout.external.zp == 7,
           "compact pass-through fields should map to indices 0 through 7",
           failures);
}

// ==========================================
// Function: Verify the minimal mandatory pass-through schema
// Method: Keep only RA/Dec/ZP named in three physical columns and mark every
//         magnitude absent through the raw zero sentinel.
// ==========================================
void testRequiredOnlyPassThroughLayout(int& failures) {
    RuntimeConfig options = makeDefaultRuntimeConfig();
    options.extcat.total_columns = 3;
    options.extcat.ra_column_one_based = 1;
    options.extcat.dec_column_one_based = 2;
    options.extcat.zp_column_one_based = 3;
    clearMagnitudeColumns(options);

    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "RA/Dec/ZP-only pass-through layout should resolve: " + error,
           failures);
    expect(layout.external_columns == 3 && layout.expo == 3
               && layout.ccd == 4 && layout.source_base == 5
               && layout.all_columns == 30,
           "required-only layout should derive 3 + 2 + 25 columns", failures);
    expect(!layout.external.mag_g.has_value()
               && !layout.external.mag_r.has_value()
               && !layout.external.mag_i.has_value()
               && !layout.external.mag_z.has_value()
               && !layout.external.mag_y.has_value(),
           "all five magnitudes should be absent", failures);
    expect(PipelineCatalog::describeCatalogLayout(layout).find(
               "external_mag_i=none") != std::string::npos,
           "layout description should print none for an absent magnitude",
           failures);
}

// ==========================================
// Function: Verify ordered required-field projection
// Method: Project only the eight named fields in canonical order and check offsets.
// ==========================================
void testOrderedProjection(int& failures) {
    RuntimeConfig options = projectionOptions(
        {5, 6, 7, 9, 11, 13, 15, 17});
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "ordered projection should resolve: " + error, failures);
    expect(layout.external_columns == 8,
           "ordered projection external width should be 8", failures);
    expect(layout.expo == 8, "ordered projection exposure index should be 8",
           failures);
    expect(layout.ccd == 9 && layout.source_base == 10,
           "ordered projection CCD/source offsets should be 9/10", failures);
    expect(layout.all_columns == 35,
           "ordered projection row width should be 35", failures);
    expect(layout.external.ra == 0 && layout.external.dec == 1
               && layout.external.zp == 7,
           "ordered projection should map RA/Dec/ZP to 0/1/7", failures);
}

// ==========================================
// Function: Verify reordered projection and reader consumption
// Method: Move ZP/RA/Dec to the first columns and parse their effective positions.
// ==========================================
void testReorderedProjection(int& failures) {
    RuntimeConfig options = projectionOptions(
        {17, 5, 6, 7, 9, 11, 13, 15});
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "reordered projection should resolve: " + error, failures);
    expect(layout.external.zp == 0 && layout.external.ra == 1
               && layout.external.dec == 2,
           "reordered projection should map ZP/RA/Dec to 0/1/2", failures);
    expect(layout.external.mag_g == std::size_t{3}
               && layout.external.mag_r == std::size_t{4}
               && layout.external.mag_i == std::size_t{5}
               && layout.external.mag_z == std::size_t{6}
               && layout.external.mag_y == std::size_t{7},
           "reordered projection should map FD magnitudes to 3/4/5/6/7",
           failures);
    expect(ExternalCatalogReader::configure(layout, error),
           "reader should consume reordered layout: " + error, failures);

    ExternalCatalogReader::Record record;
    expect(ExternalCatalogReader::parseRecord("0.75 123.25 -45.5", record),
           "reader should parse the reordered leading fields", failures);
    expect(std::fabs(record.zp - 0.75) < 1.0e-12
               && std::fabs(record.ra - 123.25) < 1.0e-12
               && std::fabs(record.dec + 45.5) < 1.0e-12,
           "reader should assign reordered ZP/RA/Dec values correctly", failures);
    expect(ExternalCatalogReader::parseRecord("\t+0.75 0x1.edp6 -45.5\r trailing", record)
               && record.zp == 0.75 && record.ra == 123.25 && record.dec == -45.5,
           "valid alternate syntax or unselected text lost", failures);
    for (const char* invalid : {"1 20", "1 20 -3x", "1 -inf 2", "1 3 NaN", "1e-350 10 20"}) {
        expect(!ExternalCatalogReader::parseRecord(invalid, record)
                   && record.zp == 0.75 && record.ra == 123.25 && record.dec == -45.5,
               "invalid external row replaced a prior record", failures);
    }
}

// ==========================================
// Function: Verify extra physical columns remain unmodeled
// Method: Retain unrelated projected fields while resolving only eight named positions.
// ==========================================
void testExtraUnmodeledColumns(int& failures) {
    RuntimeConfig options = projectionOptions(
        {17, 5, 6, 1, 7, 8, 9, 11, 13, 15});
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "projection with extra unmodeled columns should resolve: " + error,
           failures);
    expect(layout.external_columns == 10 && layout.all_columns == 37,
           "extra fields should affect width but require no layout members",
           failures);
    expect(layout.external.zp == 0 && layout.external.ra == 1
               && layout.external.dec == 2
               && layout.external.mag_g == std::size_t{4}
               && layout.external.mag_r == std::size_t{6}
               && layout.external.mag_i == std::size_t{7}
               && layout.external.mag_z == std::size_t{8}
               && layout.external.mag_y == std::size_t{9},
           "named fields should skip over unmodeled projected columns", failures);
}

// ==========================================
// Function: Verify required and optional projection rules
// Method: Permit missing magnitudes while rejecting missing mandatory fields,
//         duplicate raw identities, and overlap among present named fields.
// ==========================================
void testProjectionRules(int& failures) {
    PipelineCatalog::CatalogLayout layout;
    std::string error;

    RuntimeConfig missing_ra = projectionOptions(
        {6, 7, 9, 11, 13, 15, 17});
    expect(!PipelineCatalog::resolveCatalogLayout(missing_ra, layout, error),
           "projection missing RA should fail", failures);

    RuntimeConfig missing_zp = projectionOptions(
        {5, 6, 7, 9, 11, 13, 15});
    expect(!PipelineCatalog::resolveCatalogLayout(missing_zp, layout, error),
           "projection missing ZP should fail", failures);

    RuntimeConfig missing_mag_i = projectionOptions(
        {17, 5, 6, 13});
    expect(PipelineCatalog::resolveCatalogLayout(missing_mag_i, layout, error),
           "projection missing optional mag_i should resolve: " + error,
           failures);
    expect(!layout.external.mag_i.has_value()
               && layout.external.mag_z == std::size_t{3},
           "projection omission should mark mag_i absent and retain mag_z",
           failures);

    RuntimeConfig duplicate = projectionOptions(
        {5, 6, 7, 9, 11, 11, 13, 15, 17});
    expect(!PipelineCatalog::resolveCatalogLayout(duplicate, layout, error),
           "projection with duplicate raw columns should fail", failures);

    RuntimeConfig overlap = makeDefaultRuntimeConfig();
    overlap.extcat.mag_g_column_one_based =
        overlap.extcat.ra_column_one_based;
    expect(!PipelineCatalog::resolveCatalogLayout(overlap, layout, error),
           "two required meanings assigned to one raw column should fail",
           failures);
}

// ==========================================
// Function: Verify deterministic FD magnitude fallback
// Method: Remove available bands one at a time and require i-z-r-g-y priority,
//         followed by an explicit failure when no magnitude remains.
// ==========================================
void testFdMagnitudeSelection(int& failures) {
    RuntimeConfig options = makeDefaultRuntimeConfig();
    PipelineCatalog::CatalogLayout layout;
    ProcessFD::MagnitudeSelection selection;
    std::string error;

    const auto expect_band = [&](const std::string& expected) {
        expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
               "magnitude-selection layout should resolve: " + error,
               failures);
        expect(ProcessFD::selectMagnitude(layout, selection, error),
               "FD magnitude selection should succeed: " + error, failures);
        expect(selection.band == expected,
               "FD should select " + expected + " band", failures);
    };

    expect_band("i");
    options.extcat.mag_i_column_one_based = 0;
    expect_band("z");
    options.extcat.mag_z_column_one_based = 0;
    expect_band("r");
    options.extcat.mag_r_column_one_based = 0;
    expect_band("g");
    options.extcat.mag_g_column_one_based = 0;
    expect_band("y");
    options.extcat.mag_y_column_one_based = 0;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "layout without magnitudes should remain valid: " + error,
           failures);
    expect(!ProcessFD::selectMagnitude(layout, selection, error),
           "FD magnitude selection should fail when every band is absent",
           failures);
    expect(error.find("requires at least one external magnitude")
               != std::string::npos,
           "no-magnitude failure should explain the FD requirement", failures);
}

// ==========================================
// Function: Verify the selected fallback band drives FD catalog ingestion
// Method: Omit i, retain an out-of-range g and valid z, select z by priority,
//         then require the reader to accept and store the z magnitude.
// ==========================================
void testSelectedMagnitudeReader(int& failures) {
    RuntimeConfig options = projectionOptions(
        {17, 5, 6, 7, 13});
    PipelineCatalog::CatalogLayout layout;
    ProcessFD::MagnitudeSelection selection;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "selected-magnitude reader layout should resolve: " + error,
           failures);
    expect(ProcessFD::selectMagnitude(layout, selection, error)
               && selection.band == "z",
           "reader test should select z after missing i", failures);

    std::vector<float> row(layout.all_columns, 0.0f);
    row[layout.external.ra] = 10.0f;
    row[layout.external.dec] = 10.0f;
    row[layout.external.zp] = 0.5f;
    row[layout.external.mag_g.value()] = 5.0f;
    row[layout.external.mag_z.value()] = 22.5f;
    row[layout.expo] = 7.0f;
    row[layout.ccd] = 1.0f;
    row[layout.source.pixx] = 1000.0f;
    row[layout.source.pixy] = 1000.0f;
    row[layout.source.h_flux] = 100.0f;
    row[layout.source.h_area] = 4.0f;
    row[layout.source.star] = 20.0f;
    row[layout.source.psf] = 1.0f;
    row[layout.source.snr_f] = 10.0f;
    row[layout.source.ra] = 10.0f;
    row[layout.source.dec] = 10.0f;
    row[layout.source.g1] = 0.1f;
    row[layout.source.g2] = 0.1f;
    row[layout.source.de] = 1.0f;
    row[layout.source.imax] = 10.0f;
    row[layout.source.jmax] = 10.0f;
    row[layout.source.flag] = 1.0f;

    const std::string filename =
        "tests/catalog_layout_selected_magnitude.tmp";
    {
        std::ofstream output(filename);
        output << "header\n" << numericRow(row) << '\n';
    }
    FDData data;
    data.reserve(1);
    ShearCatalogReader::readExposure(1, data, {filename}, layout,
                                     selection.column, 0);
    std::remove(filename.c_str());

    expect(data.ng == 1,
           "valid z magnitude should pass even when retained g is out of range",
           failures);
    expect(data.ng == 1 && std::fabs(data.star_mag[0] - 22.5f) < 1.0e-6f,
           "reader should store the selected z magnitude for star-bar use",
           failures);
}

// ==========================================
// Function: Verify exact runtime FD row width parsing
// Method: Accept N columns and reject both N-1 and N+1 rows.
// ==========================================
void testFdRowWidth(int& failures) {
    RuntimeConfig options = projectionOptions(
        {17, 5, 6, 7, 9, 11, 13, 15});
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "row-width test layout should resolve: " + error, failures);
    expect(layout.all_columns == 35,
           "eight-field FD row width should be 35", failures);

    std::vector<float> values;
    expect(ShearCatalogReader::parseCatalogRow(
               numericRow(layout.all_columns), layout.all_columns, values),
           "FD reader should accept the exact runtime row width", failures);
    expect(values.size() == layout.all_columns,
           "accepted FD row should retain every column", failures);
    expect(!ShearCatalogReader::parseCatalogRow(
               numericRow(layout.all_columns - 1), layout.all_columns, values),
           "FD reader should reject a short row", failures);
    expect(!ShearCatalogReader::parseCatalogRow(
               numericRow(layout.all_columns + 1), layout.all_columns, values),
           "FD reader should reject a row with trailing columns", failures);
}

// ==========================================
// Function: Verify compact source schemas through the rearrangement reader
// Method: Resolve external and internal catalogs, retain sky offsets, and
//         require the exact new row width for both forms.
// ==========================================
void testRearrRowWidth(int& failures) {
    static_assert(LensingConfig::shear_cat_ncols == 24,
                  "Stage 7 must publish 24 shear fields");
    static_assert(LensingConfig::expo_cat_ncols == 25,
                  "Stage 10 must append Chi2 as the 25th source field");
    static_assert(LensingConfig::ichi2 == 24,
                  "exposure Chi2 must immediately follow WCS parity");
    RuntimeConfig options = makeDefaultRuntimeConfig();
    PipelineCatalog::CatalogLayout layout;
    std::string error;
    expect(PipelineCatalog::resolveCatalogLayout(options, layout, error),
           "rearr layout should resolve: " + error, failures);
    for (int external : {0, 1}) {
        options.lensing.ext_cat = external;
        PipelineCatalog::RearrCatalogSchema schema;
        expect(PipelineCatalog::resolveRearrCatalogSchema(
                   options, external == 1 ? &layout : nullptr, schema, error),
               "rearr schema should resolve: " + error, failures);
        const std::size_t expected_columns = external == 1 ? 45U : 27U;
        expect(schema.all_columns == expected_columns,
               "rearr schema must track the compact source payload", failures);
        const std::size_t expected_ra = external == 1
            ? layout.external.ra : 2U + LensingConfig::ira;
        const std::size_t expected_dec = external == 1
            ? layout.external.dec : 2U + LensingConfig::idec;
        expect(schema.ra_column == expected_ra && schema.dec_column == expected_dec,
               "rearr sky columns must retain their resolved positions", failures);
        std::vector<double> values;
        expect(ProcessRearr::parseCatalogRow(
                   numericRow(expected_columns), schema.all_columns, values, error),
               "rearr reader should accept the compact row: " + error, failures);
        expect(!ProcessRearr::parseCatalogRow(
                   numericRow(expected_columns + 4), schema.all_columns, values, error),
               "rearr reader should reject surplus source columns", failures);
    }
}

// ==========================================
// Function: Compare buffered decimal I/O to the original catalog parsers
// Method: Check precision boundaries, signed zero, exponents, bad widths and
//         malformed values. Older standard libraries take the stream path.
// ==========================================
void testDecimalIO(int& failures) {
    const std::vector<double> values = {0.0, -0.0, 0.000099999999998, 0.0001,
        -1.0000000005, 1234567890.5, 1e-100, 1e100, 1e200, 0.99999999994};
    std::string text;
    if (NumericRow::tryFormat(values.data(), values.size(), 10, text)) {
        std::ostringstream stream;
        stream << std::setprecision(10);
        for (std::size_t i = 0; i < values.size(); ++i) stream << (i ? " " : "") << values[i];
        expect(text == stream.str() + "\n", "decimal output differs", failures);
        std::vector<double> legacy, parsed;
        std::string error;
        expect(ProcessRearr::parseCatalogRow(text, values.size(), legacy, error)
                   && NumericRow::tryDecimal(text, values.size(), parsed)
                   && std::memcmp(parsed.data(), legacy.data(), values.size()*sizeof(double)) == 0,
               "decimal input differs from rearrangement parser", failures);
    }
    std::vector<float> row, legacy;
    const std::string floats = "\t-0.00  6.99999990e-3  0.10000000149\r\n";
    if (NumericRow::tryDecimal(floats, 3, row, 1.0e30f)) {
        expect(ShearCatalogReader::parseCatalogRow(floats, 3, legacy)
                   && std::memcmp(row.data(), legacy.data(), row.size()*sizeof(float)) == 0,
               "decimal input differs from FD parser", failures);
    }
    for (const char* bad : {"", "1", "1 2 3", "1\t2x", "1e 2", "NaN 2", "0 inf",
                            "1-2", "1e31 1", "1e-150 1", "0x1.8p2 5"}) {
        expect(!NumericRow::tryDecimal(bad, 2, row, 1.0e30f), "bad decimal accepted", failures);
    }
}

}  // namespace

// ==========================================
// Function: Run CatalogLayout regression coverage
// Method: Execute legacy, projection, invalid-schema, reader, and row-width checks.
// ==========================================
int main() {
    int failures = 0;
    std::string store_error;
    expect(RuntimeConfigStore::initialize(
               makeDefaultRuntimeConfig(), store_error),
           "runtime store should initialize for FD reader coverage: " +
               store_error,
           failures);
    testDefaultLayout(failures);
    testCompactPassThroughLayout(failures);
    testRequiredOnlyPassThroughLayout(failures);
    testOrderedProjection(failures);
    testReorderedProjection(failures);
    testExtraUnmodeledColumns(failures);
    testProjectionRules(failures);
    testFdMagnitudeSelection(failures);
    testSelectedMagnitudeReader(failures);
    testFdRowWidth(failures);
    testDecimalIO(failures);
    testRearrRowWidth(failures);

    if (failures != 0) {
        std::cerr << failures << " catalog-layout test(s) failed\n";
        return 1;
    }
    std::cout << "CatalogLayout tests passed\n";
    return 0;
}
