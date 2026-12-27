#include "process_main/PSFModel.hpp"
#include "general/NumericRow.hpp"
#include "process_main/EmpiricalPSF.hpp"
#include "process_main/ProcessMainState.hpp"
#include "process_main/PSFModelState.hpp"
#include "process_main/PSFCandidateQuality.hpp"
#include "process_main/PSFStarSelection.hpp"
#include "process_main/PSFMorphology.hpp"
#include "process_main/OutputFile.hpp"
#include "process_main/MPIFailure.hpp"
#include "general/OutputLayout.hpp"
#include "general/MPIScheduler.hpp"
#include "LensingConfig.hpp"
#include "RuntimeConfig.hpp"
#include "process_main/FitsIO.hpp"
#include "process_main/Astrometry.hpp"
#include "general/NumericalRecipes.hpp"
#include "process_main/UniversalUtils.hpp"
#include "process_main/Universalblock.hpp"
#include "process_main/ImageProcessing.hpp"
#include "process_main/ExStar.hpp"
#include "process_main/LinearSolve.hpp"
#include <mpi.h>
#include <Eigen/Dense>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <utility>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <array>
#include <cstddef>
#include <complex>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <unistd.h>

// Extern variables defined elsewhere (e.g. main.cpp)

namespace PSFModel {

    PcaCacheState pca_cache;

    using Internal::ChipPSFState;
    using Internal::CandidatePowerStatus;
    using Internal::ExposurePSFState;

    // Forward declarations of local helper functions
    void readInCandidates(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int& nc, std::vector<std::array<double, 4>>& p_chip, ExposurePSFState& state);
    void starSelection(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);
    void starSelectionF77(int nchip, const std::vector<std::string>& imageFiles,
                          ExposurePSFState& state);
    void applyPressSelection(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);
    void plotStarExpo(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);
    void plotStars(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int nc, const std::vector<std::array<double, 4>>& p_chip, ExposurePSFState& state);
    void saveRescaleFactor(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);
    void makePSFLocalFit(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);
    void makePSFHybrid(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state);

    LinearSolve::SolveStatus itpNormPSF(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, int nx, int ny, std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics,
        std::vector<double>* leverage);
    LinearSolve::SolveStatus interpolatePSF(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics,
        std::vector<double>* leverage);
    void getPSFModel(int ns, int npp, const std::vector<double>& PSF_coe, double xx, double yy, std::vector<float>& modelp, std::vector<float>& model0);
    void getPSFModelVeryLocal(const std::vector<float>& psfmap, double x, double y,
                              std::vector<float>& model, double& dmax,
                              int stride);
    void genPSFFits(std::vector<float>& psfmap, int nums,
                    const std::vector<float>& star,
                    const std::vector<std::array<double, 2>>& posi);

    void getPowerArea(int nx, int ny, const std::vector<float>& power, int& area, float thresh_ratio);
    void getPowerE(int nx, int ny, const std::vector<float>& power, std::array<double, 2>& e, float thresh_ratio);
    void getPowerAll(int nx, int ny, const std::vector<float>& power, std::array<double, 2>& e, double& size, float thresh_ratio);
    void getPSFFWHM(
        const std::vector<float>& power,
        double& FWHM,
        int& star_area);

    // ==========================================
    // Function: Validate one PSF fitting sample
    // Method: Require finite position, shape diagnostics, and every power-spectrum pixel before retaining the star.
    // ==========================================
    static bool isFinitePSFStar(const std::vector<float>& star, std::size_t offset, int pixel_count,
                                double x, double y, double size, double e1, double e2) {
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(size) ||
            !std::isfinite(e1) || !std::isfinite(e2) ||
            offset + static_cast<std::size_t>(pixel_count) > star.size()) {
            return false;
        }
        for (int idx = 0; idx < pixel_count; ++idx) {
            if (!std::isfinite(star[offset + idx])) {
                return false;
            }
        }
        return true;
    }

    // ==========================================
    // Function: Escape arbitrary text for an SVG XML text node
    // Method: Replace all five XML-sensitive characters with entity references.
    // ==========================================
    static std::string escapeSVGText(const std::string& text) {
        std::string escaped;
        escaped.reserve(text.size());
        for (const char character : text) {
            switch (character) {
                case '&': escaped += "&amp;"; break;
                case '<': escaped += "&lt;"; break;
                case '>': escaped += "&gt;"; break;
                case '"': escaped += "&quot;"; break;
                case '\'': escaped += "&apos;"; break;
                default: escaped += character; break;
            }
        }
        return escaped;
    }

    // ==========================================
    // Function: Write one exposure-level integer-area locus SVG diagnostic
    // Method: Render the same-pass two-count histograms, pilot/peak/MAD/elbow
    //         decisions, and final guarded cuts before PRESS rejection.
    // ==========================================
    static void writePSFCountLocusSVG(
        const std::string& dirOutput,
        const std::string& exposure,
        const Internal::PSFCountLocus& locus,
        const Internal::PSFCountLocusDiagnostics& diagnostics) {
        if (!locus.valid || diagnostics.histogram.empty()
            || diagnostics.histogram.size()
                != diagnostics.smoothed_histogram.size()
            || diagnostics.peak_bin < 0
            || diagnostics.peak_bin
                >= static_cast<int>(diagnostics.histogram.size())) {
            return;
        }
        const std::size_t bin_count = diagnostics.histogram.size();
        const int first_count = diagnostics.histogram_first_count;
        const int last_count = diagnostics.histogram_last_count;
        const int expected_bin_count = last_count >= first_count
            ? (last_count - first_count)
                / Internal::PSFCountHistogramBinWidth + 1
            : 0;
        if (expected_bin_count != static_cast<int>(bin_count)
            || !std::isfinite(diagnostics.mad_lower)
            || !std::isfinite(diagnostics.mad_upper)) {
            return;
        }
        const double histogram_lower =
            static_cast<double>(first_count) - 0.5;
        const double histogram_upper =
            static_cast<double>(first_count)
                + static_cast<double>(Internal::PSFCountHistogramBinWidth)
                    * static_cast<double>(bin_count) - 0.5;
        const bool has_left_elbow = diagnostics.left_elbow_bin >= 0
            && diagnostics.left_elbow_bin < static_cast<int>(bin_count);
        const bool has_right_elbow = diagnostics.right_elbow_bin >= 0
            && diagnostics.right_elbow_bin < static_cast<int>(bin_count);
        const double left_elbow_value = has_left_elbow
            ? Internal::psfCountHistogramBinCenter(
                first_count, diagnostics.left_elbow_bin)
            : 0.0;
        const double right_elbow_value = has_right_elbow
            ? Internal::psfCountHistogramBinCenter(
                first_count, diagnostics.right_elbow_bin)
            : 0.0;
        const bool has_gaia_histogram =
            !diagnostics.gaia_histogram.empty()
            && diagnostics.gaia_histogram.size()
                == diagnostics.histogram.size();
        const bool has_minchi_survivor_histogram =
            !diagnostics.minchi_survivor_histogram.empty()
            && diagnostics.minchi_survivor_histogram.size()
                == diagnostics.histogram.size();
        const bool has_selected_group_histogram =
            !diagnostics.selected_group_histogram.empty()
            && diagnostics.selected_group_histogram.size()
                == diagnostics.histogram.size();
        std::ostringstream quantile_range_mode;
        quantile_range_mode << "Q("
                            << LensingConfig::psf_count_zero_mad_quantile
                            << ")-Q("
                            << 1.0 - LensingConfig::psf_count_zero_mad_quantile
                            << ")";

        constexpr double canvas_width = 1200.0;
        constexpr double canvas_height = 1160.0;
        constexpr double plot_left = 90.0;
        constexpr double plot_right = 870.0;
        constexpr double plot_top = 110.0;
        constexpr double plot_bottom = 650.0;
        const double plot_width = plot_right - plot_left;
        const double plot_height = plot_bottom - plot_top;

        double x_min = std::min(diagnostics.pilot_lower, locus.lower);
        double x_max = std::max(diagnostics.pilot_upper, locus.upper);
        x_min = std::min(x_min, histogram_lower);
        x_max = std::max(x_max, histogram_upper);
        x_min = std::min(x_min, diagnostics.pilot_center);
        x_max = std::max(x_max, diagnostics.pilot_center);
        x_min = std::min(x_min, diagnostics.mad_lower);
        x_max = std::max(x_max, diagnostics.mad_upper);
        if (has_left_elbow) x_min = std::min(x_min, left_elbow_value);
        if (has_right_elbow) x_max = std::max(x_max, right_elbow_value);
        if (diagnostics.has_gaia_median) {
            x_min = std::min(x_min, diagnostics.gaia_median);
            x_max = std::max(x_max, diagnostics.gaia_median);
        }
        const double x_padding = std::max((x_max - x_min) * 0.05, 1.0e-9);
        x_min -= x_padding;
        x_max += x_padding;

        double y_max = 0.0;
        for (const double count : diagnostics.histogram) {
            y_max = std::max(y_max, count);
        }
        for (const double count : diagnostics.smoothed_histogram) {
            y_max = std::max(y_max, count);
        }
        if (has_gaia_histogram) {
            for (const double count : diagnostics.gaia_histogram) {
                y_max = std::max(y_max, count);
            }
        }
        if (has_minchi_survivor_histogram) {
            for (const double count : diagnostics.minchi_survivor_histogram) {
                y_max = std::max(y_max, count);
            }
        }
        if (has_selected_group_histogram) {
            for (const double count : diagnostics.selected_group_histogram) {
                y_max = std::max(y_max, count);
            }
        }
        y_max = std::max(1.0, y_max * 1.08);

        const auto mapX = [&](double value) {
            return plot_left + (value - x_min) / (x_max - x_min) * plot_width;
        };
        const auto mapY = [&](double value) {
            return plot_bottom - value / y_max * plot_height;
        };

        const std::string filename = dirOutput + "/" + OutputLayout::STAR_LOCUS_SVG_DIRECTORY + "/"
            + exposure + "_locus.svg";
        MainIO::OutputFile output(filename);
        output << std::fixed << std::setprecision(6);
        output << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
               << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
               << canvas_width << "\" height=\"" << canvas_height
               << "\" viewBox=\"0 0 " << canvas_width << ' ' << canvas_height
               << "\">\n"
               << "  <rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
               << "  <text x=\"600\" y=\"38\" text-anchor=\"middle\" "
                  "font-family=\"sans-serif\" font-size=\"24\" font-weight=\"bold\">"
                  "PSF Star Pixel-Count Locus</text>\n"
               << "  <text x=\"600\" y=\"68\" text-anchor=\"middle\" "
                  "font-family=\"sans-serif\" font-size=\"16\">Exposure: "
               << escapeSVGText(exposure) << "</text>\n";

        for (int tick = 0; tick <= 5; ++tick) {
            const double fraction = static_cast<double>(tick) / 5.0;
            const double x_value = x_min + fraction * (x_max - x_min);
            const double x = mapX(x_value);
            const double y_value = fraction * y_max;
            const double y = mapY(y_value);
            output << "  <line x1=\"" << x << "\" y1=\"" << plot_top
                   << "\" x2=\"" << x << "\" y2=\"" << plot_bottom
                   << "\" stroke=\"#eeeeee\"/>\n"
                   << "  <text x=\"" << x << "\" y=\"" << plot_bottom + 25.0
                   << "\" text-anchor=\"middle\" font-family=\"sans-serif\" "
                      "font-size=\"12\">" << x_value << "</text>\n"
                   << "  <line x1=\"" << plot_left << "\" y1=\"" << y
                   << "\" x2=\"" << plot_right << "\" y2=\"" << y
                   << "\" stroke=\"#eeeeee\"/>\n"
                   << "  <text x=\"" << plot_left - 12.0 << "\" y=\"" << y + 4.0
                   << "\" text-anchor=\"end\" font-family=\"sans-serif\" "
                      "font-size=\"12\">" << y_value << "</text>\n";
        }

        output << "  <g id=\"raw-histogram\" fill=\"#b8bec7\">\n";
        for (std::size_t bin = 0; bin < bin_count; ++bin) {
            const double left_value = static_cast<double>(first_count)
                + static_cast<double>(Internal::PSFCountHistogramBinWidth)
                    * static_cast<double>(bin) - 0.5;
            const double right_value = left_value
                + static_cast<double>(Internal::PSFCountHistogramBinWidth);
            const double left = mapX(left_value);
            const double right = mapX(right_value);
            const double top = mapY(diagnostics.histogram[bin]);
            output << "    <rect x=\"" << left << "\" y=\"" << top
                   << "\" width=\"" << std::max(0.0, right - left - 0.5)
                   << "\" height=\"" << plot_bottom - top << "\"/>\n";
        }
        output << "  </g>\n"
               << "  <polyline id=\"smoothed-histogram\" fill=\"none\" "
                  "stroke=\"#2468b4\" stroke-width=\"3\" points=\"";
        for (std::size_t bin = 0; bin < bin_count; ++bin) {
            const double center = Internal::psfCountHistogramBinCenter(
                first_count, static_cast<int>(bin));
            output << mapX(center) << ','
                   << mapY(diagnostics.smoothed_histogram[bin]) << ' ';
        }
        output << "\"/>\n";
        if (has_gaia_histogram) {
            output << "  <polyline id=\"gaia-histogram\" fill=\"none\" "
                      "stroke=\"#2ca02c\" stroke-width=\"2\" points=\"";
            for (std::size_t bin = 0; bin < bin_count; ++bin) {
                const double center = Internal::psfCountHistogramBinCenter(
                    first_count, static_cast<int>(bin));
                output << mapX(center) << ','
                       << mapY(diagnostics.gaia_histogram[bin]) << ' ';
            }
            output << "\"/>\n";
        }
        if (has_minchi_survivor_histogram) {
            output << "  <polyline id=\"minchi-survivor-histogram\" fill=\"none\" "
                      "stroke=\"#e377c2\" stroke-width=\"3\" points=\"";
            for (std::size_t bin = 0; bin < bin_count; ++bin) {
                const double center = Internal::psfCountHistogramBinCenter(
                    first_count, static_cast<int>(bin));
                output << mapX(center) << ','
                       << mapY(diagnostics.minchi_survivor_histogram[bin]) << ' ';
            }
            output << "\"/>\n";
        }
        if (has_selected_group_histogram) {
            output << "  <polyline id=\"selected-group-histogram\" fill=\"none\" "
                      "stroke=\"#17becf\" stroke-width=\"3\" points=\"";
            for (std::size_t bin = 0; bin < bin_count; ++bin) {
                const double center = Internal::psfCountHistogramBinCenter(
                    first_count, static_cast<int>(bin));
                output << mapX(center) << ','
                       << mapY(diagnostics.selected_group_histogram[bin]) << ' ';
            }
            output << "\"/>\n";
        }

        const double peak_value = Internal::psfCountHistogramBinCenter(
            first_count, diagnostics.peak_bin);
        output << "  <line id=\"selected-peak\" x1=\"" << mapX(peak_value)
               << "\" y1=\"" << plot_top << "\" x2=\"" << mapX(peak_value)
               << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#f28e2b\" stroke-width=\"2\" "
                  "stroke-dasharray=\"3,3\"/>\n";
        output << "  <line id=\"pilot-center\" x1=\""
               << mapX(diagnostics.pilot_center) << "\" y1=\"" << plot_top
               << "\" x2=\"" << mapX(diagnostics.pilot_center)
               << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#9467bd\" stroke-width=\"2\" "
                  "stroke-dasharray=\"6,3\"/>\n";
        if (diagnostics.has_gaia_median) {
            output << "  <line id=\"gaia-median\" x1=\""
                   << mapX(diagnostics.gaia_median) << "\" y1=\"" << plot_top
                   << "\" x2=\"" << mapX(diagnostics.gaia_median)
                   << "\" y2=\"" << plot_bottom
                   << "\" stroke=\"#2ca02c\" stroke-width=\"2\" "
                      "stroke-dasharray=\"8,4,2,4\"/>\n";
        }
        output << "  <line id=\"mad-lower\" x1=\""
               << mapX(diagnostics.mad_lower)
               << "\" y1=\"" << plot_top << "\" x2=\""
               << mapX(diagnostics.mad_lower) << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#8c564b\" stroke-width=\"2\" "
                  "stroke-dasharray=\"5,3\"/>\n"
               << "  <line id=\"mad-upper\" x1=\""
               << mapX(diagnostics.mad_upper)
               << "\" y1=\"" << plot_top << "\" x2=\""
               << mapX(diagnostics.mad_upper) << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#8c564b\" stroke-width=\"2\" "
                  "stroke-dasharray=\"5,3\"/>\n";
        if (has_left_elbow) {
            output << "  <line id=\"left-elbow\" x1=\""
                   << mapX(left_elbow_value) << "\" y1=\"" << plot_top
                   << "\" x2=\"" << mapX(left_elbow_value) << "\" y2=\""
                   << plot_bottom << "\" stroke=\"#bc8f00\" stroke-width=\"2\" "
                      "stroke-dasharray=\"2,3\"/>\n";
        }
        if (has_right_elbow) {
            output << "  <line id=\"right-elbow\" x1=\""
                   << mapX(right_elbow_value) << "\" y1=\"" << plot_top
                   << "\" x2=\"" << mapX(right_elbow_value) << "\" y2=\""
                   << plot_bottom << "\" stroke=\"#bc8f00\" stroke-width=\"2\" "
                      "stroke-dasharray=\"2,3\"/>\n";
        }
        output << "  <line id=\"locus-lower\" x1=\"" << mapX(locus.lower)
               << "\" y1=\"" << plot_top << "\" x2=\"" << mapX(locus.lower)
               << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#d62728\" stroke-width=\"3\" "
                  "stroke-dasharray=\"8,5\"/>\n"
               << "  <line id=\"locus-upper\" x1=\"" << mapX(locus.upper)
               << "\" y1=\"" << plot_top << "\" x2=\"" << mapX(locus.upper)
               << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#d62728\" stroke-width=\"3\" "
                  "stroke-dasharray=\"8,5\"/>\n"
               << "  <line id=\"locus-center\" x1=\"" << mapX(locus.center)
               << "\" y1=\"" << plot_top << "\" x2=\"" << mapX(locus.center)
               << "\" y2=\"" << plot_bottom
               << "\" stroke=\"#111111\" stroke-width=\"3\"/>\n"
               << "  <line x1=\"" << plot_left << "\" y1=\"" << plot_bottom
               << "\" x2=\"" << plot_right << "\" y2=\"" << plot_bottom
               << "\" stroke=\"black\" stroke-width=\"2\"/>\n"
               << "  <line x1=\"" << plot_left << "\" y1=\"" << plot_top
               << "\" x2=\"" << plot_left << "\" y2=\"" << plot_bottom
               << "\" stroke=\"black\" stroke-width=\"2\"/>\n"
               << "  <text x=\"" << (plot_left + plot_right) / 2.0
               << "\" y=\"715\" text-anchor=\"middle\" font-family=\"sans-serif\" "
                  "font-size=\"16\">exp(-1) Pixel Count</text>\n"
               << "  <text x=\"25\" y=\"380\" text-anchor=\"middle\" "
                  "transform=\"rotate(-90 25 380)\" font-family=\"sans-serif\" "
                  "font-size=\"16\">Candidate count</text>\n";

        output << std::setprecision(10);
        output << "  <g font-family=\"sans-serif\" font-size=\"14\" fill=\"#222222\">\n"
               << "    <text x=\"900\" y=\"115\">Samples = "
               << diagnostics.sample_count << "</text>\n"
               << "    <text x=\"900\" y=\"138\">Pilot source = "
               << (diagnostics.pilot_uses_gaia ? "Gaia" : "all")
               << "</text>\n"
               << "    <text x=\"900\" y=\"161\">Pilot samples = "
               << diagnostics.pilot_retained_count << " / "
               << diagnostics.pilot_input_count << "</text>\n"
               << "    <text x=\"900\" y=\"184\">Pilot center = "
               << diagnostics.pilot_center << "</text>\n"
               << "    <text x=\"900\" y=\"207\">Pilot width = "
               << diagnostics.pilot_width << "</text>\n"
               << "    <text x=\"900\" y=\"230\">Pilot lower = "
               << diagnostics.pilot_lower << "</text>\n"
               << "    <text x=\"900\" y=\"253\">Pilot upper = "
               << diagnostics.pilot_upper << "</text>\n"
               << "    <text x=\"900\" y=\"276\">Pilot range mode = "
               << (diagnostics.pilot_uses_quantile_range
                       ? quantile_range_mode.str() : "MAD")
               << "</text>\n"
               << "    <text x=\"900\" y=\"299\">Zero-MAD clip rejected = "
               << (diagnostics.pilot_rejected_zero_mad_clip ? "yes" : "no")
               << "</text>\n"
               << "    <text x=\"900\" y=\"322\">Histogram samples = "
               << diagnostics.histogram_sample_count << "</text>\n"
               << "    <text x=\"900\" y=\"345\">Below / above = "
               << diagnostics.histogram_below_count << " / "
               << diagnostics.histogram_above_count << "</text>\n"
               << "    <text x=\"900\" y=\"376\">Final center = "
               << locus.center << "</text>\n"
               << "    <text x=\"900\" y=\"399\">Lower width = "
               << locus.lower_width << "</text>\n"
               << "    <text x=\"900\" y=\"422\">Upper width = "
               << locus.upper_width << "</text>\n"
               << "    <text x=\"900\" y=\"445\">Final sigma = "
               << LensingConfig::psf_count_locus_sigma << "</text>\n"
               << "    <text x=\"900\" y=\"468\">MAD lower = "
               << diagnostics.mad_lower << "</text>\n"
               << "    <text x=\"900\" y=\"491\">MAD upper = "
               << diagnostics.mad_upper << "</text>\n"
               << "    <text x=\"900\" y=\"514\">Final lower = "
               << locus.lower << "</text>\n"
               << "    <text x=\"900\" y=\"537\">Final upper = "
               << locus.upper << "</text>\n"
               << "    <text x=\"900\" y=\"560\">Gaia matches = "
               << diagnostics.gaia_match_count << "</text>\n"
               << "    <text x=\"900\" y=\"583\">Gaia histogram = "
               << diagnostics.gaia_histogram_sample_count << "</text>\n"
               << "    <text x=\"900\" y=\"606\">Gaia below / above = "
               << diagnostics.gaia_histogram_below_count << " / "
               << diagnostics.gaia_histogram_above_count << "</text>\n"
               << "    <text x=\"900\" y=\"629\">MinChi survivors = "
               << diagnostics.minchi_survivor_count << "</text>\n"
               << "    <text x=\"900\" y=\"652\">Pre-PRESS selected = "
               << diagnostics.selected_group_count << "</text>\n";
        if (diagnostics.has_gaia_median) {
            output << "    <text x=\"900\" y=\"675\">Gaia raw median = "
                   << diagnostics.gaia_median << "</text>\n";
        }
        output << "    <text x=\"900\" y=\"698\">Left elbow = ";
        if (has_left_elbow) output << left_elbow_value;
        else output << "unavailable";
        output << "</text>\n"
               << "    <text x=\"900\" y=\"721\">Right elbow = ";
        if (has_right_elbow) output << right_elbow_value;
        else output << "unavailable";
        output << "</text>\n"
               << "    <text x=\"900\" y=\"744\">Left guard applied = "
               << (diagnostics.left_elbow_guard_applied ? "yes" : "no")
               << "</text>\n"
               << "    <text x=\"900\" y=\"767\">Right guard applied = "
               << (diagnostics.right_elbow_guard_applied ? "yes" : "no")
               << "</text>\n"
               << "    <text x=\"930\" y=\"820\">raw histogram</text>\n"
               << "    <text x=\"930\" y=\"846\">smoothed histogram</text>\n";
        if (has_gaia_histogram) {
            output << "    <text x=\"930\" y=\"872\">Gaia histogram</text>\n";
        }
        if (has_minchi_survivor_histogram) {
            output << "    <text x=\"930\" y=\"898\">MinChi survivors</text>\n";
        }
        if (has_selected_group_histogram) {
            output << "    <text x=\"930\" y=\"924\">Pre-PRESS selected</text>\n";
        }
        output << "    <text x=\"930\" y=\"950\">selected peak</text>\n"
               << "    <text x=\"930\" y=\"976\">pilot center</text>\n"
               << "    <text x=\"930\" y=\"1002\">locus center</text>\n"
               << "    <text x=\"930\" y=\"1028\">pre-guard MAD cuts</text>\n"
               << "    <text x=\"930\" y=\"1054\">outer elbows</text>\n"
               << "    <text x=\"930\" y=\"1080\">final guarded cuts</text>\n";
        if (diagnostics.has_gaia_median) {
            output << "    <text x=\"930\" y=\"1106\">Gaia raw median</text>\n";
        }
        output << "  </g>\n"
               << "  <rect x=\"900\" y=\"807\" width=\"20\" height=\"14\" "
                  "fill=\"#b8bec7\"/>\n"
               << "  <line x1=\"900\" y1=\"841\" x2=\"920\" y2=\"841\" "
                  "stroke=\"#2468b4\" stroke-width=\"3\"/>\n";
        if (has_gaia_histogram) {
            output << "  <line x1=\"900\" y1=\"867\" x2=\"920\" y2=\"867\" "
                      "stroke=\"#2ca02c\" stroke-width=\"2\"/>\n";
        }
        if (has_minchi_survivor_histogram) {
            output << "  <line x1=\"900\" y1=\"893\" x2=\"920\" y2=\"893\" "
                      "stroke=\"#e377c2\" stroke-width=\"3\"/>\n";
        }
        if (has_selected_group_histogram) {
            output << "  <line x1=\"900\" y1=\"919\" x2=\"920\" y2=\"919\" "
                      "stroke=\"#17becf\" stroke-width=\"3\"/>\n";
        }
        output << "  <line x1=\"900\" y1=\"945\" x2=\"920\" y2=\"945\" "
                  "stroke=\"#f28e2b\" stroke-width=\"2\" stroke-dasharray=\"3,3\"/>\n"
               << "  <line x1=\"900\" y1=\"971\" x2=\"920\" y2=\"971\" "
                  "stroke=\"#9467bd\" stroke-width=\"2\" stroke-dasharray=\"6,3\"/>\n"
               << "  <line x1=\"900\" y1=\"997\" x2=\"920\" y2=\"997\" "
                  "stroke=\"#111111\" stroke-width=\"3\"/>\n"
               << "  <line x1=\"900\" y1=\"1023\" x2=\"920\" y2=\"1023\" "
                  "stroke=\"#8c564b\" stroke-width=\"2\" stroke-dasharray=\"5,3\"/>\n"
               << "  <line x1=\"900\" y1=\"1049\" x2=\"920\" y2=\"1049\" "
                  "stroke=\"#bc8f00\" stroke-width=\"2\" stroke-dasharray=\"2,3\"/>\n"
               << "  <line x1=\"900\" y1=\"1075\" x2=\"920\" y2=\"1075\" "
                  "stroke=\"#d62728\" stroke-width=\"3\" stroke-dasharray=\"8,5\"/>\n";
        if (diagnostics.has_gaia_median) {
            output << "  <line x1=\"900\" y1=\"1101\" x2=\"920\" y2=\"1101\" "
                      "stroke=\"#2ca02c\" stroke-width=\"2\" "
                      "stroke-dasharray=\"8,4,2,4\"/>\n";
        }
        output << "</svg>\n";
    }

    // ==========================================
    // Function: Compute a checked runtime allocation size
    // Method: Multiply dimensions in size_t and abort coherently before an
    //         overflow could under-allocate a shared PSF buffer.
    // ==========================================
    static std::size_t checkedElementCount(
        std::initializer_list<std::size_t> dimensions,
        const std::string& operation) {
        std::size_t count = 1;
        for (const std::size_t dimension : dimensions) {
            if (dimension != 0 &&
                count > std::numeric_limits<std::size_t>::max() / dimension) {
                MPIFailure::abortWorld(operation, "runtime dimensions overflow size_t");
            }
            count *= dimension;
        }
        return count;
    }

    // ==========================================
    // Function: Broadcast a runtime-sized vector
    // Method: Split transfers into MPI-int-sized chunks so nmax_chip has no
    //         artificial upper bound imposed by one MPI_Bcast count.
    // ==========================================
    template <typename T>
    static void broadcastVector(std::vector<T>& values, MPI_Datatype datatype) {
        std::size_t offset = 0;
        const std::size_t max_chunk =
            static_cast<std::size_t>(std::numeric_limits<int>::max());
        while (offset < values.size()) {
            const int chunk = static_cast<int>(
                std::min(max_chunk, values.size() - offset));
            MPI_Bcast(values.data() + offset, chunk, datatype, 0,
                      MPIScheduler::state.communicator);
            offset += static_cast<std::size_t>(chunk);
        }
    }

    // ==========================================
    // Function: Open one PSF stamp cube with its catalog-defined shape
    // Method: Check all three axes once before reading single or selected planes.
    // ==========================================
    static void openPowerCube(FitsIO::StampCubeReader& input, const std::string& filename,
                              int count, const std::string& operation) {
        constexpr int nx = LensingConfig::ns, ny = LensingConfig::ns;
        FitsIO::StampCubeShape shape;
        if (input.open(filename, shape) && shape.matches(nx, ny, count)) return;

        std::ostringstream detail;
        detail << filename << " expected=" << nx << "x" << ny << "x" << count
               << " actual=" << shape.nx << "x" << shape.ny << "x"
               << shape.count;
        MPIFailure::abortWorld(operation, detail.str());
    }

    // ==========================================
    // Function: Name the PCA files shared by all exposures of one physical detector
    // Method: Preserve the two-digit minimum width used by the Stage 5 writer.
    // ==========================================
    static std::string pcaDetectorName(int ccd) {
        return (ccd < 10 ? "0" : "") + std::to_string(ccd);
    }

    // ==========================================
    // Function: Read the spatial fits for one physical detector
    // Method: A failed block has only one sentinel row. Keep a detector only
    //         when at least one spatial block can use its PCA components.
    // ==========================================
    static bool readPcaBlocks(const std::string& path, int ccd, std::vector<float>& blocks) {
        bool usable = false;
        std::fill(blocks.begin(), blocks.end(), 0.0f);
        for (int bx = 0; bx < LensingConfig::nblocks; ++bx) {
            for (int by = 0; by < LensingConfig::nblocks; ++by) {
                const auto filename = path + "coeff_ccd" + pcaDetectorName(ccd) + "_"
                    + pcaBlockSuffix(bx + 1, by + 1) + ".dat";
                std::ifstream file(filename);
                if (!file) MPIFailure::abortWorld("read PCA polynomial coefficients", filename);
                const auto first = getPolyIndex(0, bx, by, 0, 0);
                for (int u = 0; u < LensingConfig::n_pcs; ++u) {
                    for (int j = 0; j < LensingConfig::npp6th; ++j) {
                        float& value = blocks[getPolyIndex(0, bx, by, u, j)];
                        if (!(file >> value) || !std::isfinite(value)) {
                            MPIFailure::abortWorld("read finite PCA polynomial coefficients", filename);
                        }
                    }
                    if (u == 0 && blocks[first] < -1.0e20f) break;
                }
                if (blocks[first] >= -1.0e20f) usable = true;
            }
        }
        return usable;
    }

    // ==========================================
    // Function: Validate the component image and load only usable detector slots
    // Method: Check every pixel row, reusing identical rows in polynomial-only
    //         files. Store components and the mean in their original pixel order.
    // ==========================================
    static void readPcaComponents(const std::string& path, int ccd, int slot) {
        const auto filename = path + "pcs_ccd" + pcaDetectorName(ccd) + ".dat";
        std::ifstream file(filename);
        if (!file) MPIFailure::abortWorld("read PCA components", filename);
        std::string line, previous;
        constexpr auto columns = LensingConfig::n_pcs + 1;
        std::vector<double> values;
        for (int k = 0; k < LensingConfig::nsns; ++k) {
            if (!std::getline(file, line)) {
                MPIFailure::abortWorld("read PCA components", filename + " pixel=" + std::to_string(k));
            }
            if (k == 0 || line != previous) {
                if (!NumericRow::tryDecimal(line, columns, values)) {
                    std::istringstream row(line);
                    values.resize(columns);
                    for (auto& value : values) {
                        if (!(row >> value) || !std::isfinite(value)) {
                            MPIFailure::abortWorld("read finite PCA components", filename);
                        }
                    }
                    if (!(row >> std::ws).eof()) MPIFailure::abortWorld("check PCA row width", filename);
                }
                previous.swap(line);
            }
            if (slot < 0) continue;
            std::copy_n(values.data(), LensingConfig::n_pcs,
                        pca_cache.components.data() + getCompIndex(slot, k, 0));
            pca_cache.mean_psf[getMeanIndex(slot, k)] = values.back();
        }
    }

    // ==========================================
    // Function: Load and broadcast the multi-scale PSF model
    // Method: Publish a physical-detector lookup first. Size the large pixel
    //         arrays and the MPI transfers by the number of usable models.
    // ==========================================
    void initAndLoadAllPSF(const std::string& dirOutput) {
        if (pca_cache.data_loaded) return;
        const int detectors = RuntimeConfigStore::get().lensing.nmax_chip;
        const bool root = MPIScheduler::state.rank == 0;
        const auto path = dirOutput + "/stamps/dat_Pcs/";
        const auto blockSize = checkedElementCount(
            {LensingConfig::nblocks, LensingConfig::nblocks, LensingConfig::n_pcs,
             LensingConfig::npp6th}, "allocate PCA spatial coefficients");
        auto& slots = pca_cache.detector_slots;
        slots.assign(detectors, -1);
        if (root) {
            std::vector<float> blocks(blockSize);
            int active = 0;
            for (int i = 0; i < detectors; ++i) {
                if (skipPcaDetector(i + 1) || !readPcaBlocks(path, i + 1, blocks)) continue;
                slots[i] = active++;
                pca_cache.poly_coefs.insert(pca_cache.poly_coefs.end(), blocks.begin(), blocks.end());
            }
        }
        broadcastVector(slots, MPI_INT);
        const auto active = static_cast<std::size_t>(std::count_if(
            slots.begin(), slots.end(), [](int slot) { return slot >= 0; }));
        pca_cache.components.resize(checkedElementCount(
            {active, LensingConfig::nsns, LensingConfig::n_pcs}, "allocate PCA components"));
        pca_cache.mean_psf.resize(checkedElementCount(
            {active, LensingConfig::nsns}, "allocate PCA mean PSF"));
        if (root) {
            for (int i = 0; i < detectors; ++i) {
                if (!skipPcaDetector(i + 1)) readPcaComponents(path, i + 1, slots[i]);
            }
            std::cout << "PCA detector models: " << active << " of " << detectors << std::endl;
        } else {
            pca_cache.poly_coefs.resize(checkedElementCount(
                {active, blockSize}, "allocate PCA spatial coefficients"));
        }
        broadcastVector(pca_cache.components, MPI_DOUBLE);
        broadcastVector(pca_cache.mean_psf, MPI_DOUBLE);
        broadcastVector(pca_cache.poly_coefs, MPI_FLOAT);
        pca_cache.data_loaded = true;
    }

    // ==========================================
    // Function: Release the shared PSF model after its last consumer
    // Method: Reset the mapping and every associated array together.
    // ==========================================
    void freePSFMemory() {
        pca_cache.clear();
    }

    // ==========================================
    // Function: Publish the real-space POFK PSF table for each physical CCD
    // Method: Match the final fit survivors to their original index in the Stage-3
    //         candidate cube. Publish either a complete cubic grid or an explicit
    //         invalid header, replacing any previous run's table atomically.
    // ==========================================
    static void writeRealPSF(const std::vector<std::string>& imageFiles,
                             const std::string& root, const ExposurePSFState& state) {
        for (int k = 0; k < static_cast<int>(imageFiles.size()); ++k) {
            const auto& survivors = state.chips[k].fit;
            const std::string prefix = UniversalUtils::getPrefix(imageFiles[k]);
            EmpiricalPSF::Fit model;
            model.status = "no_final_star_fit";
            int nx = 0, ny = 0;
            // Stage 3 requires the native science and Norm axes to match.
            // Recover the same axes from the archived Norm header even when
            // only Stage 1--5 products are present.
            const std::string norm = OutputLayout::chipPath(
                root, "stamps/Norm", prefix, "_norm.fits");
            if (!FitsIO::readPara(norm, nx, ny)) {
                model.status = "invalid_ccd_geometry";
            } else if (survivors.valid) {
                const std::string source = OutputLayout::chipPath(
                    root, "stamps/fits_StarCan", prefix, "_star_can.fits");
                FitsIO::StampCubeShape shape;
                std::vector<float> pixels;
                FitsIO::StampCubeReader input;
                if (input.open(source, shape)
                    && shape.matches(LensingConfig::ns, LensingConfig::ns, state.getNStar(k))
                    && input.readSelected(survivors.star_indices, pixels) && input.close()) {
                    std::vector<EmpiricalPSF::Candidate> selected;
                    selected.reserve(survivors.star_indices.size());
                    for (int index : survivors.star_indices) {
                        selected.push_back({static_cast<int>(selected.size()), state.getStarPara(k,index,1),
                                            state.getStarPara(k,index,2)});
                    }
                    model = EmpiricalPSF::fit(pixels, nx, ny, selected);
                } else {
                    model.status = "unreadable_star_cube";
                }
            }

            const std::string file = OutputLayout::chipPath(
                root, OutputLayout::REAL_PSF_DIRECTORY, prefix, "_PSF_real_cubic.dat");
            const std::string temporary = file + ".tmp." + std::to_string(getpid());
            MainIO::OutputFile output(temporary);
            output << "# " << (model.coefficients.empty() ? 0 : 1) << " "
                   << model.support.size() << " " << nx << " " << ny
                   << "\n# status " << model.status << " selected "
                   << survivors.star_indices.size() << "\n";
            output << std::setprecision(17);
            for (const auto& position : model.support) {
                output << "# support_xy " << position[0] << " " << position[1] << "\n";
            }
            for (std::size_t i = 0; i < model.coefficients.size(); ++i) {
                output << model.coefficients[i]
                       << ((i+1) % EmpiricalPSF::terms == 0 ? '\n' : ' ');
            }
            output.close();
            std::error_code error;
            std::filesystem::rename(temporary,file,error);
            if (error) MainIO::failOutput("publish real PSF table",file,error.message());
        }
    }

    // ==========================================
    // Function: Run Stage-5 PSF modeling for one exposure
    // Method: Execute candidate loading, selection, diagnostics, and configured
    //         local/hybrid fitting with MPI-wide handling of fatal inputs.
    // ==========================================
    void procPSF(int iexpo) {
        if (iexpo <= 0 || iexpo > static_cast<int>(ProcessMain::state.exposure_files.size())) {
            std::cerr << "Error: invalid iexpo index: " << iexpo << std::endl;
            return;
        }
        std::string expo_file_path = ProcessMain::state.exposure_files[iexpo - 1];
        std::vector<std::string> imageFiles;
        std::string dirOutput;
        UniversalUtils::getImageList(expo_file_path, imageFiles, dirOutput);

        int nchip = static_cast<int>(imageFiles.size());
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        if (nchip > lensing.nmax_chip) {
            MPIFailure::abortWorld(
                "run Stage-5 PSF model",
                "exposure chip count " + std::to_string(nchip) +
                    " exceeds configured nmax_chip=" +
                    std::to_string(lensing.nmax_chip));
        }

        auto state_ptr = std::make_unique<ExposurePSFState>(nchip);
        ExposurePSFState& state = *state_ptr;

        if (lensing.ext_psf == 1) {
            // Stage 3 has no candidate cubes in this mode. Publish the usual
            // no-star records so Stages 8 and 9 cannot reuse an earlier fit.
            const std::string prefix = UniversalUtils::getPrefixExpo(imageFiles[0]);
            MainIO::OutputFile info(dirOutput + "/stamps/dat_StarInfo/" + prefix
                                    + "_star_info_expo.dat");
            info << "# ccdnum nstar FWHM e1 e2 chi_d\n";
            for (const auto& image : imageFiles) {
                info << UniversalUtils::getChipId(image) << " 0 -99.0 -99.0 -99.0 -99.0\n";
            }
            info.close();
            writeRealPSF(imageFiles, dirOutput, state);
            return;
        }

        int nc = 0;
        std::vector<std::array<double, 4>> p_chip(
            static_cast<std::size_t>(lensing.nmax_chip),
            {0.0, 0.0, 0.0, 0.0});

        readInCandidates(nchip, imageFiles, dirOutput, nc, p_chip, state);

        starSelection(nchip, imageFiles, dirOutput, state);

        applyPressSelection(nchip, imageFiles, dirOutput, state);

        plotStarExpo(nchip, imageFiles, dirOutput, state);

        plotStars(nchip, imageFiles, dirOutput, nc, p_chip, state);

        if (lensing.psf_ms == 1 && lensing.psf_type == 1) {
            saveRescaleFactor(nchip, imageFiles, dirOutput, state);
        }

        if (lensing.psf_type == 1) {
            makePSFLocalFit(nchip, imageFiles, dirOutput, state);
        } else if (lensing.psf_type == 2) {
            makePSFHybrid(nchip, imageFiles, dirOutput, state);
        } else {
            MPIFailure::abortWorld(
                "select PSF fitting method",
                "psf_type=" + std::to_string(lensing.psf_type));
        }

        writeRealPSF(imageFiles, dirOutput, state);
    }

    // Coordinate scaling helpers (used by both PSFModel and PSFRecons)
    void PSF_rescale(std::vector<float>& resi, float refactor) {
        int ns = LensingConfig::ns;
        double xc = ns / 2.0;
        double yc = ns / 2.0;

        std::vector<float> temp(ns * ns, 0.0f);

        for (int row = 0; row < ns; ++row) {
            for (int col = 0; col < ns; ++col) {
                double rx = (col - xc) * refactor + xc;
                double ry = (row - yc) * refactor + yc;
                int lx = static_cast<int>(std::floor(rx));
                int ly = static_cast<int>(std::floor(ry));

                float val1 = 0.0f;
                float val2 = 0.0f;
                float val3 = 0.0f;
                float val4 = 0.0f;

                if (lx >= 0 && lx < ns && ly >= 0 && ly < ns) {
                    val1 = resi[ly * ns + lx];
                }
                if (lx + 1 >= 0 && lx + 1 < ns && ly >= 0 && ly < ns) {
                    val2 = resi[ly * ns + (lx + 1)];
                }
                if (lx >= 0 && lx < ns && ly + 1 >= 0 && ly + 1 < ns) {
                    val3 = resi[(ly + 1) * ns + lx];
                }
                if (lx + 1 >= 0 && lx + 1 < ns && ly + 1 >= 0 && ly + 1 < ns) {
                    val4 = resi[(ly + 1) * ns + (lx + 1)];
                }

                double d1 = (lx + 1) - rx;
                double d2 = rx - lx;
                double d3 = (ly + 1) - ry;
                double d4 = ry - ly;

                float w1 = static_cast<float>(val1 * d1 * d3);
                float w2 = static_cast<float>(val2 * d2 * d3);
                float w3 = static_cast<float>(val3 * d1 * d4);
                float w4 = static_cast<float>(val4 * d2 * d4);

                temp[row * ns + col] = w1 + w2 + w3 + w4;
            }
        }
        resi = temp;
    }

    void PSF_unscale(std::vector<float>& model_in, float scale_factor) {
        int ns = LensingConfig::ns;
        double xc = ns / 2.0;
        double yc = ns / 2.0;

        float inv_scale = 1.0f / scale_factor;
        std::vector<float> psf_out(ns * ns, 0.0f);

        for (int row = 0; row < ns; ++row) {
            for (int col = 0; col < ns; ++col) {
                double rx = (col - xc) * inv_scale + xc;
                double ry = (row - yc) * inv_scale + yc;
                int lx = static_cast<int>(std::floor(rx));
                int ly = static_cast<int>(std::floor(ry));

                float val1 = 0.0f;
                float val2 = 0.0f;
                float val3 = 0.0f;
                float val4 = 0.0f;

                if (lx >= 0 && lx < ns && ly >= 0 && ly < ns) {
                    val1 = model_in[ly * ns + lx];
                }
                if (lx + 1 >= 0 && lx + 1 < ns && ly >= 0 && ly < ns) {
                    val2 = model_in[ly * ns + (lx + 1)];
                }
                if (lx >= 0 && lx < ns && ly + 1 >= 0 && ly + 1 < ns) {
                    val3 = model_in[(ly + 1) * ns + lx];
                }
                if (lx + 1 >= 0 && lx + 1 < ns && ly + 1 >= 0 && ly + 1 < ns) {
                    val4 = model_in[(ly + 1) * ns + (lx + 1)];
                }

                double d1 = (lx + 1) - rx;
                double d2 = rx - lx;
                double d3 = (ly + 1) - ry;
                double d4 = ry - ly;

                float w1 = static_cast<float>(val1 * d1 * d3);
                float w2 = static_cast<float>(val2 * d2 * d3);
                float w3 = static_cast<float>(val3 * d1 * d4);
                float w4 = static_cast<float>(val4 * d2 * d4);

                psf_out[row * ns + col] = w1 + w2 + w3 + w4;
            }
        }
        model_in = psf_out;
    }

    // ==========================================
    // Function: Load star candidates and Fourier-power stamps for one exposure
    // Method: Preserve runtime cube I/O and chip geometry while rejecting
    //         invalid corrected spectra before diagnostics or pairwise chi.
    // ==========================================
    void readInCandidates(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int& nc, std::vector<std::array<double, 4>>& p_chip, ExposurePSFState& state) {
        int ns = LensingConfig::ns;
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;

        std::string prefix_e = UniversalUtils::getPrefixExpo(imageFiles[0]);
        std::string headname = dirOutput + "/astrometry/Head/" + prefix_e + ".head";

        nc = 0;

        for (int k = 0; k < nchip; ++k) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[k]);
            ChipPSFState& chip = state.chips[k];
            chip.stars.clear();
            chip.stars.reserve(LensingConfig::nstar_max);
            chip.selection.clear();
            chip.fit.clear();

            const Universalblock::NormStatus normStatus =
                Universalblock::checkNorm(imageFiles[k], dirOutput);
            if (normStatus == Universalblock::NormStatus::Invalid) {
                continue;
            }
            if (normStatus != Universalblock::NormStatus::Valid) {
                MPIFailure::abortWorld(
                    "validate PSF chip norm",
                    Universalblock::normErrorDetail(
                        normStatus, imageFiles[k], dirOutput));
            }

            double cRPIX[2] = {0.0, 0.0};
            double cD[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
            double cRVAL[2] = {0.0, 0.0};
            double PU[2][LensingConfig::npd];
            const auto wcs = Astrometry::readAstrometryPara(
                headname, ccdnum, cRPIX, cD, cRVAL, PU, LensingConfig::npd);
            if (wcs == Astrometry::HeaderStatus::Unavailable) {
                MPIFailure::abortWorld("read Stage 2 solution for PSF",
                                       headname + " ccdnum=" + std::to_string(ccdnum));
            }
            if (wcs == Astrometry::HeaderStatus::Rejected) continue;

            nc++;
            double x = 1.0;
            double y = 1.0;
            double xx = 0.0, yy = 0.0;
            Astrometry::xyToXxyy(x, y, xx, yy, cRPIX, cD);
            p_chip[nc - 1][0] = xx;
            p_chip[nc - 1][1] = yy;

            x = static_cast<double>(lensing.chipnx);
            y = static_cast<double>(lensing.chipny);
            Astrometry::xyToXxyy(x, y, xx, yy, cRPIX, cD);
            p_chip[nc - 1][2] = xx;
            p_chip[nc - 1][3] = yy;

            std::string prefix = UniversalUtils::getPrefix(imageFiles[k]);
            std::string filepath = OutputLayout::chipPath(
                dirOutput, "stamps/dat_StarCanInfo", prefix, "_star_can_info.dat");

            std::ifstream infile(filepath);
            if (!infile.is_open()) {
                MPIFailure::abortWorld("read PSF star-candidate info", filepath);
            }

            std::string header;
            if (!std::getline(infile, header)) {
                MPIFailure::abortWorld(
                    "read PSF star-candidate header", filepath);
            }

            std::string line;
            while (std::getline(infile, line)) {
                std::istringstream iss(line);
                float aa[4] = {0.0f, 0.0f, 0.0f, 0.0f};
                if (iss >> aa[0] >> aa[1] >> aa[2] >> aa[3]) {
                    ChipPSFState::StarRow row{};
                    row[0] = aa[0];
                    row[1] = aa[1];
                    row[2] = aa[2];
                    row[3] = aa[3];
                    chip.stars.push_back(row);
                }
            }
            infile.close();

            const int nstar = state.getNStar(k);
            chip.selection.assign(
                static_cast<std::size_t>(nstar), Internal::StarSelectionState{});

            if (nstar > 0) {
                std::string stampPath = OutputLayout::chipPath(
                    dirOutput, "stamps/fits_StarCanP", prefix, "_star_can_power.fits");
                FitsIO::StampCubeReader input;
                openPowerCube(input, stampPath, nstar, "read PSF star-candidate power cube");
                std::vector<float> source_p;
                for (int i = 0; i < nstar; ++i) {
                    state.getStarPara(k, i, 4) = 1.0;
                    if (!input.read(i, 1, source_p)) {
                        MPIFailure::abortWorld("read candidate power stamp", stampPath);
                    }

                    double sum_power = 0.0;
                    double chi_window_sum = 0.0;
                    const CandidatePowerStatus power_status =
                        LensingConfig::PsfGroupingType == 1
                        ? Internal::assessF77CandidatePower(
                            ns, ns, source_p, sum_power, chi_window_sum)
                        : Internal::assessCandidatePower(
                            ns, ns, source_p, sum_power, chi_window_sum);
                    if (power_status
                        != CandidatePowerStatus::Accepted) {
                        state.getStarPara(k, i, 4) = -1.0;
                        continue;
                    }

                    x = state.getStarPara(k, i, 1);
                    y = state.getStarPara(k, i, 2);
                    Astrometry::xyToXxyy(x, y, xx, yy, cRPIX, cD);
                    state.getStarPara(k, i, 5) = xx;
                    state.getStarPara(k, i, 6) = yy;

                    std::array<double, 2> ee = {0.0, 0.0};
                    double size = 0.0;
                    getPowerAll(ns, ns, source_p, ee, size, 0.02f);
                    state.getStarPara(k, i, 7) = size;
                    state.getStarPara(k, i, 8) = ee[0];
                    state.getStarPara(k, i, 9) = ee[1];

                    double FWHM = 0.0;
                    int star_area = 0;
                    getPSFFWHM(source_p, FWHM, star_area);
                    if (!Internal::candidateDiagnosticsAreFinite(
                            size, ee[0], ee[1])
                        || (LensingConfig::PsfGroupingType != 1
                            && star_area <= 0)) {
                        state.getStarPara(k, i, 4) = -1.0;
                        continue;
                    }
                    state.getStarPara(k, i, 10) = FWHM;
                    state.getStarPara(k, i, 11) = 1.0 / sum_power;
                    state.getStarPara(
                        k, i, ChipPSFState::star_area_index) =
                            static_cast<double>(star_area);

                    Internal::StarSelectionState& selection = chip.selection[i];
                    selection.full_power_sum = sum_power;
                    selection.chi_window_sum = chi_window_sum;
                    const Internal::PSFChiWindow window =
                        Internal::getPSFChiWindow(ns);
                    selection.chi_window.reserve(
                        static_cast<std::size_t>(window.pixelCount()));
                    for (int row = window.first; row <= window.last; ++row) {
                        for (int column = window.first;
                             column <= window.last; ++column) {
                            selection.chi_window.push_back(
                                source_p[row * ns + column]);
                        }
                    }
                }
                if (!input.close()) MPIFailure::abortWorld("close candidate power cube", stampPath);
            }
        }
    }

    // ==========================================
    // Function: Reject every PSF candidate in an exposure
    // Method: Clear all scientific selection flags and release cached windows.
    // ==========================================
    static void rejectExposureCandidates(ExposurePSFState& state) {
        for (ChipPSFState& chip : state.chips) {
            chip.fit.clear();
            for (std::size_t index = 0; index < chip.stars.size(); ++index) {
                chip.stars[index][4] = -1.0;
                if (index >= chip.selection.size()) continue;
                Internal::StarSelectionState& selection = chip.selection[index];
                selection.in_size_locus = false;
                selection.selected_group = false;
                selection.selected_press = false;
                selection.bad_pair_fraction = 0.0;
                std::vector<float>().swap(selection.chi_window);
                std::vector<Internal::NeighborEdge>().swap(selection.knn);
            }
        }
    }

    // ==========================================
    // Function: Estimate a project-compatible upper-tail threshold
    // Method: Use the legacy low-side peak/width estimator when finite, fall
    //         back to robust quantiles, and keep all values when width vanishes.
    // ==========================================
    static float estimateUpperTailThreshold(
        const std::vector<float>& input,
        double sigma_cut) {
        std::vector<float> values;
        values.reserve(input.size());
        for (float value : input) {
            if (std::isfinite(value)) values.push_back(value);
        }
        if (values.size() <= 4 || sigma_cut <= 0.0) {
            return std::numeric_limits<float>::infinity();
        }

        float peak = 0.0f;
        float width = 0.0f;
        NumericalRecipes::getPeakWidthLowSide(values, peak, width);
        if (std::isfinite(peak) && std::isfinite(width) && width > 0.0f) {
            return peak + static_cast<float>(sigma_cut) * width;
        }

        UniversalUtils::getMedSig(values, peak, width);
        if (std::isfinite(peak) && std::isfinite(width) && width > 0.0f) {
            return peak + static_cast<float>(sigma_cut) * width;
        }
        return *std::max_element(values.begin(), values.end());
    }

    // ==========================================
    // Function: Read one chip's matched Gaia image positions
    // Method: Open the existing astro product once, accept zero matches, and
    //         abort on missing or malformed Gaia-mode Stage-2 data.
    // ==========================================
    static std::vector<std::array<double, 2>> readAstrometryGaiaPositions(
        const std::string& imageFile,
        const std::string& dirOutput) {
        std::vector<std::array<double, 2>> gaia_xy;
        if (RuntimeConfigStore::get().lensing.astrometry_trivial == 1) return gaia_xy;

        const std::string prefix = UniversalUtils::getPrefix(imageFile);
        const std::string filename = OutputLayout::chipPath(
            dirOutput, "astrometry/dat_Astro", prefix, "_astro.dat");
        std::ifstream input(filename);
        if (!input.is_open()) {
            MPIFailure::abortWorld("read PSF Gaia astrometry matches", filename);
        }
        std::string error;
        const Internal::AstrometryGaiaReadStatus status =
            Internal::parseAstrometryGaiaPositions(input, gaia_xy, error);
        if (status == Internal::AstrometryGaiaReadStatus::Malformed) {
            MPIFailure::abortWorld(
                "parse PSF Gaia astrometry matches", filename + " " + error);
        }
        return gaia_xy;
    }

    // ==========================================
    // Structure: Store the shared minChi survivors for every exposure chip
    // Method: Address candidates by their original per-chip indices. Their
    //         normalized windows passed finite-pixel validation in minChi.
    // ==========================================
    using ActiveIndicesByChip = std::vector<std::vector<int>>;

    // ==========================================
    // Structure: Store one connected-group collection for every exposure chip
    // Method: Give legacy and KNN grouping one identical dispatch result type.
    // ==========================================
    using ExposureGroups = std::vector<std::vector<Internal::StarGroup>>;

    // ==========================================
    // Function: Build exposure-thresholded same-chip minChi survivor lists
    // Method: Compute every same-chip locus pair once. Type 4 calibrates
    //         the nearest distance on the same statistic used for selection.
    //         The capped reference-pair cut remains available as a fallback.
    // ==========================================
    static ActiveIndicesByChip buildMinChiActiveIndices(
        int nchip,
        ExposurePSFState& state) {
        std::vector<Internal::MinChiReferenceCandidate> reference_candidates;
        int locus_count = 0;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const ChipPSFState& chip = state.chips[chip_index];
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                if (!chip.selection[star_index].in_size_locus) continue;
                locus_count++;
                reference_candidates.push_back({
                    chip_index,
                    star_index,
                    state.getStarPara(chip_index, star_index, 7)});
            }
        }

        const std::vector<Internal::MinChiReferenceCandidate> references =
            Internal::selectMinChiReferenceStars(
                reference_candidates,
                LensingConfig::psf_minchi_reference_fraction,
                LensingConfig::psf_minchi_reference_max_per_chip);
        std::vector<std::vector<bool>> is_reference(
            static_cast<std::size_t>(nchip));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            is_reference[chip_index].assign(
                static_cast<std::size_t>(state.getNStar(chip_index)), false);
        }
        for (const Internal::MinChiReferenceCandidate& reference : references) {
            if (reference.chip_index >= 0 && reference.chip_index < nchip
                && reference.star_index >= 0
                && reference.star_index
                    < state.getNStar(reference.chip_index)) {
                is_reference[reference.chip_index][reference.star_index] = true;
            }
        }

        std::vector<float> threshold_pair_chi;
        std::vector<double> minima;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            std::vector<Internal::MinChiCandidateView> candidates;
            candidates.reserve(chip.selection.size());
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                candidates.push_back({
                    &chip.selection[star_index].chi_window,
                    chip.selection[star_index].in_size_locus,
                    is_reference[chip_index][star_index]});
            }
            Internal::MinChiPairResult pair_result =
                Internal::computeMinChiAndThresholdPairs(candidates);
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                chip.selection[star_index].min_chi =
                    pair_result.min_chi[star_index];
                if constexpr (LensingConfig::PsfGroupingType == 4) {
                    if (chip.selection[star_index].in_size_locus) {
                        minima.push_back(pair_result.min_chi[star_index]);
                    }
                }
            }
            threshold_pair_chi.insert(
                threshold_pair_chi.end(),
                pair_result.threshold_pair_chi.begin(),
                pair_result.threshold_pair_chi.end());
        }

        double min_chi_threshold = std::numeric_limits<double>::quiet_NaN();
        if constexpr (LensingConfig::PsfGroupingType == 4) {
            min_chi_threshold = Internal::type4MinChiCut(
                std::move(minima), LensingConfig::psf_type4_minchi_sigma);
        }
        if (!std::isfinite(min_chi_threshold)) {
            min_chi_threshold = estimateUpperTailThreshold(
                threshold_pair_chi, LensingConfig::psf_minchi_sigma_cut);
        }
        std::cout << "PSF_MINCHI exposure locus=" << locus_count
                  << " references=" << references.size()
                  << " threshold_pairs=" << threshold_pair_chi.size()
                  << " threshold=" << min_chi_threshold << std::endl;
        ActiveIndicesByChip active_indices(static_cast<std::size_t>(nchip));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const ChipPSFState& chip = state.chips[chip_index];
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                const Internal::StarSelectionState& selection =
                    chip.selection[star_index];
                if (selection.in_size_locus && std::isfinite(selection.min_chi)
                    && selection.min_chi <= min_chi_threshold) {
                    active_indices[chip_index].push_back(star_index);
                }
            }
        }
        return active_indices;
    }

    // ==========================================
    // Function: Construct legacy threshold groups for every exposure chip
    // Method: Preserve the existing all-size-locus-pair threshold sample exactly,
    //         then apply its threshold graph only to shared minChi survivors.
    // ==========================================
    [[maybe_unused]] static ExposureGroups groupStarsThresholdGraph(
        int nchip,
        ExposurePSFState& state,
        const ActiveIndicesByChip& active_indices) {
        std::vector<float> legacy_pair_chi;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const ChipPSFState& chip = state.chips[chip_index];
            for (int first = 0; first < state.getNStar(chip_index) - 1; ++first) {
                if (!chip.selection[first].in_size_locus) continue;
                for (int second = first + 1;
                     second < state.getNStar(chip_index); ++second) {
                    if (!chip.selection[second].in_size_locus) continue;
                    const float chi = Internal::normalizedChiDistance(
                        chip.selection[first].chi_window,
                        chip.selection[second].chi_window);
                    if (std::isfinite(chi)) legacy_pair_chi.push_back(chi);
                }
            }
        }
        const float legacy_chi_threshold = estimateUpperTailThreshold(
            legacy_pair_chi, 4.0);

        ExposureGroups groups_by_chip(static_cast<std::size_t>(nchip));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const ChipPSFState& chip = state.chips[chip_index];
            const std::vector<int>& active = active_indices[chip_index];
            std::vector<Internal::GraphEdge> graph_edges;
            for (std::size_t first = 0; first + 1 < active.size(); ++first) {
                for (std::size_t second = first + 1;
                     second < active.size(); ++second) {
                    const int first_index = active[first];
                    const int second_index = active[second];
                    const float chi = Internal::normalizedChiDistance(
                        chip.selection[first_index].chi_window,
                        chip.selection[second_index].chi_window);
                    if (std::isfinite(chi) && chi <= legacy_chi_threshold) {
                        graph_edges.push_back({first_index, second_index});
                    }
                }
            }
            std::vector<bool> gaia_matched(
                static_cast<std::size_t>(state.getNStar(chip_index)), false);
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                gaia_matched[star_index] =
                    chip.selection[star_index].gaia_matched;
            }
            groups_by_chip[chip_index] = Internal::buildConnectedGroups(
                active, graph_edges, gaia_matched);
        }
        return groups_by_chip;
    }

    // ==========================================
    // Function: Construct exact survivor-only mutual-KNN groups per chip
    // Method: Rebuild top-K after the shared minChi cut, then form mutual edges
    //         and connected components without any legacy chi threshold.
    // ==========================================
    [[maybe_unused]] static ExposureGroups groupStarsKNN(
        int nchip,
        ExposurePSFState& state,
        const ActiveIndicesByChip& active_indices) {
        ExposureGroups groups_by_chip(static_cast<std::size_t>(nchip));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            const std::vector<int>& active = active_indices[chip_index];
            Internal::rebuildActiveKNN(
                active, chip.selection, LensingConfig::psf_knn_k);

            std::vector<std::vector<Internal::NeighborEdge>> neighbours(
                static_cast<std::size_t>(state.getNStar(chip_index)));
            std::vector<bool> gaia_matched(
                static_cast<std::size_t>(state.getNStar(chip_index)), false);
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                neighbours[star_index] = chip.selection[star_index].knn;
                gaia_matched[star_index] =
                    chip.selection[star_index].gaia_matched;
            }
            const std::vector<Internal::GraphEdge> graph_edges =
                Internal::buildMutualKNNEdges(active, neighbours);
            groups_by_chip[chip_index] = Internal::buildConnectedGroups(
                active, graph_edges, gaia_matched);
        }
        return groups_by_chip;
    }

    // ==========================================
    // Function: Apply the shared main/secondary group policy to every chip
    // Method: Reject all candidates first, retain selected components only when
    //         the local minimum passes, and release temporary grouping caches.
    // ==========================================
    [[maybe_unused]] static void applySharedGroupSelection(
        int nchip,
        const ExposureGroups& groups_by_chip,
        ExposurePSFState& state) {
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                chip.selection[star_index].selected_group = false;
                state.getStarPara(chip_index, star_index, 4) = -1.0;
            }

            std::vector<int> selected =
                Internal::selectMainAndSecondaryGroups(
                    groups_by_chip[chip_index],
                    LensingConfig::psf_group_merge_ratio,
                    LensingConfig::psf_group_merge_min_gaia);
            if (static_cast<int>(selected.size())
                < LensingConfig::nstar_min_local) {
                selected.clear();
            }
            for (int star_index : selected) {
                if (star_index < 0
                    || star_index >= state.getNStar(chip_index)) {
                    continue;
                }
                chip.selection[star_index].selected_group = true;
                state.getStarPara(chip_index, star_index, 4) = 1.0;
            }
            for (Internal::StarSelectionState& selection : chip.selection) {
                std::vector<Internal::NeighborEdge>().swap(selection.knn);
                if (!selection.selected_group) {
                    std::vector<float>().swap(selection.chi_window);
                }
            }
        }
    }

    // ==========================================
    // Function: Locate the CCD map alongside the exposure locus diagnostic
    // Method: Use the complete chip prefix so multiple chips and MPI ranks have distinct files.
    // ==========================================
    static std::string morphologyMapPath(const std::string& dirOutput, const std::string& prefix) {
        return dirOutput + "/" + OutputLayout::STAR_LOCUS_SVG_DIRECTORY + "/"
            + prefix + "_type4_morphology.svg";
    }

    // ==========================================
    // Function: Discard a previous map when this run has no provisional sample
    // Method: Remove only this chip's Type 4 product and identify the skipped stage in the log.
    // ==========================================
    static void clearMorphologyMap(const std::string& dirOutput, const std::string& prefix,
                                   const char* reason) {
        const std::string path = morphologyMapPath(dirOutput, prefix);
        std::error_code error;
        std::filesystem::remove(path, error);
        if (error) MainIO::failOutput("remove stale Type 4 morphology map", path, error.message());
        std::cout << "PSF_MORPHOLOGY chip=" << prefix << " proposed=0 status=" << reason << '\n';
    }

    // ==========================================
    // Function: Plot four morphology residuals at their detector coordinates
    // Method: Scale each panel by its own cut and show the independent morphology decision on hover.
    // ==========================================
    static void writeMorphologyMap(
        const std::string& path, const std::string& prefix, int nx, int ny,
        const std::vector<Internal::MorphologyCandidate>& candidates,
        const Internal::MorphologyResult& result) {
        const std::array<const char*, 4> labels{
            "Local ellipticity", "Field ellipticity", "Local power", "Field power"};
        MainIO::OutputFile out(path);
        out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"960\" height=\"460\" "
               "viewBox=\"0 0 960 460\" font-family=\"sans-serif\" font-size=\"14\">\n"
               "<rect width=\"960\" height=\"460\" fill=\"white\"/>\n"
               "<text x=\"14\" y=\"22\" font-size=\"18\">"
            << escapeSVGText(prefix) << " &#8212; Type 4 morphology (before chip minimum and PRESS)</text>\n"
               "<text x=\"14\" y=\"46\">" << result.status << " &#183; "
            << candidates.size() << " candidates &#183; CCD " << nx << " &#215; " << ny
            << " pixels &#183; x increases right, y increases up</text>\n";
        if (nx > 0 && ny > 0) {
            const double scale = std::min(208.0 / nx, 289.0 / ny);
            const double width = nx * scale, height = ny * scale;
            for (std::size_t panel = 0; panel < labels.size(); ++panel) {
                const double center = 120.0 + 240.0 * panel;
                const double left = center - width / 2.0, bottom = 243.0 + height / 2.0;
                const double cut = result.cuts[panel];
                out << "<text x=\"" << center << "\" y=\"69\" text-anchor=\"middle\">"
                    << labels[panel] << "</text>\n"
                       "<text x=\"" << center << "\" y=\"88\" text-anchor=\"middle\">cut = "
                    << cut << "</text>\n<rect x=\"" << left << "\" y=\"" << bottom - height
                    << "\" width=\"" << width << "\" height=\"" << height
                    << "\" fill=\"#f8fafc\" stroke=\"#94a3b8\"/>\n";
                for (std::size_t i = 0; i < candidates.size(); ++i) {
                    const auto& star = candidates[i];
                    if (!std::isfinite(star.x) || !std::isfinite(star.y)) continue;
                    const double score = result.scores[i][panel];
                    const bool valid = std::isfinite(cut) && cut > 0.0 && std::isfinite(score);
                    const bool high = valid && score > cut;
                    const bool extent = result.extended[i] || result.compact_outlier[i];
                    const char* color = extent ? "#b91c1c" : !valid ? "#87929f" : high ?
                        (result.rejected[i] ? "#b91c1c" : "#c47b00") : "#185e93";
                    const double opacity = valid && !high && !extent ? 0.30 + 0.70 * score / cut : 1.0;
                    out << "<circle cx=\"" << left + star.x * scale << "\" cy=\""
                        << bottom - star.y * scale << "\" r=\"" << (high ? 3.2 : 2.1)
                        << "\" fill=\"" << color << "\" fill-opacity=\"" << opacity
                        << "\"><title>x=" << star.x << ", y=" << star.y
                        << ", " << labels[panel] << "=" << score << ", cut=" << cut
                        << ", local size ratio=" << result.size_ratios[i][0]
                        << ", field size ratio=" << result.size_ratios[i][1]
                        << ", local moment ratio=" << result.moment_ratios[i][0]
                        << ", field moment ratio=" << result.moment_ratios[i][1]
                        << ", local moment delta e=" << result.moment_delta_e[i][0]
                        << ", field moment delta e=" << result.moment_delta_e[i][1]
                        << ", moment veto=" << (result.compact_outlier[i] ? "yes" : "no")
                        << ", size veto=" << (result.extended[i] ? "yes" : "no")
                        << ", morphology=" << (result.rejected[i] ? "rejected" : "retained")
                        << "</title></circle>\n";
                }
            }
        }
        out << "<text x=\"14\" y=\"417\"><tspan fill=\"#185e93\">Blue: within cut</tspan>"
               " (darker near cut) &#183; <tspan fill=\"#a36100\">Amber: above cut, retained</tspan>"
               " &#183; <tspan fill=\"#b91c1c\">Red: residual or size rejection</tspan>"
               " &#183; <tspan fill=\"#667381\">Gray: unavailable</tspan></text>\n"
               "<text x=\"14\" y=\"441\">Hover over a source for its CCD coordinates, residual, "
               "cut and selection decision.</text>\n</svg>\n";
    }

    // ==========================================
    // Function: Expose the same shape measurements to both Type 4 checks
    // Method: Borrow the normalized window and retain the original unit-DC
    //         power sum and exp(-1) core area as independent size measures.
    // ==========================================
    static Internal::MorphologyCandidate morphologyCandidate(const ChipPSFState& chip, std::size_t i) {
        const auto& star = chip.stars[i];
        const auto& selection = chip.selection[i];
        return {star[1], star[2], star[8], star[9], &selection.chi_window,
                selection.full_power_sum, star[ChipPSFState::star_area_index]};
    }

    // ==========================================
    // Function: Check a frozen Type 4 list against spatial PSF predictions
    // Method: Borrow normalized candidate windows and apply confirmed flags only after scoring the chip.
    // ==========================================
    static void applyChipMorphology(const std::string& imageFile, const std::string& dirOutput,
                                    const ChipPSFState& chip, std::vector<bool>& proposed) {
        const std::string prefix = UniversalUtils::getPrefix(imageFile);
        std::vector<Internal::MorphologyCandidate> candidates;
        std::vector<std::size_t> indices;
        for (std::size_t i = 0; i < proposed.size(); ++i) {
            if (!proposed[i]) continue;
            candidates.push_back(morphologyCandidate(chip, i));
            indices.push_back(i);
        }
        if (candidates.empty()) {
            clearMorphologyMap(dirOutput, prefix, "NO_PROPOSALS");
            return;
        }
        int nx = 0, ny = 0;
        if (!FitsIO::readPara(Universalblock::normFilename(imageFile, dirOutput), nx, ny)) {
            nx = ny = 0;
        }
        const Internal::MorphologyResult result = Internal::checkType4Morphology(candidates, nx, ny);
        for (std::size_t i = 0; i < indices.size(); ++i) {
            if (result.rejected[i]) proposed[indices[i]] = false;
        }
        writeMorphologyMap(morphologyMapPath(dirOutput, prefix), prefix, nx, ny, candidates, result);
        std::cout << "PSF_MORPHOLOGY chip=" << prefix << " proposed=" << candidates.size()
                  << " rejected=" << std::count(result.rejected.begin(), result.rejected.end(), true)
                  << " size_veto=" << std::count(result.extended.begin(), result.extended.end(), true)
                  << " moment_veto=" << std::count(result.compact_outlier.begin(), result.compact_outlier.end(), true)
                  << " status=" << result.status
                  << " local_e_cut=" << result.cuts[0] << " field_e_cut=" << result.cuts[1]
                  << " local_power_cut=" << result.cuts[2] << " field_power_cut=" << result.cuts[3]
                  << '\n';
    }

    // ==========================================
    // Function: Commit one direct adaptive pre-PRESS survivor collection
    // Method: Check spatial morphology on the provisional list, enforce the chip
    //         minimum, then update legacy flags and release rejected caches.
    // ==========================================
    static void commitAdaptivePairSelection(
        int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput,
        const std::vector<int>& ccdnums,
        const ActiveIndicesByChip& proposed_indices,
        ExposurePSFState& state) {
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            const int nstar = state.getNStar(chip_index);
            std::vector<bool> proposed(static_cast<std::size_t>(nstar), false);
            if (chip_index < static_cast<int>(proposed_indices.size())) {
                for (int star_index : proposed_indices[chip_index]) {
                    if (star_index >= 0 && star_index < nstar) {
                        proposed[star_index] = true;
                    }
                }
            }
            const int proposed_count = static_cast<int>(std::count(proposed.begin(), proposed.end(), true));
            applyChipMorphology(imageFiles[chip_index], dirOutput, chip, proposed);
            const int morphology_count = static_cast<int>(std::count(proposed.begin(), proposed.end(), true));
            const bool keep_chip = morphology_count >= LensingConfig::nstar_min_local;
            for (int star_index = 0; star_index < nstar; ++star_index) {
                Internal::StarSelectionState& selection =
                    chip.selection[star_index];
                selection.selected_group = keep_chip && proposed[star_index];
                state.getStarPara(chip_index, star_index, 4) =
                    selection.selected_group ? 1.0 : -1.0;
                std::vector<Internal::NeighborEdge>().swap(selection.knn);
                if (!selection.selected_group) {
                    std::vector<float>().swap(selection.chi_window);
                }
            }
            std::cout << "PSF_ADAPTIVE_CHIP ccdnum=" << ccdnums[chip_index]
                      << " proposed=" << proposed_count
                      << " retained=" << (keep_chip ? morphology_count : 0)
                      << " decision="
                      << (keep_chip ? "KEEP" : "REJECT_MINIMUM")
                      << std::endl;
        }
    }

    // ==========================================
    // Function: Log one adaptive histogram decision
    // Method: Publish FD sample/grid/topology fields for reproducible fail-open
    //         diagnosis without requiring a new rendered diagnostic product.
    // ==========================================
    static void logAdaptiveHistogram(
        const char* label,
        const Internal::PSFUpperElbowHistogramResult& result,
        const char* decision) {
        std::cout << label
                  << " finite=" << result.finite_value_count
                  << " fd_samples=" << result.fd_sample_count
                  << " fd_scale_samples="
                  << result.fd_scale_sample_count
                  << " iqr=" << result.fd_iqr
                  << " width=" << result.bin_width
                  << " origin=" << result.bin_origin
                  << " bins=" << result.histogram.size()
                  << " main_peak=" << result.main_peak_bin
                  << " rightmost_valid="
                  << result.rightmost_valid_peak_bin
                  << " first_invalid=" << result.first_invalid_peak_bin
                  << " elbow=" << result.elbow_bin
                  << " cut=" << result.cut
                  << " status="
                  << Internal::psfUpperElbowStatusName(result.status)
                  << " decision=" << decision << std::endl;
    }

    // ==========================================
    // Function: Allocate one validity bit per unordered active star pair
    // Method: Check triangular pair-count arithmetic and fall back to distance
    //         recomputation when the optional bitmap cannot be represented.
    // ==========================================
    static bool preparePairValidityCache(
        const ActiveIndicesByChip& active_indices,
        std::vector<bool>& pair_validity) {
        std::size_t pair_count = 0;
        for (const std::vector<int>& active : active_indices) {
            if (active.size() < 2) continue;
            std::size_t first_factor = active.size();
            std::size_t second_factor = active.size() - 1;
            if (first_factor % 2 == 0) first_factor /= 2;
            else second_factor /= 2;
            const std::size_t remaining =
                std::numeric_limits<std::size_t>::max() - pair_count;
            if (first_factor > remaining / second_factor) return false;
            pair_count += first_factor * second_factor;
        }
        try {
            pair_validity.assign(pair_count, false);
            return true;
        } catch (const std::bad_alloc&) {
            return false;
        } catch (const std::length_error&) {
            return false;
        }
    }

    // ==========================================
    // Function: Collect adaptive threshold samples and optional pair validity
    // Method: Compare minChi survivors with prevalidated pixels, preserve finite
    //         sample order, and align bitmap bits with the full pair traversal.
    // ==========================================
    static bool collectAdaptivePairDistances(
        int nchip,
        const ExposurePSFState& state,
        const ActiveIndicesByChip& active_indices,
        std::vector<float>& pair_chi,
        std::vector<bool>* pair_validity) {
        std::size_t pair_index = 0;
        try {
            for (int chip_index = 0; chip_index < nchip; ++chip_index) {
                const ChipPSFState& chip = state.chips[chip_index];
                const std::vector<int>& active = active_indices[chip_index];
                for (std::size_t first = 0; first + 1 < active.size(); ++first) {
                    for (std::size_t second = first + 1;
                         second < active.size(); ++second) {
                        const float chi = Internal::normalizedChiDistanceForFiniteWindows(
                            chip.selection[active[first]].chi_window,
                            chip.selection[active[second]].chi_window);
                        const bool finite = std::isfinite(chi);
                        if (pair_validity != nullptr) {
                            (*pair_validity)[pair_index++] = finite;
                        }
                        if (finite) pair_chi.push_back(chi);
                    }
                }
            }
            return true;
        } catch (const std::bad_alloc&) {
            return false;
        } catch (const std::length_error&) {
            return false;
        }
    }

    // ==========================================
    // Function: Count finite and bad adaptive pairs for every active star
    // Method: Replay validated cached distances through the original pair order,
    //         or recompute with the same formula when the cache is unavailable.
    // ==========================================
    static bool countAdaptivePairs(
        int nchip,
        const ExposurePSFState& state,
        const ActiveIndicesByChip& active_indices,
        double pair_chi_cut,
        const std::vector<float>& pair_chi,
        const std::vector<bool>* pair_validity,
        std::vector<std::vector<std::size_t>>& total_pairs,
        std::vector<std::vector<std::size_t>>& bad_pairs) {
        std::size_t pair_index = 0;
        std::size_t finite_index = 0;
        try {
            total_pairs.resize(static_cast<std::size_t>(nchip));
            bad_pairs.resize(static_cast<std::size_t>(nchip));
            for (int chip_index = 0; chip_index < nchip; ++chip_index) {
                total_pairs[chip_index].assign(
                    static_cast<std::size_t>(state.getNStar(chip_index)), 0U);
                bad_pairs[chip_index].assign(
                    static_cast<std::size_t>(state.getNStar(chip_index)), 0U);
                const ChipPSFState& chip = state.chips[chip_index];
                const std::vector<int>& active = active_indices[chip_index];
                for (std::size_t first = 0; first + 1 < active.size(); ++first) {
                    for (std::size_t second = first + 1;
                         second < active.size(); ++second) {
                        const int first_index = active[first];
                        const int second_index = active[second];
                        float chi;
                        if (pair_validity != nullptr) {
                            if (!(*pair_validity)[pair_index++]) continue;
                            chi = pair_chi[finite_index++];
                        } else {
                            chi = Internal::normalizedChiDistanceForFiniteWindows(
                                chip.selection[first_index].chi_window,
                                chip.selection[second_index].chi_window);
                            if (!std::isfinite(chi)) continue;
                        }
                        total_pairs[chip_index][first_index]++;
                        total_pairs[chip_index][second_index]++;
                        if (static_cast<double>(chi) > pair_chi_cut) {
                            bad_pairs[chip_index][first_index]++;
                            bad_pairs[chip_index][second_index]++;
                        }
                    }
                }
            }
            return true;
        } catch (const std::bad_alloc&) {
            return false;
        } catch (const std::length_error&) {
            return false;
        }
    }

    // ==========================================
    // Function: Select minChi survivors with adaptive pair/fraction elbows
    // Method: Reuse finite pair distances for per-star fractions, then check
    //         rejected candidates against frozen peers before enforcing the CCD minimum.
    // ==========================================
    static ActiveIndicesByChip selectAdaptivePairFractionCandidates(
        int nchip,
        const std::vector<int>& ccdnums,
        ExposurePSFState& state,
        ActiveIndicesByChip active_indices) {
        for (ChipPSFState& chip : state.chips) {
            for (Internal::StarSelectionState& selection : chip.selection) {
                selection.bad_pair_fraction = 0.0;
            }
        }

        // ==========================================
        // Function: Derive the adaptive Stage-1 FD scale count
        // Method: Sum minChi survivors with checked size_t addition; a
        //         representational overflow preserves the fail-open selection.
        // ==========================================
        std::size_t active_star_count = 0U;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const std::size_t chip_active_count =
                active_indices[chip_index].size();
            if (chip_active_count
                > std::numeric_limits<std::size_t>::max()
                    - active_star_count) {
                Internal::PSFUpperElbowHistogramResult count_failure;
                count_failure.status =
                    Internal::PSFUpperElbowStatus::InvalidInput;
                logAdaptiveHistogram(
                    "PSF_ADAPTIVE_PAIR", count_failure, "FAIL_OPEN");
                return active_indices;
            }
            active_star_count += chip_active_count;
        }

        std::vector<float> pair_chi;
        std::vector<bool> pair_validity;
        bool cache_available = preparePairValidityCache(active_indices, pair_validity);
        bool collected = collectAdaptivePairDistances(
            nchip, state, active_indices, pair_chi,
            cache_available ? &pair_validity : nullptr);
        if (!collected && cache_available) {
            cache_available = false;
            std::vector<bool>().swap(pair_validity);
            std::vector<float>().swap(pair_chi);
            collected = collectAdaptivePairDistances(
                nchip, state, active_indices, pair_chi, nullptr);
        }
        if (!collected) {
            Internal::PSFUpperElbowHistogramResult allocation_failure;
            allocation_failure.status =
                Internal::PSFUpperElbowStatus::AllocationFailure;
            logAdaptiveHistogram(
                "PSF_ADAPTIVE_PAIR", allocation_failure, "FAIL_OPEN");
            return active_indices;
        }

        Internal::PSFUpperElbowHistogramResult pair_result;
        const Internal::PSFUpperElbowHistogramConfig pair_config = {
            LensingConfig::psf_pair_chi_valid_peak_fraction,
            false,
            false,
            false,
            active_star_count,
            LensingConfig::psf_adaptive_elbow_search_height_fraction};
        if (!Internal::estimatePSFUpperElbowCut(
                pair_chi, pair_config, pair_result)) {
            logAdaptiveHistogram(
                "PSF_ADAPTIVE_PAIR", pair_result, "FAIL_OPEN");
            return active_indices;
        }
        logAdaptiveHistogram("PSF_ADAPTIVE_PAIR", pair_result, "APPLY");
        if (!cache_available) std::vector<float>().swap(pair_chi);

        std::vector<std::vector<std::size_t>> total_pairs;
        std::vector<std::vector<std::size_t>> bad_pairs;
        bool counted = countAdaptivePairs(
            nchip, state, active_indices, pair_result.cut, pair_chi,
            cache_available ? &pair_validity : nullptr, total_pairs, bad_pairs);
        if (!counted && cache_available) {
            std::vector<float>().swap(pair_chi);
            std::vector<bool>().swap(pair_validity);
            counted = countAdaptivePairs(
                nchip, state, active_indices, pair_result.cut, pair_chi,
                nullptr, total_pairs, bad_pairs);
        }
        if (!counted) {
            Internal::PSFUpperElbowHistogramResult allocation_failure;
            allocation_failure.status =
                Internal::PSFUpperElbowStatus::AllocationFailure;
            logAdaptiveHistogram(
                "PSF_ADAPTIVE_FRACTION", allocation_failure, "FAIL_OPEN");
            return active_indices;
        }
        std::vector<float>().swap(pair_chi);
        std::vector<bool>().swap(pair_validity);

        std::vector<double> fraction_values;
        std::size_t positive_fraction_count = 0;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            for (int star_index : active_indices[chip_index]) {
                const std::size_t denominator =
                    total_pairs[chip_index][star_index];
                if (denominator == 0U) continue;
                const double fraction = static_cast<double>(
                    bad_pairs[chip_index][star_index])
                    / static_cast<double>(denominator);
                chip.selection[star_index].bad_pair_fraction = fraction;
                fraction_values.push_back(fraction);
                if (fraction > 0.0) positive_fraction_count++;
            }
        }

        bool apply_fraction_cut = false;
        Internal::PSFUpperElbowHistogramResult fraction_result;
        if (positive_fraction_count == 0U) {
            fraction_result.finite_value_count = fraction_values.size();
            fraction_result.status =
                Internal::PSFUpperElbowStatus::NoFDSamples;
            logAdaptiveHistogram(
                "PSF_ADAPTIVE_FRACTION",
                fraction_result,
                fraction_values.empty()
                    ? "NO_DENOMINATORS"
                    : "ALL_ZERO_PASS");
        } else {
            const Internal::PSFUpperElbowHistogramConfig fraction_config = {
                LensingConfig::psf_bad_fraction_valid_peak_fraction,
                true,
                true,
                true,
                0U,
                LensingConfig::psf_adaptive_elbow_search_height_fraction};
            apply_fraction_cut = Internal::estimatePSFUpperElbowCut(
                fraction_values, fraction_config, fraction_result);
            logAdaptiveHistogram(
                "PSF_ADAPTIVE_FRACTION",
                fraction_result,
                apply_fraction_cut ? "APPLY" : "FAIL_OPEN");
        }

        ActiveIndicesByChip proposed_indices(static_cast<std::size_t>(nchip));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const std::vector<int>& active = active_indices[chip_index];
            std::vector<double> fractions(active.size(), 0.0);
            std::vector<bool> has_denominator(active.size(), false);
            for (std::size_t index = 0; index < active.size(); ++index) {
                const int star_index = active[index];
                has_denominator[index] =
                    total_pairs[chip_index][star_index] > 0U;
                fractions[index] =
                    state.chips[chip_index]
                        .selection[star_index].bad_pair_fraction;
            }
            Internal::PSFType3ChipSelection chip_selection =
                Internal::selectPSFType3FractionSurvivors(
                    fractions,
                    has_denominator,
                    apply_fraction_cut,
                    fraction_result.cut,
                    0);
            std::size_t recovered = 0;
            if (apply_fraction_cut && chip_selection.retained_count < active.size()) {
                std::vector<Internal::MorphologyCandidate> candidates;
                candidates.reserve(active.size());
                for (std::size_t j = 0; j < active.size(); ++j) {
                    candidates.push_back(morphologyCandidate(state.chips[chip_index], active[j]));
                    if (!has_denominator[j]) fractions[j] = std::numeric_limits<double>::quiet_NaN();
                }
                recovered = Internal::recoverType4Peers(
                    candidates, pair_result.cut, chip_selection.selected, fractions);
                chip_selection.retained_count += recovered;
            }
            // Keep the existing minimum both before field fitting and after
            // any spatial rejections. Sparse CCDs cannot borrow another CCD.
            if (chip_selection.retained_count < LensingConfig::nstar_min_local) {
                chip_selection.rejected_by_minimum = true;
                chip_selection.retained_count = 0;
                std::fill(chip_selection.selected.begin(), chip_selection.selected.end(), false);
            }
            double fraction_sum = 0.0;
            double fraction_maximum = 0.0;
            for (std::size_t index = 0; index < active.size(); ++index) {
                if (!has_denominator[index]) continue;
                fraction_sum += fractions[index];
                fraction_maximum = std::max(
                    fraction_maximum, fractions[index]);
            }
            const double fraction_mean = chip_selection.finite_pair_count > 0U
                ? fraction_sum
                    / static_cast<double>(chip_selection.finite_pair_count)
                : 0.0;
            for (std::size_t index = 0;
                 index < chip_selection.selected.size(); ++index) {
                if (chip_selection.selected[index]) {
                    proposed_indices[chip_index].push_back(active[index]);
                }
            }
            std::cout << "PSF_ADAPTIVE_FRACTION_CHIP ccdnum="
                      << ccdnums[chip_index]
                      << " active=" << active.size()
                      << " finite_denominator="
                      << chip_selection.finite_pair_count
                      << " mean=" << fraction_mean
                      << " max=" << fraction_maximum
                      << " recovered=" << recovered
                      << " selected=" << chip_selection.retained_count
                      << " minimum_reject="
                      << (chip_selection.rejected_by_minimum ? 1 : 0)
                      << " decision="
                      << (chip_selection.rejected_by_minimum
                              ? "REJECT_MINIMUM"
                              : (chip_selection.finite_pair_count == 0U
                                     ? "NO_FINITE_PAIRS"
                                     : "KEEP"))
                      << std::endl;
        }
        return proposed_indices;
    }

    // ==========================================
    // Function: Select PSF stars with the historical F77 algorithm
    // Method: Normalize every numerically safe candidate, form the single
    //         exposure chi threshold, and keep only each chip's largest group.
    // ==========================================
    void starSelectionF77(
        int nchip,
        const std::vector<std::string>& imageFiles,
        ExposurePSFState& state) {
        std::vector<std::vector<Internal::F77PSFCandidateView>> candidates(
            static_cast<std::size_t>(nchip));
        int safe_candidate_count = 0;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[chip_index]);
            ChipPSFState& chip = state.chips[chip_index];
            int invalid_candidate_count = 0;
            candidates[chip_index].reserve(chip.selection.size());
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                Internal::StarSelectionState& selection =
                    chip.selection[star_index];
                selection.in_size_locus = false;
                selection.selected_group = false;
                selection.selected_press = false;
                selection.gaia_matched = false;
                selection.min_chi = 1000.0f;
                selection.bad_pair_fraction = 0.0;
                selection.knn.clear();
                Internal::F77PSFCandidateView candidate;
                if (!Internal::prepareF77PSFCandidate(
                        star_index,
                        state.getStarPara(chip_index, star_index, 4),
                        selection.full_power_sum,
                        state.getStarPara(chip_index, star_index, 7),
                        selection.chi_window,
                        candidate)) {
                    state.getStarPara(chip_index, star_index, 4) = -1.0;
                    std::vector<float>().swap(selection.chi_window);
                    invalid_candidate_count++;
                    continue;
                }
                selection.in_size_locus = true;
                candidates[chip_index].push_back(candidate);
                safe_candidate_count++;
            }
            std::cout << "PSF_F77_CHIP ccdnum=" << ccdnum
                      << " invalid_candidates=" << invalid_candidate_count
                      << " safe_candidates=" << candidates[chip_index].size()
                      << '\n';
        }

        if (!Internal::hasMinimumF77PSFCandidates(
                static_cast<std::size_t>(safe_candidate_count),
                LensingConfig::nstar_min)) {
            std::cout << "PSF_F77_EXPOSURE candidates=" << safe_candidate_count
                      << " decision=REJECT_MINIMUM\n";
            rejectExposureCandidates(state);
            return;
        }

        Internal::F77PSFPairStatistics statistics;
        if (!Internal::computeF77PSFPairStatistics(candidates, statistics)
            || statistics.threshold_pair_chi.size() <= 4U) {
            std::cout << "PSF_F77_EXPOSURE decision=REJECT_INVALID_PAIRS\n";
            rejectExposureCandidates(state);
            return;
        }
        float peak = 0.0f;
        float width = 0.0f;
        NumericalRecipes::getPeakWidthLowSide(
            statistics.threshold_pair_chi, peak, width);
        const float chi_threshold = peak + 4.0f * width;
        if (!std::isfinite(peak) || !std::isfinite(width)
            || !std::isfinite(chi_threshold)) {
            std::cout << "PSF_F77_EXPOSURE decision=REJECT_INVALID_THRESHOLD\n";
            rejectExposureCandidates(state);
            return;
        }

        std::vector<std::vector<int>> selected;
        if (!Internal::selectF77PSFLargestGroups(
                candidates, statistics, chi_threshold,
                LensingConfig::nstar_min_local, selected)) {
            std::cout << "PSF_F77_EXPOSURE decision=REJECT_INVALID_GRAPH\n";
            rejectExposureCandidates(state);
            return;
        }
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[chip_index]);
            ChipPSFState& chip = state.chips[chip_index];
            std::vector<bool> keep(
                static_cast<std::size_t>(state.getNStar(chip_index)), false);
            for (int star_index : selected[chip_index]) keep[star_index] = true;
            for (std::size_t compact_index = 0;
                 compact_index < candidates[chip_index].size();
                 ++compact_index) {
                const int original_index =
                    candidates[chip_index][compact_index].star_index;
                chip.selection[original_index].min_chi =
                    statistics.min_chi[chip_index][compact_index];
            }
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                Internal::StarSelectionState& selection =
                    chip.selection[star_index];
                selection.selected_group = keep[star_index];
                state.getStarPara(chip_index, star_index, 4) =
                    keep[star_index] ? 1.0 : -1.0;
                if (!keep[star_index]) {
                    std::vector<float>().swap(selection.chi_window);
                }
            }
            std::cout << "PSF_F77_CHIP ccdnum=" << ccdnum
                      << " selected=" << selected[chip_index].size()
                      << " threshold=" << chi_threshold << '\n';
        }
    }

    // ==========================================
    // Function: Select PSF stars from quality-valid candidates
    // Method: Apply common Gaia/star-area/minChi selection, dispatch grouping and the
    //         shared policy, then publish the pre-PRESS selected distribution.
    // ==========================================
    void starSelection(
        int nchip,
        const std::vector<std::string>& imageFiles,
        const std::string& dirOutput,
        ExposurePSFState& state) {
        if constexpr (LensingConfig::PsfGroupingType == 1) {
            (void)dirOutput;
            starSelectionF77(nchip, imageFiles, state);
            return;
        }
        int quality_valid_count = 0;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            for (int star_index = 0; star_index < state.getNStar(chip_index); ++star_index) {
                if (state.getStarPara(chip_index, star_index, 4) > 0.0) {
                    quality_valid_count++;
                }
            }
        }
        const auto rejectBeforeGrouping = [&](const char* reason) {
            if constexpr (LensingConfig::PsfGroupingType == 4) {
                for (const std::string& image : imageFiles) {
                    clearMorphologyMap(dirOutput, UniversalUtils::getPrefix(image), reason);
                }
            }
            rejectExposureCandidates(state);
        };
        if (quality_valid_count < LensingConfig::psf_exposure_min_candidates) {
            rejectBeforeGrouping("EXPOSURE_BELOW_MINIMUM");
            return;
        }

        std::vector<Internal::PSFCountSample> count_samples;
        count_samples.reserve(static_cast<std::size_t>(quality_valid_count));
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            const std::vector<std::array<double, 2>> gaia_xy =
                readAstrometryGaiaPositions(imageFiles[chip_index], dirOutput);
            for (int star_index = 0; star_index < state.getNStar(chip_index); ++star_index) {
                if (state.getStarPara(chip_index, star_index, 4) <= 0.0) continue;
                Internal::StarSelectionState& selection = chip.selection[star_index];
                selection.gaia_matched = Internal::hasNearestGaiaMatch(
                    state.getStarPara(chip_index, star_index, 1),
                    state.getStarPara(chip_index, star_index, 2),
                    gaia_xy,
                    LensingConfig::psf_gaia_match_radius_pix);
                const int star_area = static_cast<int>(std::llround(
                    state.getStarPara(
                        chip_index,
                        star_index,
                        ChipPSFState::star_area_index)));
                count_samples.push_back({
                    star_area,
                    selection.gaia_matched});
            }
        }

        Internal::PSFCountLocus locus;
        Internal::PSFCountLocusDiagnostics locus_diagnostics;
        const Internal::PSFCountLocusConfig locus_config = {
            LensingConfig::psf_count_pilot_clip_sigma,
            LensingConfig::psf_count_pilot_clip_iterations,
            LensingConfig::psf_count_zero_mad_quantile,
            LensingConfig::psf_count_hist_range_sigma,
            LensingConfig::psf_count_locus_sigma,
            LensingConfig::psf_count_locus_min_samples,
            LensingConfig::psf_gaia_locus_min_matches};
        if (!Internal::estimatePSFCountLocus(
                count_samples,
                locus_config,
                locus,
                &locus_diagnostics)) {
            rejectBeforeGrouping("NO_AREA_LOCUS");
            return;
        }

        const std::string prefix_e =
            UniversalUtils::getPrefixExpo(imageFiles[0]);
        std::vector<int> ccdnums;
        ccdnums.reserve(static_cast<std::size_t>(nchip));
        for (const std::string& image_file : imageFiles) {
            ccdnums.push_back(UniversalUtils::getChipId(image_file));
        }
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            ChipPSFState& chip = state.chips[chip_index];
            for (int star_index = 0; star_index < state.getNStar(chip_index); ++star_index) {
                Internal::StarSelectionState& selection = chip.selection[star_index];
                selection.selected_group = false;
                selection.selected_press = false;
                selection.knn.clear();
                selection.min_chi = std::numeric_limits<float>::infinity();
                selection.bad_pair_fraction = 0.0;
                if (state.getStarPara(chip_index, star_index, 4) <= 0.0) continue;

                const double star_area = state.getStarPara(
                    chip_index,
                    star_index,
                    ChipPSFState::star_area_index);
                selection.in_size_locus =
                    star_area > locus.lower && star_area < locus.upper;
                if (!selection.in_size_locus
                    || selection.full_power_sum <= 0.0
                    || selection.chi_window.empty()) {
                    state.getStarPara(chip_index, star_index, 4) = -1.0;
                    std::vector<float>().swap(selection.chi_window);
                    continue;
                }
                const double inverse_sum = 1.0 / selection.full_power_sum;
                for (float& value : selection.chi_window) {
                    value = static_cast<float>(static_cast<double>(value) * inverse_sum);
                }
            }
        }

        ActiveIndicesByChip active_indices =
            buildMinChiActiveIndices(nchip, state);
        std::size_t minchi_survivor_total = 0;
        for (const std::vector<int>& chip_indices : active_indices) {
            minchi_survivor_total += chip_indices.size();
        }
        std::vector<int> minchi_survivor_star_areas;
        minchi_survivor_star_areas.reserve(minchi_survivor_total);
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            for (int star_index : active_indices[chip_index]) {
                minchi_survivor_star_areas.push_back(
                    static_cast<int>(std::llround(
                        state.getStarPara(
                            chip_index,
                            star_index,
                            ChipPSFState::star_area_index))));
            }
        }
        Internal::populateMinChiSurvivorCountHistogram(
            minchi_survivor_star_areas, locus_diagnostics);
        if constexpr (LensingConfig::PsfGroupingType == 4) {
            const ActiveIndicesByChip proposed = selectAdaptivePairFractionCandidates(
                nchip, ccdnums, state, std::move(active_indices));
            commitAdaptivePairSelection(
                nchip, imageFiles, dirOutput, ccdnums, proposed, state);
        } else {
            ExposureGroups groups_by_chip;
            if constexpr (LensingConfig::PsfGroupingType == 2) {
                groups_by_chip = groupStarsThresholdGraph(
                    nchip, state, active_indices);
            } else {
                groups_by_chip = groupStarsKNN(
                    nchip, state, active_indices);
            }
            applySharedGroupSelection(nchip, groups_by_chip, state);
        }

        std::vector<int> selected_group_star_areas;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const ChipPSFState& chip = state.chips[chip_index];
            for (int star_index = 0;
                 star_index < state.getNStar(chip_index); ++star_index) {
                if (chip.selection[star_index].selected_group) {
                    selected_group_star_areas.push_back(
                        static_cast<int>(std::llround(
                            state.getStarPara(
                                chip_index,
                                star_index,
                                ChipPSFState::star_area_index))));
                }
            }
        }
        Internal::populateSelectedGroupCountHistogram(
            selected_group_star_areas, locus_diagnostics);
        writePSFCountLocusSVG(
            dirOutput, prefix_e, locus, locus_diagnostics);
    }

    // ==========================================
    // Structure: Hold one chip's ordered polynomial fitting samples
    // Method: Preserve original candidate indices alongside positions and
    //         contiguous row-major power stamps.
    // ==========================================
    struct ChipFitSamples {
        std::vector<int> star_indices;
        std::vector<std::array<double, 2>> positions;
        std::vector<float> power;
        std::vector<double> snr;
    };

    // ==========================================
    // Function: Read fitting samples directly into their final order
    // Method: Gather only the requested Stage 4 planes after checking the full cube depth.
    // ==========================================
    static void readSelectedPower(int chip_index, const std::vector<int>& indices,
                                  const std::vector<std::string>& imageFiles,
                                  const std::string& dirOutput, const ExposurePSFState& state,
                                  std::vector<float>& power) {
        const std::string filename = OutputLayout::chipPath(
            dirOutput, "stamps/fits_StarCanP", UniversalUtils::getPrefix(imageFiles[chip_index]),
            "_star_can_power.fits");
        FitsIO::StampCubeReader input;
        openPowerCube(input, filename, state.getNStar(chip_index), "read PSF star-power cube");
        if (!input.readSelected(indices, power) || !input.close()) {
            MPIFailure::abortWorld("read selected PSF powers", filename);
        }
    }

    // ==========================================
    // Function: Gather an ordered subset of one chip's fitting samples
    // Method: Keep each position aligned with its untouched full power
    //         stamp and, for Type 4, its Stage 3 signal-to-noise ratio.
    // ==========================================
    static bool buildChipFitSamples(
        int chip_index,
        const std::vector<int>& selected_indices,
        const std::vector<std::string>& imageFiles,
        const std::string& dirOutput,
        const ExposurePSFState& state,
        ChipFitSamples& samples) {
        samples = {};
        const int ns = LensingConfig::ns;
        const int pixel_count = ns * ns;
        samples.star_indices.reserve(selected_indices.size());
        samples.positions.reserve(selected_indices.size());
        readSelectedPower(chip_index, selected_indices, imageFiles, dirOutput, state, samples.power);
        for (int star_index : selected_indices) {
            if (star_index < 0 || star_index >= state.getNStar(chip_index)) return false;
            const double x = state.getStarPara(chip_index, star_index, 1);
            const double y = state.getStarPara(chip_index, star_index, 2);
            const double size = state.getStarPara(chip_index, star_index, 7);
            const double e1 = state.getStarPara(chip_index, star_index, 8);
            const double e2 = state.getStarPara(chip_index, star_index, 9);
            const std::size_t offset = samples.positions.size() * pixel_count;
            if (!isFinitePSFStar(
                    samples.power, offset, pixel_count, x, y, size, e1, e2)) {
                return false;
            }
            samples.star_indices.push_back(star_index);
            samples.positions.push_back({x, y});
            if constexpr (LensingConfig::PsfGroupingType == 4) {
                samples.snr.push_back(state.getStarPara(chip_index, star_index, 3));
            }
        }
        return true;
    }

    // ==========================================
    // Function: Fit one ordered chip sample set and compute leverage
    // Method: Use the runtime coordinate convention and the same Type 4
    //         weight rule in the initial fit and any optional PRESS refit.
    // ==========================================
    static LinearSolve::SolveStatus fitChipSamples(
        const ChipFitSamples& samples,
        std::vector<double>& coefficients,
        std::vector<double>& leverage,
        LinearSolve::SolveDiagnostics& diagnostics) {
        const int sample_count = static_cast<int>(samples.star_indices.size());
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        if (lensing.psf_type == 1 || lensing.psf_type == 2) {
            std::vector<double> weights;
            if constexpr (LensingConfig::PsfGroupingType == 4) {
                weights = Internal::type4FitWeights(samples.snr);
            }
            return Internal::fitPSFCoefficients(
                sample_count, samples.power, samples.positions,
                LensingConfig::ns, LensingConfig::npl,
                lensing.chipnx, lensing.chipny, lensing.psf_type == 1,
                coefficients, &diagnostics, &leverage, weights);
        }
        MPIFailure::abortWorld(
            "fit PRESS PSF model",
            "psf_type=" + std::to_string(lensing.psf_type));
        return LinearSolve::SolveStatus::FailedSolver;
    }

    // ==========================================
    // Function: Mark one chip invalid after a PRESS fitting failure
    // Method: Clear cached fit products and reject every group-selected candidate.
    // ==========================================
    static void invalidatePressChip(int chip_index, ExposurePSFState& state) {
        ChipPSFState& chip = state.chips[chip_index];
        chip.fit.clear();
        for (int star_index = 0; star_index < state.getNStar(chip_index); ++star_index) {
            if (chip.selection[star_index].selected_group) {
                state.getStarPara(chip_index, star_index, 4) = -1.0;
                std::vector<float>().swap(
                    chip.selection[star_index].chi_window);
            }
            chip.selection[star_index].selected_press = false;
        }
    }

    // ==========================================
    // Function: Handle a failed initial PSF fit without changing F77 selection
    // Method: Preserve Type-1 group/final flags for compatibility diagnostics;
    //         retain the existing modern behavior of invalidating the whole chip.
    // ==========================================
    static void handleInitialFitFailure(
        int chip_index,
        ExposurePSFState& state) {
        if constexpr (LensingConfig::PsfGroupingType == 1) {
            state.chips[chip_index].fit.clear();
        } else {
            invalidatePressChip(chip_index, state);
        }
    }

    // ==========================================
    // Function: Build the initial all-selected-star fit cache for one chip
    // Method: Gather grouping survivors, fit once with Cpp runtime geometry,
    //         and initialize final-selection flags independently of PRESS.
    // ==========================================
    static bool buildInitialFitCache(
        int chip_index, ChipFitSamples& samples,
        const std::vector<std::string>& imageFiles,
        const std::string& dirOutput,
        ExposurePSFState& state) {
        const int ccdnum = UniversalUtils::getChipId(imageFiles[chip_index]);
        ChipPSFState& chip = state.chips[chip_index];
        chip.fit.clear();
        std::vector<int> selected_indices;
        for (int star_index = 0;
             star_index < state.getNStar(chip_index); ++star_index) {
            Internal::StarSelectionState& selection =
                chip.selection[star_index];
            selection.selected_press =
                LensingConfig::PsfGroupingType == 1
                && selection.selected_group;
            selection.press_raw_score = 0.0;
            selection.press_standardized_score = 0.0;
            selection.leverage = 0.0;
            if (selection.selected_group) selected_indices.push_back(star_index);
        }
        if (static_cast<int>(selected_indices.size())
            < LensingConfig::nstar_min_local) {
            handleInitialFitFailure(chip_index, state);
            return false;
        }

        if (!buildChipFitSamples(
                chip_index, selected_indices, imageFiles, dirOutput, state, samples)) {
            LinearSolve::reportFailure(
                "PSFModel::buildInitialFitCache",
                LinearSolve::SolveStatus::FailedSolver,
                "ccdnum=" + std::to_string(ccdnum)
                    + " reason=INVALID_SELECTED_SAMPLE action="
                    + (LensingConfig::PsfGroupingType == 1
                        ? "KEEP_F77_SELECTION_UNFITTED"
                        : "MARK_CHIP_INVALID"));
            handleInitialFitFailure(chip_index, state);
            return false;
        }

        LinearSolve::SolveDiagnostics diagnostics;
        std::vector<double> coefficients;
        std::vector<double> leverage;
        const LinearSolve::SolveStatus status = fitChipSamples(
            samples, coefficients, leverage, diagnostics);
        if (status != LinearSolve::SolveStatus::Normal) {
            LinearSolve::reportFailure(
                "PSFModel::buildInitialFitCache", status,
                "ccdnum=" + std::to_string(ccdnum) + " "
                    + LinearSolve::diagnosticsContext(diagnostics)
                    + " action="
                    + (LensingConfig::PsfGroupingType == 1
                        ? "KEEP_F77_SELECTION_UNFITTED"
                        : "MARK_CHIP_INVALID"));
            handleInitialFitFailure(chip_index, state);
            return false;
        }

        chip.fit.valid = true;
        chip.fit.initial_star_count =
            static_cast<int>(samples.star_indices.size());
        chip.fit.star_indices = samples.star_indices;
        chip.fit.coefficients = std::move(coefficients);
        chip.fit.leverage = std::move(leverage);
        for (std::size_t local_index = 0;
             local_index < chip.fit.star_indices.size(); ++local_index) {
            const int star_index = chip.fit.star_indices[local_index];
            chip.selection[star_index].selected_press = true;
            chip.selection[star_index].leverage = chip.fit.leverage[local_index];
            state.getStarPara(chip_index, star_index, 4) = 1.0;
        }
        return true;
    }

    // ==========================================
    // Function: Name one non-mutating PRESS removal decision
    // Method: Map the pure safeguard result to a stable diagnostic label.
    // ==========================================
    static const char* pressRemovalDecisionName(
        Internal::PressRemovalDecision decision) {
        switch (decision) {
            case Internal::PressRemovalDecision::Disabled: return "DISABLED";
            case Internal::PressRemovalDecision::NoOutliers: return "NO_OUTLIER";
            case Internal::PressRemovalDecision::TooManyOutliers: return "TOO_MANY_OUTLIERS";
            case Internal::PressRemovalDecision::WouldUnderrunMinimum: return "WOULD_UNDERRUN_MINIMUM";
            case Internal::PressRemovalDecision::Apply: return "APPLY";
        }
        return "UNKNOWN";
    }

    // ==========================================
    // Function: Apply optional exposure-wide standardized PRESS cleanup
    // Method: Preserve a valid first fit, propose removals from leverage-corrected
    //         scores, guard them, refit in temporary state, and commit on success.
    // ==========================================
    void applyPressSelection(
        int nchip,
        const std::vector<std::string>& imageFiles,
        const std::string& dirOutput,
        ExposurePSFState& state) {
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        const int ns = LensingConfig::ns;
        const int pixel_count = ns * ns;
        const Internal::PSFChiWindow chi_window =
            Internal::getPSFChiWindow(ns);
        std::vector<float> exposure_standardized_scores;

        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[chip_index]);
            ChipPSFState& chip = state.chips[chip_index];
            ChipFitSamples samples;
            if (!buildInitialFitCache(chip_index, samples, imageFiles, dirOutput, state)) continue;
            if constexpr (LensingConfig::PsfGroupingType == 1) continue;

            const std::vector<double>& coefficients = chip.fit.coefficients;
            const std::vector<double>& leverage = chip.fit.leverage;

            bool loo_valid = true;
            std::vector<float> chip_standardized_scores;
            chip_standardized_scores.reserve(samples.star_indices.size());
            for (int local_index = 0;
                 local_index < static_cast<int>(samples.star_indices.size());
                 ++local_index) {
                double x = samples.positions[local_index][0];
                double y = samples.positions[local_index][1];
                if (lensing.psf_type == 1) {
                    x = 2.0 * (x / static_cast<double>(lensing.chipnx)) - 1.0;
                    y = 2.0 * (y / static_cast<double>(lensing.chipny)) - 1.0;
                }
                std::vector<float> model;
                std::vector<float> constant_model;
                getPSFModel(
                    ns, LensingConfig::npl, coefficients,
                    x, y, model, constant_model);
                double squared_sum = 0.0;
                for (int row = chi_window.first;
                     row <= chi_window.last && loo_valid; ++row) {
                    for (int column = chi_window.first;
                         column <= chi_window.last; ++column) {
                        const int pixel = row * ns + column;
                        const double observed = samples.power[
                            static_cast<std::size_t>(local_index) * pixel_count + pixel];
                        double loo_residual = 0.0;
                        double loo_model = 0.0;
                        if (!Internal::computeAnalyticLOO(
                                observed, model[pixel], leverage[local_index],
                                LensingConfig::psf_loo_min_denom,
                                loo_residual, loo_model)) {
                            loo_valid = false;
                            break;
                        }
                        squared_sum += loo_residual * loo_residual;
                    }
                }
                if (!loo_valid) break;
                const double raw_press_score = std::sqrt(
                    squared_sum / static_cast<double>(chi_window.pixelCount()));
                double standardized_press_score = 0.0;
                if (!Internal::computeLeverageStandardizedPress(
                        raw_press_score, leverage[local_index],
                        LensingConfig::psf_loo_min_denom,
                        standardized_press_score)) {
                    loo_valid = false;
                    break;
                }
                const int original_index = samples.star_indices[local_index];
                chip.selection[original_index].press_raw_score = raw_press_score;
                chip.selection[original_index].press_standardized_score = standardized_press_score;
                chip.selection[original_index].leverage = leverage[local_index];
                chip_standardized_scores.push_back(static_cast<float>(standardized_press_score));
            }
            if (!loo_valid) {
                LinearSolve::reportFailure(
                    "PSFModel::applyPressSelection",
                    LinearSolve::SolveStatus::FailedIllConditioned,
                    "ccdnum=" + std::to_string(ccdnum)
                        + " reason=INVALID_LOO action=MARK_CHIP_INVALID");
                invalidatePressChip(chip_index, state);
                continue;
            }

            exposure_standardized_scores.insert(
                exposure_standardized_scores.end(),
                chip_standardized_scores.begin(), chip_standardized_scores.end());
        }

        if constexpr (LensingConfig::PsfGroupingType == 1) {
            std::cout << "PSF_F77_PRESS decision=SKIP_REJECTION_INITIAL_FITS_ONLY\n";
            return;
        }
        const float press_threshold = estimateUpperTailThreshold(
            exposure_standardized_scores, LensingConfig::psf_press_sigma_cut);
        std::cout << "PSF_PRESS exposure standardized_scores="
                  << exposure_standardized_scores.size()
                  << " threshold=" << press_threshold << std::endl;
        for (int chip_index = 0; chip_index < nchip; ++chip_index) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[chip_index]);
            ChipPSFState& chip = state.chips[chip_index];
            if (!chip.fit.valid) continue;

            const std::vector<int> first_fit_indices = chip.fit.star_indices;
            std::vector<int> rejected_indices;
            std::vector<int> retained_indices;
            retained_indices.reserve(chip.fit.star_indices.size());
            for (int star_index : chip.fit.star_indices) {
                const bool retained = std::isfinite(
                        chip.selection[star_index].press_standardized_score)
                    && chip.selection[star_index].press_standardized_score <= press_threshold;
                if (retained) {
                    retained_indices.push_back(star_index);
                } else {
                    rejected_indices.push_back(star_index);
                }
            }

            const Internal::PressRemovalDecision decision = Internal::decidePressRemoval(
                LensingConfig::psf_press_rejection_enabled,
                static_cast<int>(first_fit_indices.size()),
                static_cast<int>(rejected_indices.size()),
                LensingConfig::nstar_min_local,
                LensingConfig::psf_press_max_removals);
            if (decision != Internal::PressRemovalDecision::Apply) {
                chip.fit.press_removed_any = false;
                std::cout << "PSF_PRESS ccdnum=" << ccdnum
                          << " first_fit=" << first_fit_indices.size()
                          << " flagged=" << rejected_indices.size()
                          << " decision=" << pressRemovalDecisionName(decision)
                          << " final=" << first_fit_indices.size() << std::endl;
                continue;
            }

            ChipFitSamples retained_samples;
            if (!buildChipFitSamples(
                    chip_index, retained_indices, imageFiles, dirOutput, state,
                    retained_samples)) {
                LinearSolve::reportFailure(
                    "PSFModel::applyPressSelectionRefit",
                    LinearSolve::SolveStatus::FailedSolver,
                    "ccdnum=" + std::to_string(ccdnum)
                        + " reason=INVALID_RETAINED_SAMPLE action=PRESS_REFIT_FALLBACK");
                chip.fit.press_removed_any = false;
                std::cout << "PSF_PRESS ccdnum=" << ccdnum
                          << " first_fit=" << first_fit_indices.size()
                          << " flagged=" << rejected_indices.size()
                          << " decision=PRESS_REFIT_FALLBACK final="
                          << first_fit_indices.size() << std::endl;
                continue;
            }

            LinearSolve::SolveDiagnostics diagnostics;
            std::vector<double> coefficients;
            std::vector<double> leverage;
            const LinearSolve::SolveStatus status = fitChipSamples(
                retained_samples, coefficients, leverage, diagnostics);
            if (status != LinearSolve::SolveStatus::Normal) {
                LinearSolve::reportFailure(
                    "PSFModel::applyPressSelectionRefit", status,
                    "ccdnum=" + std::to_string(ccdnum) + " "
                        + LinearSolve::diagnosticsContext(diagnostics)
                        + " action=PRESS_REFIT_FALLBACK");
                chip.fit.press_removed_any = false;
                std::cout << "PSF_PRESS ccdnum=" << ccdnum
                          << " first_fit=" << first_fit_indices.size()
                          << " flagged=" << rejected_indices.size()
                          << " decision=PRESS_REFIT_FALLBACK final="
                          << first_fit_indices.size() << std::endl;
                continue;
            }

            if (!chip.fit.tryCommitPressRefit(
                    true, retained_samples.star_indices,
                    std::move(coefficients), std::move(leverage))) {
                LinearSolve::reportFailure(
                    "PSFModel::applyPressSelectionRefit",
                    LinearSolve::SolveStatus::FailedSolver,
                    "ccdnum=" + std::to_string(ccdnum)
                        + " reason=INVALID_REFIT_CACHE action=PRESS_REFIT_FALLBACK");
                chip.fit.press_removed_any = false;
                continue;
            }

            std::vector<bool> retained_mask(
                static_cast<std::size_t>(state.getNStar(chip_index)), false);
            for (int star_index : chip.fit.star_indices) retained_mask[star_index] = true;
            for (int star_index : first_fit_indices) {
                const bool retained = retained_mask[star_index];
                chip.selection[star_index].selected_press = retained;
                state.getStarPara(chip_index, star_index, 4) = retained ? 1.0 : -1.0;
                if (!retained) {
                    std::vector<float>().swap(chip.selection[star_index].chi_window);
                }
            }
            for (std::size_t local_index = 0;
                 local_index < chip.fit.star_indices.size(); ++local_index) {
                const int original_index = chip.fit.star_indices[local_index];
                chip.selection[original_index].leverage = chip.fit.leverage[local_index];
            }
            std::cout << "PSF_PRESS ccdnum=" << ccdnum
                      << " first_fit=" << first_fit_indices.size()
                      << " flagged=" << rejected_indices.size()
                      << " decision=REMOVAL_APPLIED final="
                      << chip.fit.star_indices.size() << std::endl;
        }
    }

    // ==========================================
    // Function: Assemble exposure-wide selected-star Fourier power
    // Method: Read selected planes in chip and star order, writing at most one
    //         batch at a time without materializing the exposure twice.
    // ==========================================
    void plotStarExpo(int nchip, const std::vector<std::string>& imageFiles,
                      const std::string& dirOutput, ExposurePSFState& state) {
        if (nchip <= 0) return;
        const int ns = LensingConfig::ns;
        const auto prefix_e = UniversalUtils::getPrefixExpo(imageFiles.front());
        FitsIO::StampCubeWriter output(
            dirOutput + "/stamps/fits_StarP/" + prefix_e + "_star_power_expo.fits", ns, ns);
        int ntot = 0;
        std::vector<float> star;
        for (int ichip = 0; ichip < nchip; ++ichip) {
            const int nstar = state.getNStar(ichip);
            if (nstar == 0) continue;

            const auto prefix = UniversalUtils::getPrefix(imageFiles[ichip]);
            const auto path = OutputLayout::chipPath(
                dirOutput, "stamps/fits_StarCanP", prefix, "_star_can_power.fits");
            FitsIO::StampCubeReader input;
            FitsIO::StampCubeShape shape;
            if (!input.open(path, shape) || !shape.matches(ns, ns, nstar)) {
                MPIFailure::abortWorld("read exposure PSF star-power cube", path);
            }
            for (int i = 0; i < nstar; ++i) {
                if (state.getStarPara(ichip, i, 4) <= 0.0) continue;
                if (!input.read(i, 1, star)) MPIFailure::abortWorld("read PSF power stamp", path);
                output.append(star);
                ++ntot;
            }
            if (!input.close()) MPIFailure::abortWorld("close PSF power cube", path);
        }
        output.finish(ntot);
    }

    // ==========================================
    // Function: Publish exposure-level star diagnostics and PSF visualization
    // Method: Aggregate selected stars and route text/FITS products through
    //         checked main-process writers.
    // ==========================================
    void plotStars(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, int nc, const std::vector<std::array<double, 4>>& p_chip, ExposurePSFState& state) {
        (void)nc;
        int nm = 1000;
        int nstar_min_local = LensingConfig::nstar_min_local;

        std::string prefix_e = UniversalUtils::getPrefixExpo(imageFiles[0]);
        // prefix_dir inlined: per-type stamps/ subdirs (reorganized layout)

        std::string info_filename = dirOutput + "/stamps/dat_StarInfo/" + prefix_e + "_star_info_expo.dat";
        MainIO::OutputFile outfile(info_filename);
        outfile << std::setprecision(10);

        outfile << "# ccdnum nstar FWHM e1 e2 chi_d\n";

        const std::size_t initial_star_capacity = checkedElementCount(
            {static_cast<std::size_t>(
                 RuntimeConfigStore::get().lensing.nmax_chip),
             static_cast<std::size_t>(LensingConfig::nstar_max)},
            "reserve exposure PSF diagnostics");
        std::vector<std::array<double, 5>> sk;
        sk.reserve(initial_star_capacity);

        for (int k = 0; k < nchip; ++k) {
            const int ccdnum = UniversalUtils::getChipId(imageFiles[k]);
            double FWHM_ave = 0.0;
            double e1_ave = 0.0;
            double e2_ave = 0.0;
            double chi_d_ave = 0.0;
            int nums = 0;
            int prev_idx = -1;

            for (int i = 0; i < state.getNStar(k); ++i) {
                if (state.getStarPara(k, i, 4) <= 0.0) continue;
                nums++;
                sk.push_back({
                    state.getStarPara(k, i, 5),
                    state.getStarPara(k, i, 6),
                    state.getStarPara(k, i, 7),
                    state.getStarPara(k, i, 8),
                    state.getStarPara(k, i, 9)
                });

                FWHM_ave += state.getStarPara(k, i, 10);
                e1_ave += state.getStarPara(k, i, 8);
                e2_ave += state.getStarPara(k, i, 9);
                if (nums >= 2 && prev_idx != -1) {
                    chi_d_ave += Internal::normalizedChiDistance(
                        state.chips[k].selection[i].chi_window,
                        state.chips[k].selection[prev_idx].chi_window);
                }
                prev_idx = i;
            }

            if (nums >= nstar_min_local) {
                FWHM_ave /= nums;
                e1_ave /= nums;
                e2_ave /= nums;
                chi_d_ave /= (nums - 1.0);
                outfile << ccdnum << " " << nums << " "
                        << std::scientific << std::setprecision(10)
                        << FWHM_ave << " " << e1_ave << " " << e2_ave << " " << chi_d_ave << "\n";
            } else {
                outfile << ccdnum << " 0 -99.0 -99.0 -99.0 -99.0\n";
            }
        }

        // std::cout << prefix_dir << " total no. of stars: " << sk.size() << std::endl;
        outfile.close();

        std::vector<float> PSFmap;
        ImageProcessing::drawShearExpo(nm, PSFmap, p_chip, sk, 200.0, 1.0);

        std::string fits_filename = dirOutput + "/stamps/fits_PsfSrc/" + prefix_e + "_PSF_source.fits";
        FitsIO::writeImage(fits_filename, nm, nm, PSFmap);
    }

    // ==========================================
    // Function: Publish one exposure's PSF residual rescale factor
    // Method: Average valid stellar sizes and serialize the derived factor with
    //         the checked main-process text writer.
    // ==========================================
    void saveRescaleFactor(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state) {
        double summ = 0.0;
        double ntot = 0.0;
        for (int ichip = 0; ichip < nchip; ++ichip) {
            if (state.getNStar(ichip) == 0) continue;
            for (int i = 0; i < state.getNStar(ichip); ++i) {
                if (state.getStarPara(ichip, i, 4) <= 0.0) continue;
                summ += state.getStarPara(ichip, i, 10);
                ntot += 1.0;
            }
        }
        if (ntot > 0.0) {
            summ = summ / ntot;
            summ = LensingConfig::rescale_size / summ;
        } else {
            summ = 0.0;
        }

        std::string prefix = UniversalUtils::getPrefixExpo(imageFiles[0]);
        std::string filename = dirOutput + "/stamps/dat_Rescale/" + prefix + "_factor.dat";
        MainIO::OutputFile outfile(filename);
        outfile << std::scientific << std::setprecision(10) << summ << std::endl;
        outfile.close();
    }

    // ==========================================
    // Function: Collect final star coordinates and shapes for either PSF model
    // Method: Follow the finite sample indices committed by the initial fit or
    //         the accepted PRESS refit. Both versions have already checked
    //         each coordinate, shape and power pixel in buildChipFitSamples.
    // ==========================================
    static void finalFitMetadata(int chip, const ExposurePSFState& state,
                                 std::vector<std::array<double, 2>>& positions,
                                 std::vector<std::array<double, 3>>& shapes) {
        const auto& indices = state.chips[chip].fit.star_indices;
        positions.reserve(indices.size());
        shapes.reserve(indices.size());
        for (int i : indices) {
            positions.push_back({state.getStarPara(chip, i, 1), state.getStarPara(chip, i, 2)});
            shapes.push_back({state.getStarPara(chip, i, 7), state.getStarPara(chip, i, 8),
                              state.getStarPara(chip, i, 9)});
        }
    }

    // ==========================================
    // Function: Persist the polynomial layer and its quality calibration
    // Method: Calibrate the squared distance to the constant model on the
    //         same selected stars, before either hybrid or PCA corrections.
    // ==========================================
    static void writePolynomialFit(MainIO::OutputFile& output,
                                   const std::vector<float>& distances,
                                   const std::vector<double>& coefficients) {
        constexpr int ns = LensingConfig::ns;
        constexpr int npl = LensingConfig::npl;
        float mean = 0.0f, deviation = 0.0f;
        ExStar::getArrayAveStd(distances, mean, deviation);
        output << distances.size() << " 1 " << mean << " " << deviation << "\n";
        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) {
                for (int u = 0; u <= npl; ++u) {
                    output << coefficients[(j * ns + i) * (npl + 1) + u]
                           << (u == npl ? '\n' : ' ');
                }
            }
        }
    }

    // ==========================================
    // Function: Fit and serialize local PSF models
    // Method: Keep dense slots for state access, physical CCDNUM for persistent
    //         rows, and ordinary full-fit diagnostics/residuals for every fitted star.
    // ==========================================
    void makePSFLocalFit(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state) {
        int ns = LensingConfig::ns;
        int npl = LensingConfig::npl;
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;

        std::string prefix_e = UniversalUtils::getPrefixExpo(imageFiles[0]);
        std::string comp_filename = dirOutput + "/stamps/dat_StarComp/" + prefix_e + "_star_comp_expo.dat";
        MainIO::OutputFile file90(comp_filename);
        file90 << std::setprecision(17);

        float res_factor = 1.0f;
        if (lensing.psf_ms == 1) {
            std::string rescale_filename = dirOutput + "/stamps/dat_Rescale/" + prefix_e + "_factor.dat";
            std::ifstream rescale_file(rescale_filename);
            if (!(rescale_file >> res_factor) || !std::isfinite(res_factor) || res_factor < 0.0f) {
                MPIFailure::abortWorld("read PSF rescale factor",
                                       rescale_filename);
            }
        }

        for (int k = 0; k < nchip; ++k) {
            const std::string prefix = UniversalUtils::getPrefix(imageFiles[k]);
            const int ccdnum = UniversalUtils::getChipId(imageFiles[k]);

            std::string coe_filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_PsfFit", prefix, "_PSF_coe_local.dat");
            MainIO::OutputFile file10(coe_filename);
            file10 << std::setprecision(17);

            std::vector<std::array<double, 2>> posi;
            std::vector<std::array<double, 3>> sshape;
            const auto& cached_fit = state.chips[k].fit;
            finalFitMetadata(k, state, posi, sshape);
            const int nums = static_cast<int>(posi.size());
            MainIO::OutputFile file20;
            if (lensing.psf_ms == 1) {
                std::string star_xy_filename = OutputLayout::chipPath(
                    dirOutput, "stamps/dat_StarXY", prefix,
                    "_star_xy.dat");
                file20.open(star_xy_filename);
                file20 << std::setprecision(10);
            }

            const auto& PSF_coe_l = cached_fit.coefficients;
            LinearSolve::SolveDiagnostics fit_diagnostics;
            LinearSolve::SolveStatus fit_status = cached_fit.valid
                ? LinearSolve::SolveStatus::Normal
                : LinearSolve::SolveStatus::FailedRankDeficient;

            if (nums >= LensingConfig::nstar_min_local &&
                fit_status == LinearSolve::SolveStatus::Normal) {

                file90 << ccdnum << " " << nums << " 1\n";

                std::vector<float> poly_cochi2(nums);

                if (lensing.psf_ms == 1) {
                    file20 << nums << " 1\n";
                }

                FitsIO::StampCubeReader selected;
                std::unique_ptr<FitsIO::StampCubeWriter> residuals;
                std::string power_path;
                if (lensing.psf_ms == 1) {
                    power_path = OutputLayout::chipPath(
                        dirOutput, "stamps/fits_StarCanP", prefix, "_star_can_power.fits");
                    openPowerCube(selected, power_path, state.getNStar(k), "read local-fit PSF powers");
                    residuals = std::make_unique<FitsIO::StampCubeWriter>(
                        OutputLayout::chipPath(dirOutput, "stamps/fits_PsfResi", prefix,
                                               "_psf_p_resi.fits"), ns, ns, nums);
                }
                std::vector<float> model, model0, full_fit_residual;
                for (int i = 0; i < nums; ++i) {
                    double xx = 2.0 * (posi[i][0] / static_cast<double>(lensing.chipnx)) - 1.0;
                    double yy = 2.0 * (posi[i][1] / static_cast<double>(lensing.chipny)) - 1.0;
                    getPSFModel(ns, npl, PSF_coe_l, xx, yy, model, model0);
                    ExStar::anaChi2Simple(ns, model.data(), model0.data(), poly_cochi2[i]);

                    if (residuals) {
                        if (!selected.read(cached_fit.star_indices[i], 1, full_fit_residual)) {
                            MPIFailure::abortWorld("read fitted PSF power", power_path);
                        }
                        for (int idx = 0; idx < ns * ns; ++idx) {
                            const double observed = full_fit_residual[idx];
                            full_fit_residual[idx] = static_cast<float>(
                                observed - static_cast<double>(model[idx]));
                        }
                    }

                    std::array<double, 2> full_model_shape = {0.0, 0.0};
                    double full_model_size = 0.0;
                    getPowerAll(
                        ns, ns, model, full_model_shape, full_model_size, 0.02f);

                    double msshape_size = full_model_size;
                    double msshape_e1 = full_model_shape[0];
                    double msshape_e2 = full_model_shape[1];

                    float px = static_cast<float>(posi[i][0]);
                    float py = static_cast<float>(posi[i][1]);

                    file90 << px << " " << py << " "
                           << sshape[i][0] << " " << sshape[i][1] << " " << sshape[i][2] << " "
                           << msshape_size << " " << msshape_e1 << " " << msshape_e2 << "\n";

                    if (lensing.psf_ms == 1) {
                        // ==========================================
                        // Critical logic: Keep paired PCA inputs on final full-fit semantics.
                        // Method: Validate the full-fit model and store its rescaled ordinary residual.
                        // ==========================================
                        if (full_model_size < 0.1 || !std::isfinite(model[0])) {
                            file20 << "-1 -1\n";
                        } else {
                            file20 << px << " " << py << "\n";
                        }

                        PSF_rescale(full_fit_residual, res_factor);
                        residuals->append(full_fit_residual);
                    }
                }

                writePolynomialFit(file10, poly_cochi2, PSF_coe_l);

                if (residuals) {
                    if (!selected.close()) MPIFailure::abortWorld("close PSF power cube", power_path);
                    residuals->finish(nums);
                }
            } else {
                if (nums < LensingConfig::nstar_min_local) {
                    LinearSolve::reportFailure(
                        "PSFModel::itpNormPSF", LinearSolve::SolveStatus::FailedRankDeficient,
                        "exposure=" + prefix_e + " ccdnum=" + std::to_string(ccdnum) +
                            " valid_samples=" + std::to_string(nums) +
                            " required=" + std::to_string(LensingConfig::nstar_min_local) +
                            " action=MARK_CHIP_INVALID");
                } else {
                    LinearSolve::reportFailure(
                        "PSFModel::itpNormPSF", fit_status,
                        "exposure=" + prefix_e + " ccdnum=" + std::to_string(ccdnum) +
                            " " + LinearSolve::diagnosticsContext(fit_diagnostics) +
                            " action=MARK_CHIP_INVALID");
                }
                file10 << nums << " -1 -1 -1\n";
                file90 << ccdnum << " " << nums << " -1\n";
                if (lensing.psf_ms == 1) {
                    file20 << nums << " -1\n";
                }
            }
            file10.close();
            if (lensing.psf_ms == 1) {
                file20.close();
            }
        }
        file90.close();
    }

    // ==========================================
    // Function: Fit and serialize hybrid PSF models
    // Method: Use effective runtime CCD geometry for every successful map and
    //         retain a compact marker map for invalid chips.
    // ==========================================
    void makePSFHybrid(int nchip, const std::vector<std::string>& imageFiles, const std::string& dirOutput, ExposurePSFState& state) {
        int ns = LensingConfig::ns;
        int npl = LensingConfig::npl;
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        const int map_width = lensing.chipnx;
        const int map_height = lensing.chipny;
        int step_psf = LensingConfig::step_psf;
        if (map_width < step_psf || map_height < step_psf) {
            MPIFailure::abortWorld(
                "initialize hybrid PSF map",
                "configured chip geometry is smaller than step_psf=" +
                    std::to_string(step_psf));
        }

        std::string prefix_e = UniversalUtils::getPrefixExpo(imageFiles[0]);
        std::string comp_filename = dirOutput + "/stamps/dat_StarComp/" + prefix_e + "_star_comp_expo.dat";
        MainIO::OutputFile file90(comp_filename);
        file90 << std::setprecision(17);

        for (int k = 0; k < nchip; ++k) {
            const std::string prefix = UniversalUtils::getPrefix(imageFiles[k]);
            const int ccdnum = UniversalUtils::getChipId(imageFiles[k]);

            std::string coe_filename = OutputLayout::chipPath(
                dirOutput, "stamps/dat_PsfFit", prefix, "_PSF_coe_local.dat");
            MainIO::OutputFile file10(coe_filename);
            file10 << std::setprecision(17);

            std::vector<std::array<double, 2>> posi;
            std::vector<std::array<double, 3>> sshape;
            const auto& cached_fit = state.chips[k].fit;
            finalFitMetadata(k, state, posi, sshape);
            const int nums = static_cast<int>(posi.size());
            std::vector<float> psfmap;

            const auto& PSF_coe_l = cached_fit.coefficients;
            LinearSolve::SolveDiagnostics fit_diagnostics;
            LinearSolve::SolveStatus fit_status = cached_fit.valid
                ? LinearSolve::SolveStatus::Normal
                : LinearSolve::SolveStatus::FailedRankDeficient;

            if (nums >= LensingConfig::nstar_min_local &&
                fit_status == LinearSolve::SolveStatus::Normal) {

                std::vector<float> poly_cochi2(nums);
                std::vector<float> model, model0;
                // Residual computation
                std::vector<float> star_residual;
                readSelectedPower(k, cached_fit.star_indices, imageFiles, dirOutput, state,
                                  star_residual);
                for (int i = 0; i < nums; ++i) {
                    double xx = posi[i][0];
                    double yy = posi[i][1];
                    getPSFModel(ns, npl, PSF_coe_l, xx, yy, model, model0);
                    ExStar::anaChi2Simple(ns, model.data(), model0.data(), poly_cochi2[i]);
                    for (int idx = 0; idx < ns * ns; ++idx) {
                        star_residual[static_cast<size_t>(i) * ns * ns + idx] -= model[idx];
                    }
                }

                writePolynomialFit(file10, poly_cochi2, PSF_coe_l);
                genPSFFits(psfmap, nums, star_residual, posi);

                const int ixt = (map_width - ns - 1) / step_psf + 1;
                const int iyt = (map_height - ns) / step_psf + 1;

                for (int ix = 1; ix <= ixt; ++ix) {
                    int xs = (ix - 1) * step_psf;
                    double xx = (ix - 0.5) * step_psf;
                    for (int iy = 1; iy <= iyt; ++iy) {
                        int ys = (iy - 1) * step_psf;
                        double yy = (iy - 0.5) * step_psf;
                        getPSFModel(ns, npl, PSF_coe_l, xx, yy, model, model0);
                        for (int v = 0; v < ns; ++v) {
                            for (int u = 0; u < ns; ++u) {
                                psfmap[(ys + v) * map_width + (xs + u)] += model[v * ns + u];
                            }
                        }
                    }
                }

                std::string out_fits = OutputLayout::chipPath(
                    dirOutput, "stamps/fits_PsfLocal", prefix, "_PSF_local.fits");
                FitsIO::writeImage(
                    out_fits, map_width, map_height, psfmap);

                file90 << ccdnum << " " << nums << " 1\n";
                for (int i = 0; i < nums; ++i) {
                    float px = static_cast<float>(posi[i][0]);
                    float py = static_cast<float>(posi[i][1]);
                    double dmax = 0.0;
                    getPSFModelVeryLocal(
                        psfmap, px, py, model, dmax, map_width);

                    std::array<double, 2> ee = {0.0, 0.0};
                    double size = 0.0;
                    getPowerAll(ns, ns, model, ee, size, 0.02f);

                    double mshape_size = size;
                    double mshape_e1 = ee[0];
                    double mshape_e2 = ee[1];

                    file90 << px << " " << py << " "
                           << sshape[i][0] << " " << sshape[i][1] << " " << sshape[i][2] << " "
                           << mshape_size << " " << mshape_e1 << " " << mshape_e2 << " " << dmax << "\n";
                }
            } else {
                if (nums < LensingConfig::nstar_min_local) {
                    LinearSolve::reportFailure(
                        "PSFModel::interpolatePSF", LinearSolve::SolveStatus::FailedRankDeficient,
                        "exposure=" + prefix_e + " ccdnum=" + std::to_string(ccdnum) +
                            " valid_samples=" + std::to_string(nums) +
                            " required=" + std::to_string(LensingConfig::nstar_min_local) +
                            " action=MARK_CHIP_INVALID");
                } else {
                    LinearSolve::reportFailure(
                        "PSFModel::interpolatePSF", fit_status,
                        "exposure=" + prefix_e + " ccdnum=" + std::to_string(ccdnum) +
                            " " + LinearSolve::diagnosticsContext(fit_diagnostics) +
                            " action=MARK_CHIP_INVALID");
                }
                const int failure_width = std::min(map_width, 3 * step_psf);
                const int failure_height = std::min(map_height, 3 * step_psf);
                psfmap.assign(
                    checkedElementCount(
                        {static_cast<std::size_t>(failure_width),
                         static_cast<std::size_t>(failure_height)},
                        "allocate invalid hybrid PSF map"),
                    0.0f);
                psfmap[(step_psf - 1) * failure_width + (step_psf - 1)] = -100.0f;
                psfmap[(step_psf - 2) * failure_width + (step_psf - 2)] =
                    static_cast<float>(nums);

                std::string out_fits = OutputLayout::chipPath(
                    dirOutput, "stamps/fits_PsfLocal", prefix, "_PSF_local.fits");
                FitsIO::writeImage(
                    out_fits, failure_width, failure_height, psfmap);

                file10 << nums << " -1 -1 -1\n";
                file90 << ccdnum << " " << nums << " -1\n";
            }
            file10.close();
        }
        file90.close();
    }

    // Mathematical Interpolation Helpers

    // ==========================================
    // Function: Fit all PSF-frequency pixels with a shared spatial design
    // Method: Scale both designs and every power pixel by sqrt(weight).
    //         Factor each design once. Its hat diagonal also gives the
    //         fixed-weight leave-one-out correction in the original units.
    // ==========================================
    LinearSolve::SolveStatus Internal::fitPSFCoefficients(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, int nx, int ny, bool normalize_positions,
        std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics,
        std::vector<double>* leverage, const std::vector<double>& weights) {
        const int pixel_count = ns * ns;
        PSF_coe.assign(static_cast<size_t>(pixel_count) * (npp + 1), 0.0);

        LinearSolve::SolveDiagnostics local_diagnostics;
        LinearSolve::SolveDiagnostics& diag = diagnostics == nullptr ? local_diagnostics : *diagnostics;
        diag = {};
        diag.rows = nsam;
        diag.cols = npp;
        diag.required_rank = npp;

        if (nsam < npp || ns <= 0 || npp <= 0 ||
            static_cast<int>(posi.size()) < nsam ||
            image.size() < static_cast<size_t>(nsam) * pixel_count ||
            (normalize_positions && (nx <= 0 || ny <= 0))) {
            diag.rank = std::min(nsam, npp);
            return LinearSolve::SolveStatus::FailedRankDeficient;
        }

        Eigen::MatrixXd polynomial_design(nsam, npp);
        Eigen::MatrixXd constant_design = Eigen::MatrixXd::Ones(nsam, 1);
        if (!weights.empty() && weights.size() != static_cast<std::size_t>(nsam)) {
            return LinearSolve::SolveStatus::FailedSolver;
        }
        for (int sample = 0; sample < nsam; ++sample) {
            double xx = posi[sample][0];
            double yy = posi[sample][1];
            if (normalize_positions) {
                xx = 2.0 * (xx / static_cast<double>(nx)) - 1.0;
                yy = 2.0 * (yy / static_cast<double>(ny)) - 1.0;
            }
            if (!std::isfinite(xx) || !std::isfinite(yy)) {
                return LinearSolve::SolveStatus::FailedSolver;
            }
            if (!weights.empty()) {
                if (!(weights[sample] > 0.0) || !std::isfinite(weights[sample])) {
                    return LinearSolve::SolveStatus::FailedSolver;
                }
                constant_design(sample, 0) = std::sqrt(weights[sample]);
            }
            for (int term = 0; term < npp; ++term) {
                polynomial_design(sample, term) = constant_design(sample, 0)
                                                * UniversalUtils::fitFunc2(xx, yy, term);
            }
        }
        if (!polynomial_design.allFinite()) {
            return LinearSolve::SolveStatus::FailedSolver;
        }
        for (std::size_t idx = 0; idx < static_cast<std::size_t>(nsam) * pixel_count; ++idx) {
            if (!std::isfinite(image[idx])) {
                return LinearSolve::SolveStatus::FailedSolver;
            }
        }

        LinearSolve::LeastSquaresQR constant_solver;
        LinearSolve::SolveDiagnostics constant_diagnostics;
        LinearSolve::SolveStatus status = constant_solver.factorize(constant_design, constant_diagnostics);
        if (status != LinearSolve::SolveStatus::Normal) {
            diag = constant_diagnostics;
            return status;
        }

        LinearSolve::LeastSquaresQR polynomial_solver;
        status = polynomial_solver.factorize(polynomial_design, diag);
        if (status != LinearSolve::SolveStatus::Normal) {
            return status;
        }

        if (leverage != nullptr) {
            Eigen::MatrixXd covariance_base;
            status = polynomial_solver.unscaledCovariance(covariance_base);
            if (status != LinearSolve::SolveStatus::Normal) return status;
            leverage->assign(static_cast<std::size_t>(nsam), 0.0);
            for (int sample = 0; sample < nsam; ++sample) {
                const double value = (
                    polynomial_design.row(sample) * covariance_base
                    * polynomial_design.row(sample).transpose())(0, 0);
                double loo_residual = 0.0;
                double loo_model = 0.0;
                if (!Internal::computeAnalyticLOO(
                        0.0, 0.0, value,
                        LensingConfig::psf_loo_min_denom,
                        loo_residual, loo_model)) {
                    leverage->clear();
                    return LinearSolve::SolveStatus::FailedIllConditioned;
                }
                (*leverage)[sample] = std::max(0.0, value);
            }
        }

        constexpr int pixels_per_block = 256;
        Eigen::MatrixXd rhs;
        Eigen::MatrixXd constant_solution;
        Eigen::MatrixXd polynomial_solution;
        for (int first_pixel = 0; first_pixel < pixel_count; first_pixel += pixels_per_block) {
            const int block_size = std::min(pixels_per_block, pixel_count - first_pixel);
            rhs.resize(nsam, block_size);
            for (int sample = 0; sample < nsam; ++sample)
                for (int column = 0; column < block_size; ++column)
                    rhs(sample, column) = constant_design(sample, 0) * image[
                        static_cast<size_t>(sample) * pixel_count + first_pixel + column];

            status = constant_solver.solve(rhs, constant_solution);
            if (status != LinearSolve::SolveStatus::Normal) {
                PSF_coe.assign(static_cast<size_t>(pixel_count) * (npp + 1), 0.0);
                return status;
            }
            status = polynomial_solver.solve(rhs, polynomial_solution);
            if (status != LinearSolve::SolveStatus::Normal) {
                PSF_coe.assign(static_cast<size_t>(pixel_count) * (npp + 1), 0.0);
                return status;
            }

            for (int column = 0; column < block_size; ++column) {
                const int pixel = first_pixel + column;
                for (int term = 0; term < npp; ++term) {
                    PSF_coe[static_cast<size_t>(pixel) * (npp + 1) + term]
                        = polynomial_solution(term, column);
                }
                PSF_coe[static_cast<size_t>(pixel) * (npp + 1) + npp]
                    = constant_solution(0, column);
            }
        }
        return LinearSolve::SolveStatus::Normal;
    }

    // ==========================================
    // Function: Fit normalized local PSF coefficients
    // Method: Normalize chip coordinates to [-1,1] and delegate to the shared-design batch fitter.
    // ==========================================
    LinearSolve::SolveStatus itpNormPSF(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, int nx, int ny, std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics,
        std::vector<double>* leverage) {
        return Internal::fitPSFCoefficients(
            nsam, image, posi, ns, npp, nx, ny, true,
            PSF_coe, diagnostics, leverage);
    }

    // ==========================================
    // Function: Fit hybrid PSF coefficients in native coordinates
    // Method: Preserve the native-coordinate polynomial model and reuse one design factorization for all pixels.
    // ==========================================
    LinearSolve::SolveStatus interpolatePSF(
        int nsam, const std::vector<float>& image,
        const std::vector<std::array<double, 2>>& posi,
        int ns, int npp, std::vector<double>& PSF_coe,
        LinearSolve::SolveDiagnostics* diagnostics,
        std::vector<double>* leverage) {
        return Internal::fitPSFCoefficients(
            nsam, image, posi, ns, npp, 1, 1, false,
            PSF_coe, diagnostics, leverage);
    }

    // ==========================================
    // Function: Evaluate a spatial PSF model at one source position
    // Method: Compute the shared polynomial basis once and preserve the original
    //         per-pixel coefficient summation and NaN sentinel behavior.
    // ==========================================
    void getPSFModel(int ns, int npp, const std::vector<double>& PSF_coe, double xx, double yy, std::vector<float>& modelp, std::vector<float>& model0) {
        const std::size_t pixels = static_cast<std::size_t>(ns) * ns;
        modelp.resize(pixels);
        model0.resize(pixels);
        thread_local std::vector<double> basis;
        basis.resize(npp);
        for (int k = 0; k < npp; ++k) {
            basis[k] = UniversalUtils::fitFunc2(xx, yy, k);
        }
        const double constant_basis = npp > 0
            ? basis[0] : UniversalUtils::fitFunc2(xx, yy, 0);
        const auto evaluate = [&](std::size_t pixel, int terms) {
            const auto* coefficients = PSF_coe.data() + pixel * (terms + 1);
            double value = 0.0;
            for (int k = 0; k < terms; ++k) value += basis[k] * coefficients[k];
            double constant = 0.0;
            constant += constant_basis * coefficients[terms];
            model0[pixel] = static_cast<float>(constant);
            modelp[pixel] = static_cast<float>(value);
            return std::isnan(modelp[pixel]);
        };
        if (npp == LensingConfig::npl) {
            // Contiguous reads and a compile-time term count for the hot path.
            bool invalid = false;
            for (std::size_t pixel = 0; pixel < pixels; ++pixel) {
                invalid |= evaluate(pixel, LensingConfig::npl);
            }
            if (!invalid) return;
        }
        // Replay a malformed fit in column order to keep its first NaN and
        // zero-filled tail. This is also the general polynomial evaluator.
        std::fill(modelp.begin(), modelp.end(), 0.0f);
        std::fill(model0.begin(), model0.end(), 0.0f);
        for (int i = 0; i < ns; ++i) {
            for (int j = 0; j < ns; ++j) {
                const std::size_t pixel = static_cast<std::size_t>(j) * ns + i;
                if (evaluate(pixel, npp)) {
                    modelp[0] = modelp[pixel];
                    return;
                }
            }
        }
    }

    // ==========================================
    // Function: Extract one local hybrid PSF stamp
    // Method: Derive map height from the explicit stride and clamp the grid
    //         origin so both the stamp and dmax metadata stay in bounds.
    // ==========================================
    void getPSFModelVeryLocal(const std::vector<float>& psfmap, double x, double y,
                              std::vector<float>& model, double& dmax,
                              int stride) {
        int ns = LensingConfig::ns;
        int step_psf = LensingConfig::step_psf;

        if (stride <= ns || psfmap.empty() ||
            psfmap.size() % static_cast<std::size_t>(stride) != 0) {
            MPIFailure::abortWorld(
                "sample hybrid PSF map", "invalid map stride or storage size");
        }
        const int height = static_cast<int>(
            psfmap.size() / static_cast<std::size_t>(stride));
        if (height < ns) {
            MPIFailure::abortWorld(
                "sample hybrid PSF map", "map height is smaller than PSF stamp");
        }

        const int max_x_origin = ((stride - ns - 1) / step_psf) * step_psf;
        const int max_y_origin = ((height - ns) / step_psf) * step_psf;
        const int requested_x =
            static_cast<int>(std::max(0.0, x) / step_psf) * step_psf;
        const int requested_y =
            static_cast<int>(std::max(0.0, y) / step_psf) * step_psf;
        const int ixs = std::min(requested_x, max_x_origin);
        const int iys = std::min(requested_y, max_y_origin);

        model.assign(static_cast<size_t>(ns) * ns, 0.0f);
        for (int v = 0; v < ns; ++v) {
            for (int u = 0; u < ns; ++u) {
                model[v * ns + u] = psfmap[(iys + v) * stride + (ixs + u)];
            }
        }
        dmax = psfmap[iys * stride + (ixs + ns)];
    }

    // ==========================================
    // Function: Build the local residual layer on the configured detector map
    // Method: Use runtime chip geometry as storage and grid bounds, visiting
    //         origins whose stamp plus dmax cell fit in the physical image.
    // ==========================================
    void genPSFFits(std::vector<float>& psfmap, int nums,
                    const std::vector<float>& star,
                    const std::vector<std::array<double, 2>>& posi) {
        const LensingRuntimeConfig& lensing =
            RuntimeConfigStore::get().lensing;
        const int map_width = lensing.chipnx;
        const int map_height = lensing.chipny;
        int ns = LensingConfig::ns;
        int step_psf = LensingConfig::step_psf;

        if (step_psf < ns + 2 || map_width < step_psf || map_height < step_psf
            || LensingConfig::n_neighbor < 1 || LensingConfig::n_neighbor > LensingConfig::nstar_min_local) {
            MPIFailure::abortWorld(
                "build hybrid PSF map",
                "check map size, step_psf >= ns + 2 and 1 <= n_neighbor <= nstar_min_local");
        }
        psfmap.assign(
            checkedElementCount(
                {static_cast<std::size_t>(map_width),
                 static_cast<std::size_t>(map_height)},
                "allocate hybrid residual map"),
            0.0f);

        const int ixt = (map_width - ns - 1) / step_psf + 1;
        const int iyt = (map_height - ns) / step_psf + 1;

        if (nums < LensingConfig::nstar_min_local) {
            psfmap[(step_psf - 1) * map_width + (step_psf - 1)] = -100.0f;
            psfmap[(step_psf - 2) * map_width + (step_psf - 2)] = static_cast<float>(nums);
            return;
        }

        psfmap[(step_psf - 1) * map_width + (step_psf - 1)] = 1.0f;
        psfmap[(step_psf - 2) * map_width + (step_psf - 2)] = static_cast<float>(nums);

        double d2min = std::pow(step_psf / 4.0, 2); // 625.0

        for (int ix = 1; ix <= ixt; ++ix) {
            int xs = (ix - 1) * step_psf;
            double x = (ix - 0.5) * step_psf;
            for (int iy = 1; iy <= iyt; ++iy) {
                int ys = (iy - 1) * step_psf;
                double y = (iy - 0.5) * step_psf;

                std::vector<float> d2(nums);
                for (int i = 0; i < nums; ++i) {
                    d2[i] = static_cast<float>(std::pow(x - posi[i][0], 2) + std::pow(y - posi[i][1], 2));
                }

                std::vector<int> indx;
                NumericalRecipes::indexx(d2, indx);

                double dmax = std::sqrt(d2[indx[LensingConfig::nstar_min_local - 1]]);
                double norm = 0.0;
                std::vector<float> model(ns * ns, 0.0f);
                std::vector<float> weight(LensingConfig::n_neighbor);

                for (int i = 0; i < LensingConfig::n_neighbor; ++i) {
                    int idx = indx[i];
                    weight[i] = 1.0f / std::max(static_cast<float>(d2min), d2[idx]);
                    norm += weight[i];
                    for (int v = 0; v < ns; ++v) {
                        for (int u = 0; u < ns; ++u) {
                            model[v * ns + u] += weight[i] * star[static_cast<size_t>(idx) * ns * ns + v * ns + u];
                        }
                    }
                }

                for (int v = 0; v < ns; ++v) {
                    for (int u = 0; u < ns; ++u) {
                        psfmap[(ys + v) * map_width + (xs + u)] = model[v * ns + u] / static_cast<float>(norm);
                    }
                }
                psfmap[ys * map_width + (xs + ns)] = static_cast<float>(dmax);
            }
        }
    }

    void getPowerArea(int nx, int ny, const std::vector<float>& power, int& area, float thresh_ratio) {
        int cx = nx / 2;
        int cy = ny / 2;
        float thresh = power[cy * nx + cx] * thresh_ratio;

        std::vector<int> mark(nx * ny, 0);
        std::vector<int> stack_x(nx * ny, 0);
        std::vector<int> stack_y(nx * ny, 0);

        int area_cnt = 0;
        int area0 = 0;

        mark[cy * nx + cx] = 1;
        stack_x[0] = cx;
        stack_y[0] = cy;
        area_cnt = 1;

        while (area_cnt > area0) {
            int tempi = area_cnt;
            for (int i = area0; i < tempi; ++i) {
                int x = stack_x[i];
                int y = stack_y[i];
                for (int u = std::max(x - 1, 0); u <= std::min(x + 1, nx - 1); ++u) {
                    for (int v = std::max(y - 1, 0); v <= std::min(y + 1, ny - 1); ++v) {
                        int idx = v * nx + u;
                        if (mark[idx] == 0 && power[idx] >= thresh) {
                            mark[idx] = 1;
                            stack_x[area_cnt] = u;
                            stack_y[area_cnt] = v;
                            area_cnt++;
                        }
                    }
                }
            }
            area0 = tempi;
        }

        area = (area_cnt - 1) / 2;
    }

    void getPowerE(int nx, int ny, const std::vector<float>& power, std::array<double, 2>& e, float thresh_ratio) {
        int cx = nx / 2;
        int cy = ny / 2;
        float thresh = power[cy * nx + cx] * thresh_ratio;

        e[0] = 0.0;
        e[1] = 0.0;
        double norm = 0.0;

        std::vector<int> mark(nx * ny, 0);
        std::vector<int> stack_x(nx * ny, 0);
        std::vector<int> stack_y(nx * ny, 0);

        int area_cnt = 0;
        int area0 = 0;

        mark[cy * nx + cx] = 1;
        stack_x[0] = cx;
        stack_y[0] = cy;
        area_cnt = 1;

        while (area_cnt > area0) {
            int tempi = area_cnt;
            for (int i = area0; i < tempi; ++i) {
                int x = stack_x[i];
                int y = stack_y[i];
                for (int u = std::max(x - 1, 0); u <= std::min(x + 1, nx - 1); ++u) {
                    for (int v = std::max(y - 1, 0); v <= std::min(y + 1, ny - 1); ++v) {
                        int idx = v * nx + u;
                        if (mark[idx] == 0 && power[idx] >= thresh) {
                            mark[idx] = 1;
                            stack_x[area_cnt] = u;
                            stack_y[area_cnt] = v;
                            area_cnt++;

                            double kx = u - cx;
                            double ky = v - cy;
                            double p_val = power[idx];
                            e[0] += p_val * (kx * kx - ky * ky);
                            e[1] += p_val * 2.0 * kx * ky;
                            norm += p_val * (kx * kx + ky * ky);
                        }
                    }
                }
            }
            area0 = tempi;
        }

        e[0] /= norm;
        e[1] /= norm;
    }

    void getPowerAll(int nx, int ny, const std::vector<float>& power, std::array<double, 2>& e, double& size, float thresh_ratio) {
        int area = 0;
        getPowerArea(nx, ny, power, area, thresh_ratio);
        size = area;
        getPowerE(nx, ny, power, e, thresh_ratio);
    }

    // ==========================================
    // Function: Measure historical PSF FWHM and exact exp(-1) star area
    // Method: Count integer threshold pixels once, then reuse the unchanged
    //         area-minus-1e-5 conversion with the runtime pixel scale.
    // ==========================================
    void getPSFFWHM(
        const std::vector<float>& power,
        double& FWHM,
        int& star_area) {
        star_area = Internal::countPSFStarArea(power, LensingConfig::ns);
        FWHM = Internal::fwhmFromStarArea(
            static_cast<double>(star_area),
            LensingConfig::ns,
            RuntimeConfigStore::get().lensing.pixel_size);
    }
}
