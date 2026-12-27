#ifndef LENSING_CONFIG_HPP
#define LENSING_CONFIG_HPP

#include "pathconfig.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

namespace LensingConfig {
    // Compiled camera fallbacks copied into RuntimeConfig before file/CLI overrides.
    constexpr int DEFAULT_CHIP_COUNT = 62;  // Compiled default CCD count per exposure.
    constexpr double pixel_size = 0.2628;  // DECam pixel scale in arcseconds.
    constexpr double saturation_thresh = 25000.0;  // Saturated pixel threshold.
    constexpr int chipnx = 2046;  // Science CCD width used for PSF coordinates.
    constexpr int chipny = 4094;  // Science CCD height used for PSF coordinates.

    // Stage control parameters
    constexpr int ASTROMETRY_trivial = 0;  // 0 fits Gaia matches. 1 keeps the linear WCS with zero PU.
    constexpr int ASTROMETRY_use_sip = 0;  // Set to 1 to apply FITS SIP distortion to the initial Gaia projection.
    // ==========================================
    // Configuration: Astrometric reference catalog layout
    // Method: Select legacy large Gaia tiles (1) or repartitioned 1-degree tiles (2).
    // ==========================================
    constexpr int AstroCatType = 2;        // Select legacy large Gaia tiles (1) or repartitioned 1-degree tiles (2).
    constexpr std::int64_t POFK_STAGE_PRIME = 19;
    constexpr int pofk_mask_radius = 1;  // Redistribution radius: 1 for 3x3, 2 for 5x5.
    constexpr std::int64_t EXPOSURE_INFO_STAGE_PRIME = 23;
    constexpr std::int64_t CATALOG_COMBINE_STAGE_PRIME = 29;
    constexpr std::int64_t PROCESS_stage = // The default shear pipeline runs stages 1–7, 9 and 10.
                                2LL *      // Pre-Process
                                3 *        // Astrometry
                                5 *        // Source extractor
                                7 *        // FFT for star candidate
                                11 *       // Star selection
                                13 *       // FFT for source
                                17 *       // Shear measurement
                                EXPOSURE_INFO_STAGE_PRIME *
                                CATALOG_COMBINE_STAGE_PRIME;
    constexpr int include_FLAT = 0;    // Apply super-flat correction when one.
    constexpr int include_Mask = 2;    // Select the DQ-mask input mode.
    constexpr int include_BGsub = 1;   // Subtract the fitted science-image background.
    constexpr int PreprocsType = 2;    // Stage-1 preprocessing estimator selector, 1 for legacy, 2 for the new.

    // Split parameters
    constexpr int ext_cat = 1;  // Use the external source catalog when one.
    constexpr int ext_PSF = 0;  // Use externally supplied PSF images when one.
    constexpr int CCD_split = 2;  // Split each CCD into one or two amplifier regions.
    constexpr int nct = 12;  // Number of background rectangles.
    constexpr int ncx = 3;  // Number of background rectangles along x.

    // PSF selection and configuration
    constexpr int npo = 64;  // Exposure PSF sample count.
    constexpr int nstar_min = npo * 3 / 2;  // Minimum stars for exposure PSF fitting.
    constexpr int npl = 10;  // Local PSF polynomial coefficient count minus one.
    constexpr int nstar_min_local = 16;  // Minimum retained stars for a local fit.

    // ==========================================
    // Configuration: Stage-5 stellar-locus, grouping, and PRESS selection
    // Method: Keep the common scientific cuts compile-time selectable while
    //         runtime configuration continues to own geometry and PSF modes.
    // ==========================================
    constexpr int PsfGroupingType = 4;  // 1 F77; 2 threshold graph; 3 mutual KNN; 4 adaptive pairs and spatial morphology.
    // ---
    constexpr int psf_exposure_min_candidates = 60;  // Minimum exposure-wide PSF candidates.
    constexpr double psf_count_pilot_clip_sigma = 3.0;  // Robust star-area pilot clipping multiplier.
    constexpr int psf_count_pilot_clip_iterations = 3;  // Robust star-area pilot clipping passes.
    constexpr double psf_count_zero_mad_quantile = 0.05;  // Symmetric lower quantile; upper is one minus this value.
    constexpr double psf_count_hist_range_sigma = 5.0;  // Local star-area histogram half-range in pilot widths.
    constexpr double psf_count_locus_sigma = 4.0;  // Exposure star-area locus sigma window.
    constexpr int psf_count_locus_min_samples = 30;  // Minimum star-area locus samples.
    constexpr double psf_minchi_reference_fraction = 1.0 / 3.0;  // Exposure top-size reference fraction.
    constexpr int psf_minchi_reference_max_per_chip = 5;  // Reference-star cap per chip.
    constexpr double psf_minchi_sigma_cut = 4.0;  // Minimum-chi rejection sigma.
    constexpr int psf_knn_k = 20;  // Neighbors retained by the PSF KNN graph.
    constexpr double psf_group_merge_ratio = 0.30;  // Secondary-group relative-size threshold.
    constexpr int psf_group_merge_min_gaia = 1;  // Minimum Gaia matches in a merged group.
    constexpr double psf_gaia_match_radius_pix = 2.0;  // Gaia match radius in pixels.
    constexpr int psf_gaia_locus_min_matches = 5;  // Minimum Gaia matches for locus support.
    constexpr double psf_pair_chi_valid_peak_fraction = 0.3678794411714423216;  // exp(-1) pair-chi peak threshold.
    constexpr double psf_bad_fraction_valid_peak_fraction = 0.10;  // Bad-pair-fraction peak threshold.
    constexpr double psf_adaptive_elbow_search_height_fraction = 0.10;  // Elbow candidates must lie below this smoothed main-peak fraction.
    constexpr int psf_morphology_neighbors = 15;  // Other candidates in the same CCD used for the local median PSF.
    constexpr double psf_morphology_sigma_cut = 4.0;  // Type 4 residual cut in units of 1.4826 * MAD.
    constexpr double psf_type4_minchi_sigma = 3.0;  // Lower-side widths above the nearest-distance median.
    constexpr int psf_type4_min_training = 12;  // Minimum independent peers for a recheck or a held-out plane.
    constexpr double psf_type4_peer_bad_fraction = 0.10;  // Fallback voters must agree with at least 90% of peers.
    constexpr double psf_type4_size_ratio = 0.75;  // Joint lower limit for full power and exp(-1) area.
    constexpr double psf_type4_moment_sigma = 2.0;  // Real-space Gaussian width in pixels for the Fourier moments.
    constexpr double psf_type4_moment_ratio = 0.96;  // Upper limit on a deficient radial Fourier moment. Zero disables.
    constexpr double psf_type4_moment_e = 0.03;  // Also require a departure in the weighted ellipticity vector.
    constexpr double psf_type4_peer_size = 0.14;  // Maximum relative size mismatch for a restored candidate.
    constexpr double psf_type4_peer_e = 0.06;  // Maximum ellipticity-vector difference on restoration.
    constexpr double psf_type4_snr_scale = 2.0;  // Weight turnover in units of SNR_PSF. Zero gives equal weights.
    constexpr bool psf_press_rejection_enabled = false;  // Enable optional post-fit PRESS cleanup.
    constexpr double psf_press_sigma_cut = 4.0;  // Standardized PRESS rejection sigma.
    constexpr int psf_press_max_removals = 5;  // Maximum PRESS removals permitted per chip.
    constexpr double psf_loo_min_denom = 1.0e-6;  // Minimum leave-one-out denominator.
    // ==========================================

    constexpr int step_psf = 100;  // Hybrid grid spacing, at least ns + 2 for metadata.
    constexpr int deblending = 1;  // Enable source deblending when one.
    constexpr int n_neighbor = 5;  // Nearest fitted stars for hybrid PSF residuals.

    constexpr int PSF_type = 1;  // One selects local polynomial; two selects hybrid PSF.
    constexpr int PSF_Ms = 0;  // Apply PCA residuals only to internal type 1 fits.
    // ==========================================
    
    // Stamp dimensions
    constexpr int ns = 64;  // Science stamp and Fourier-grid side length.
    constexpr int nsns = ns * ns;  // Pixels in one science stamp.
    constexpr int chip_margin = 8;  // Extra chip-edge extraction margin.
    constexpr int ns_2 = ns / 2;  // Half science-stamp side length.
    constexpr int nl_2 = ns_2 + chip_margin;  // Half expanded extraction side.
    constexpr int nl = nl_2 * 2;  // Full expanded extraction side.
    constexpr int flag_thresh = 3;  // Maximum accepted source extraction flag.
    constexpr int chip_edge_margin = chip_margin;  // Alias used by chip-edge checks.

    constexpr double dz_thresh = 0.1;  // Redshift tolerance for catalog matching.
    constexpr double ext_source_tolerance = 2.0;  // Pixels from a projected position to its detected footprint.

    // Initial catalog reservation capacities. These values are not hard
    // source or star limits; vectors may grow beyond them as needed.
    // Maximum number of flux-ranked image detections passed to astrometric pattern matching.
    // This is a scientific selection limit, not a catalog-storage capacity limit.
    constexpr int n_user_max = 500;  // Bright detections used for astrometric matching.
    constexpr int ngal_max = 2000;  // Initial projected-candidate reservation hint during deblending.
    constexpr int nstar_max = 1000;  // Initial star-vector reservation hint.
    constexpr int src_npara = 12;  // Source-catalog metadata field count.

    constexpr int npd = 33;  // PU astrometric distortion coefficient count.
    // Target side length for the balanced background blocks.
    constexpr int blocksize = 200;  // Target background block side length.
    constexpr int bg_rough_grid_x = 32;  // Rough background grid columns.
    constexpr int bg_rough_grid_y = 32;  // Rough background grid rows.
    constexpr int bg_min_block_pixels = 1000;  // Minimum pixels in a background block.
    constexpr int bg_min_clipped_pixels = 200;  // Minimum pixels after block clipping.
    constexpr double bg_min_valid_frac = 0.25;  // Minimum valid fraction per background block.
    constexpr double bg_clip_low = 4.0;  // Lower background clipping sigma.
    constexpr double bg_clip_high = 2.5;  // Upper background clipping sigma.
    constexpr double bg_refine_sigma = 3.5;  // Symmetric exclusion on the pilot-subtracted sky.
    constexpr int bg_refine_radius = 4;  // Pixel radius for excluding wings in the sky fit only.
    constexpr int bg_profile_spacing = 64;  // Min. residual sky bin size in pixels. Zero disables profiles.
    constexpr double bg_fit_clip_sigma = 3.0;  // Background-plane fit clipping sigma.
    constexpr int bg_fit_max_iter = 4;  // Maximum background-plane clipping iterations.
    constexpr int bg_min_fit_factor = 3;  // Minimum samples per fitted coefficient factor.

    // Thresholds
    constexpr int DetectionSigmaType = 1;  // Stage 3 detection width: 1 fitted plane, 2 local sky correction.
    constexpr double ProjectedSigmaTau = 0.0;  // Shrink local corrections only for projected stamp checks. 0 disables, 0.01 means 1%.
    constexpr double source_thresh = 2.0;  // Source-detection SNR threshold.
    constexpr double core_thresh = 4.0;  // Source-core detection threshold.

    // ==========================================
    // Configuration: Stage-3 noise-product construction method
    // Method: Select deterministic F77 blank noise (1), randomly sampled
    //         physical blanks matched to local sky (2), or covariance power (3).
    // ==========================================
    constexpr int NstampType = 2;  // Local sky matching with a Stage 1 fallback.
    // ==========================================
    // Configuration: Stage-3 Type 2 noise-stamp quality gates
    // Method: Apply fixed cuts in random order. Predict both amplitudes from
    //         independent surrounding sky and use the measured MAD for QC.
    // ==========================================
    constexpr double noise_sigma_ratio_min = 0.80;  // Lower bound on predicted blank / target sigma.
    constexpr double noise_sigma_ratio_max = 1.25;  // Upper bound on predicted blank / target sigma.
    constexpr double noise_mad_ratio_min = 0.70;  // Lower bound on MAD width / predicted blank sigma.
    constexpr double noise_mad_ratio_max = 1.30;  // Upper bound on MAD width / predicted blank sigma.
    constexpr double noise_tail_sigma = 2.5;  // Tail-count sigma threshold.
    constexpr double noise_max_tail_fraction = 0.05;  // Maximum blank-stamp tail fraction.
    constexpr double noise_max_mask_fraction = 0.02;  // Maximum blank-stamp masked fraction.

    // ==========================================
    // Configuration: Stage-3 local masked-covariance noise-power estimator
    // Method: Fit one plane on the same-amplifier outer square shell, exclude the central
    //         source/neighbor region, retain short lags, and reject unstable estimates.
    // ==========================================
    constexpr int noise_region_size = 192;  // Outer local-noise square side length.
    constexpr int noise_inner_size = 96;  // Central exclusion square side length.
    constexpr double noise_plane_min_valid_fraction = 0.30;  // Minimum plane-fit shell fraction.
    constexpr double noise_cov_padding_factor = 2.0;  // Covariance FFT padding multiplier.
    constexpr int noise_cov_fft_size = static_cast<int>(
        noise_region_size * noise_cov_padding_factor + 0.999999);  // Padded covariance FFT side.
    constexpr int noise_cov_max_lag = 63;  // Maximum retained signed covariance lag.
    constexpr int noise_cov_min_valid_pixels = 4096;  // Minimum covariance-mask pixels.
    constexpr double noise_cov_min_pair_fraction = 0.50;  // Minimum lag pair-count fraction.
    constexpr double noise_cov_sigma_ratio_min = 0.80;  // Minimum covariance sigma ratio.
    constexpr double noise_cov_sigma_ratio_max = 1.25;  // Maximum covariance sigma ratio.
    constexpr double noise_cov_max_negative_fraction = 0.25;  // Maximum negative power fraction.
    constexpr double noise_cov_imag_tolerance = 1.0e-10;  // Imaginary FFT residual tolerance.

    // ==========================================
    // Configuration: Function Set_Sig mode-bar noise-plane estimator
    // Method: Use separated differences for robust seeds and the two
    //         clipped plane fits. Retain the published F77 variance convention.
    // ==========================================
    constexpr int sig_blocksize = 200;  // Noise-estimator block side length.
    constexpr int sig_block_max = sig_blocksize * sig_blocksize;  // Maximum pixels per block.
    constexpr int sig_max_blocks = 2048;  // Maximum sampled noise blocks.
    constexpr int sig_min_block_pixels = 1000;  // Minimum pixels in one block.
    constexpr int sig_min_block_triples = 1000;  // Valid squares per block (legacy parameter name).
    constexpr int sig_min_blocks = 4;  // Minimum blocks for a plane fit.
    constexpr int sig_hist_nbin = 256;  // Mode-finding histogram bins.
    constexpr double sig_hist_range = 6.0;  // Histogram range in sigma units.
    constexpr int sig_min_mode_count = 500;  // Minimum samples defining the mode.
    constexpr int sig_min_lower_count = 1000;  // Minimum lower-side samples.
    constexpr double sig_lower_quantile = 0.3173105;  // Lower-side width quantile.
    constexpr double sig_clip_k = 3.0;  // Symmetric clipping sigma.
    constexpr int sig_rdil = 2;  // Radius of the private noise-fit exclusion mask.
    constexpr int sig_difference_lag = 4;  // Separate differences beyond immediate pixel correlations.
    constexpr int sig_clip_niter = 2;  // Number of clipping iterations.
    constexpr int sig_min_fit_triples = 1000;  // Valid squares for the final fit (legacy parameter name).
    constexpr double sig_min_fit_frac = 0.20;  // Minimum retained fit fraction.
    constexpr double sig_median_ratio = 1.3862943611198906;  // Median of chi-square(2), 2 log(2).
    constexpr double sig_plane_min = 1.0e-8;  // Minimum positive sigma-plane value.
    constexpr double sig_max_plane_ratio = 4.0;  // Maximum plane variation ratio.
    constexpr double sig_gradient_max_shrink = 0.10;  // Largest admissible slope adjustment.
    constexpr double sig_gradient_block_tolerance = 0.10;  // Relative sigma agreement with local sky MADs.
    constexpr double sig_pivot_min = 1.0e-8;  // Minimum linear-solve pivot.

    // sig_scale converts the fitted plane into the published 2*sigma^2 convention. Stage two is
    // active; all thresholds and downstream calibrations therefore use an honest sigma convention.
    constexpr double sig_scale_s1 = 0.673475;  // Stage-1 noise calibration candidate.
    constexpr double sig_scale_s2 = 1.027786;  // Stage-2 noise calibration.
    constexpr double sig_scale = sig_scale_s2;  // Active noise calibration selector.
    // ==========================================

    constexpr int area_max = ns * ns;  // Maximum connected source area.
    constexpr int area_thresh = 6;  // Minimum connected source area.

    constexpr int gal_smooth = 0;  // Galaxy-stamp smoothing radius.
    constexpr int star_smooth = 2;  // Star-stamp smoothing radius.

    constexpr double SNR_PSF = 100.0;  // Minimum PSF-star signal-to-noise ratio.

    // Catalogue column indices (shifted to 0-based for C++)
    constexpr int iid = 1 - 1;  // PSF polynomial chi-square field index.
    constexpr int ipixx = 2 - 1;  // Source-center x field index.
    constexpr int ipixy = 3 - 1;  // Source-center y field index.
    constexpr int isig = 4 - 1;  // Local noise sigma field index.
    constexpr int istar = 5 - 1;  // Available PSF-star count field index.
    constexpr int ipeak = 5 - 1;  // Historical peak alias field index.
    constexpr int i_imax = 6 - 1;  // Peak x field index.
    constexpr int i_jmax = 7 - 1;  // Peak y field index.
    constexpr int ih_flux = 8 - 1;  // Half-light flux field index.
    constexpr int ih_area = 9 - 1;  // Source area field index.
    constexpr int iflag = 10 - 1;  // Quality flag field index.
    constexpr int iPSF = 11 - 1;  // Local PSF size field index.
    constexpr int iSNR_F = 12 - 1;  // Fourier SNR field index.
    constexpr int ira = 13 - 1;  // Right-ascension field index.
    constexpr int idec = 14 - 1;  // Declination field index.
    constexpr int igf1 = 15 - 1;  // Field-distortion g1 index.
    constexpr int igf2 = 16 - 1;  // Field-distortion g2 index.
    constexpr int ig1 = 17 - 1;  // Fourier_Quad g1 estimator index.
    constexpr int ig2 = 18 - 1;  // Fourier_Quad g2 estimator index.
    constexpr int ide = 19 - 1;  // Shear response estimator index.
    constexpr int ih1 = 20 - 1;  // Higher-order h1 estimator index.
    constexpr int ih2 = 21 - 1;  // Higher-order h2 estimator index.
    constexpr int icos2 = 22 - 1;  // Spin-2 cosine field index.
    constexpr int isin2 = 23 - 1;  // Spin-2 sine field index.
    constexpr int iparity = 24 - 1;  // WCS parity field index.
    constexpr int shear_cat_ncols = iparity + 1;  // Stage-7 shear catalog width.
    constexpr int expo_cat_ncols = shear_cat_ncols + 1;  // Exposure catalog width including chi-square.
    constexpr int ichi2 = shear_cat_ncols;  // Exposure chi-square field index.

    // Band correction parameters
    constexpr double g1_c = 0.0;  // Additive field-distortion g1 correction.
    constexpr double g2_c = 0.0;  // Additive field-distortion g2 correction.
    constexpr double chi2_thresh = 0.1;  // Maximum exposure PSF chi-square.

    constexpr double rescale_size = 1.2;  // Target PSF residual rescaling size.

    constexpr int procs_pn = 40;  // MPI ranks per PCA scheduling group.
    constexpr int work_pn = 10;  // Concurrent PCA workers per group.
    constexpr int nblocks = 2;  // PCA spatial blocks per CCD axis.

    constexpr int n_pcs = 100;  // Maximum PCA principal components.
    constexpr int npp6th = 28;  // Sixth-degree 2D polynomial term count.
    constexpr double pca_negative_eigenvalue_threshold = -1.0e-5;  // Invalid PCA eigenvalue cutoff.

    // Mathematical constants
    constexpr double pi = 3.14159265358979323846;  // Mathematical pi.
    constexpr double arc_convert = pi / 180.0;  // Degrees-to-radians conversion factor.

    // ==========================================
    static_assert(AstroCatType == 1 || AstroCatType == 2,
                  "AstroCatType must be 1 or 2");
    static_assert(ASTROMETRY_use_sip == 0 || ASTROMETRY_use_sip == 1,
                  "ASTROMETRY_use_sip must be 0 or 1");
    static_assert(nblocks > 0, "PCA requires at least one spatial block per axis");
    static_assert(PreprocsType == 1 || PreprocsType == 2,
                  "PreprocsType must be 1 or 2");
    static_assert(DetectionSigmaType == 1 || DetectionSigmaType == 2,
                  "DetectionSigmaType must be 1 or 2");
    static_assert(ProjectedSigmaTau >= 0.0 && ProjectedSigmaTau <= std::numeric_limits<double>::max(),
                  "ProjectedSigmaTau must be finite and nonnegative");
    static_assert(NstampType == 1 || NstampType == 2 || NstampType == 3,
                  "NstampType must be 1, 2, or 3");
    static_assert(bg_refine_sigma > 0 && bg_refine_radius >= 0,
                  "Invalid sky-refinement settings");
    static_assert(bg_profile_spacing == 0 || bg_profile_spacing >= 32,
                  "Residual sky profiles require at least 32 pixels per bin");
    static_assert(ext_source_tolerance >= 0.0, "External-source tolerance must be non-negative");
    static_assert(sig_difference_lag > 0 && sig_difference_lag < sig_blocksize,
                  "Noise differencing must fit within a block");
    static_assert(sig_gradient_max_shrink >= 0.0 && sig_gradient_max_shrink < 1.0 &&
                  sig_gradient_block_tolerance >= 0.0 && sig_gradient_block_tolerance < 1.0,
                  "Noise gradient safeguards must be fractions in [0, 1)");
    static_assert(PsfGroupingType == 1 || PsfGroupingType == 2
                      || PsfGroupingType == 3 || PsfGroupingType == 4,
                  "PsfGroupingType must be 1, 2, 3, or 4");
    static_assert(psf_exposure_min_candidates > 0,
                  "PSF exposure minimum must be positive");
    static_assert(psf_minchi_reference_fraction > 0.0
                      && psf_minchi_reference_fraction <= 1.0,
                  "PSF minChi reference fraction must lie in (0,1]");
    static_assert(psf_minchi_reference_max_per_chip > 0,
                  "PSF minChi reference cap must be positive");
    static_assert(psf_count_pilot_clip_sigma > 0.0,
                  "PSF star-area pilot clipping sigma must be positive");
    static_assert(psf_count_pilot_clip_iterations > 0,
                  "PSF star-area pilot clipping iterations must be positive");
    static_assert(psf_count_zero_mad_quantile >= 0.0
                      && psf_count_zero_mad_quantile < 0.5,
                  "PSF star-area zero-MAD quantile must lie in [0,0.5)");
    static_assert(psf_count_hist_range_sigma > 0.0,
                  "PSF star-area histogram range sigma must be positive");
    static_assert(psf_pair_chi_valid_peak_fraction > 0.0
                      && psf_pair_chi_valid_peak_fraction < 1.0,
                  "PSF pair-chi peak fraction must lie in (0,1)");
    static_assert(psf_bad_fraction_valid_peak_fraction > 0.0
                      && psf_bad_fraction_valid_peak_fraction < 1.0,
                  "PSF bad-pair peak fraction must lie in (0,1)");
    static_assert(psf_adaptive_elbow_search_height_fraction > 0.0
                      && psf_adaptive_elbow_search_height_fraction < 1.0,
                  "PSF adaptive elbow search height fraction must lie in (0,1)");
    static_assert(psf_knn_k > 0, "PSF KNN count must be positive");
    static_assert(psf_morphology_neighbors >= 3 && psf_morphology_neighbors % 2 == 1,
                  "PSF morphology requires an odd neighborhood of at least three peers");
    static_assert(psf_morphology_sigma_cut > 0.0,
                  "PSF morphology residual multiplier must be positive");
    static_assert(psf_minchi_sigma_cut > 0.0 && psf_type4_minchi_sigma > 0.0
                      && psf_type4_min_training >= 3,
                  "Positive minChi multiplier and at least three training stars required");
    static_assert(psf_type4_snr_scale >= 0.0 && psf_type4_snr_scale <= 2.0
                      && SNR_PSF > 0.0 && nstar_min_local > 0,
                  "Type 4 fit weights require a positive SNR_PSF and a scale in [0,2]");
    static_assert(psf_type4_peer_bad_fraction >= 0.0 && psf_type4_peer_bad_fraction < 0.5,
                  "Type 4 fallback voters require a strict majority of compatible pairs");
    static_assert(psf_type4_moment_sigma > 0.0 && psf_type4_moment_ratio >= 0.0
                      && psf_type4_moment_ratio <= 1.0 && psf_type4_moment_e >= 0.0,
                  "Invalid Type 4 weighted power moment settings");
    static_assert(psf_type4_size_ratio > 0.0 && psf_type4_size_ratio < 1.0
                      && psf_type4_peer_size >= 0.0 && psf_type4_peer_size < 1.0
                      && psf_type4_peer_e >= 0.0,
                  "Invalid Type 4 relative size or peer ellipticity cut");
    static_assert(psf_press_max_removals >= 0,
                  "PSF PRESS removal cap must be non-negative");
    static_assert(psf_loo_min_denom > 0.0 && psf_loo_min_denom < 1.0,
                  "PSF LOO denominator floor must lie in (0,1)");
    static_assert(noise_region_size > noise_inner_size,
                  "noise region must exceed the central exclusion");
    static_assert(noise_inner_size >= nl,
                  "noise inner exclusion must cover the full source extraction region");
    static_assert(noise_region_size % 2 == 0 && noise_inner_size % 2 == 0,
                  "noise region and exclusion sizes must be even");
    static_assert((noise_region_size - noise_inner_size) % 2 == 0,
                  "noise inner exclusion must be centered on the local noise region");
    static_assert(noise_plane_min_valid_fraction > 0.0
                      && noise_plane_min_valid_fraction <= 1.0,
                  "noise plane minimum valid fraction must lie in (0,1]");
    static_assert(noise_cov_padding_factor > 0.0,
                  "noise covariance padding factor must be positive");
    static_assert(noise_cov_fft_size >= 2 * noise_region_size - 1,
                  "noise covariance FFT padding is too small");
    static_assert(noise_cov_max_lag >= 0,
                  "noise covariance max lag must be non-negative");
    static_assert(noise_cov_max_lag < noise_region_size,
                  "noise covariance max lag must fit inside the local covariance region");
    static_assert(noise_cov_min_valid_pixels > 0,
                  "noise covariance requires valid outer pixels");
}

#endif // LENSING_CONFIG_HPP
