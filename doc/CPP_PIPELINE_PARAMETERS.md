# 📋 C++ Pipeline Parameter Reference

[🏠 Home](../README.md) · [🛠️ C++ User Guide](CPP_GUIDE.md) · [🗂️ Data Preparation](DATA_PREPARATION.md) · [🔗 Container Paths](PATHS.md)

Complete reference for all compile-time configuration headers (`cpp_Standard/config/*.hpp`) and runtime `pipeline.ini` keys in `Fourier_Quad_Pipe`.

---

## ⚙️ How to Use This Reference

> [!NOTE]
> **Configuration Precedence:** `Compiled Header Defaults` → `Explicitly Passed --config pipeline.ini`.
> For general INI syntax rules, omitted vs. empty behavior, and build commands, see the **[C++ User Guide (CPP_GUIDE.md)](CPP_GUIDE.md#configuration)**.

| Table Value / Notation | Meaning |
| :--- | :--- |
| **`[section].key`** in *INI override* | Runtime-configurable via `--config pipeline.ini` (no rebuild required). |
| **`No`** in *INI override* | Compile-time constant only; edit the header in `cpp_Standard/config/*.hpp` and run `make clean && make -j4`. |
| **Derived constants** | Shown with their formula (e.g., `ns * ns = 4096`); always modify the source parameter rather than derived expressions or column indices. |

---

## 🧭 Quick Jump

| Category | Sections |
| :--- | :--- |
| **Workflow & Data Ingestion** | [Workflow (`ProcessConfig`)](#workflow-processconfig) · [Archive Initialization (`InitConfig`)](#archive-initialization-initconfig) · [Tile Naming](#tile-naming) · [Gaia Preparation (`AstroCatConfig`)](#gaia-preparation-astrocatconfig) · [External Catalog (`ExtCatConfig`)](#external-catalog-preparation-extcatconfig) |
| **Core Lensing Pipeline** | [Catalog & Calibration Paths](#catalog-and-calibration-paths-lensingconfig) · [Branches & Geometry](#branches-and-geometry-lensingconfig) · [PSF Selection](#psf-selection-lensingconfig) · [Stamps & Detection](#stamps-and-detection-lensingconfig) · [Background](#background-estimation-lensingconfig) · [Noise Products](#noise-products-lensingconfig) · [Sigma Estimation](#sigma-estimation-lensingconfig) · [Catalog Indices](#catalog-indices-lensingconfig) · [Calibration & PCA](#calibration-and-pca-lensingconfig) |
| **Post-Processing & Layout** | [Spatial Rearrangement (`ProcessRearrConfig`)](#spatial-rearrangement-processrearrconfig) · [Output Layout (`OutputLayout`)](#output-layout-outputlayout) · [Field Distortion (`FDConfig`)](#field-distortion-fdconfig) · [Coupled Values Summary](#runtime-selection-and-coupled-values) |

---

## Workflow (`ProcessConfig`)

Edit `config/ProcessConfig.hpp` for phase defaults and `config/pathconfig.hpp` for paths. At least one phase must be enabled. Phases execute in the fixed order shown in the C++ guide.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `RUN_PROCESS_ASTROCAT` (`bool`) | `false` | `[process].run_process_astrocat` | Prepare Gaia tiles once, before other phases. |
| `RUN_PROCESS_EXTCAT` (`bool`) | `false` | `[process].run_process_extcat` | Prepare external source tiles once, before dataset phases. |
| `RUN_PROCESS_INIT` (`bool`) | `false` | `[process].run_process_init` | Extract Science/DQ archives and publish dataset lists. |
| `RUN_PROCESS_MAIN` (`bool`) | `false` | `[process].run_process_main` | Run the numerical measurement stages. |
| `RUN_PROCESS_REARR` (`bool`) | `false` | `[process].run_process_rearr` | Spatially partition per-exposure catalogs. |
| `RUN_PROCESS_FD` (`bool`) | `false` | `[process].run_process_fd` | Run scientific field-distortion analysis; this is not a container diagnostic. |
| `EXPO_LIST` (`const char*`) | `""` | `[process].expo_list` | Top-level exposure-list file for downstream-only processing. Empty derives `output_root/expo_<target>.list`. One explicit list cannot serve multiple main/rearrangement datasets. |
| `REARR_OUTPUT_DIRECTORY` (`const char*`) | `"baked"` | `[process].rearr_output_directory` | Rearranged catalog directory: absolute, or relative to the configured base/dataset root. Empty selects the base itself. |
| `REARR_OUTPUT_BASE_DIRECTORY` (`const char*`) | `""` | `[process].rearr_output_base_directory` | Base for relative rearrangement output. Empty derives the dataset root from input image paths. |
| `REARRANGED_EXPO_LIST_FILENAME` (`const char*`) | `"cat_gband.list"` | `[process].rearranged_expo_list_filename` | Published list of nonempty partitions written in this run. It is a file name, not a directory. |
| `REARRANGED_EXPO_LIST_DIRECTORY` (`const char*`) | `""` | `[process].rearranged_expo_list_directory` | Directory for the published list. Empty uses the input exposure-list parent. |
| `FD_EXPO_LIST` (`const char*`) | `""` | `[process].fd_expo_list` | Explicit FD input-list file. Empty selects the rearranged-list directory and filename. |
| `FD_OUTPUT_DIRECTORY` (`const char*`) | `"fdout"` | `[process].fd_output_directory` | FD output directory: absolute, or relative to the FD base/dataset root. |
| `FD_OUTPUT_BASE_DIRECTORY` (`const char*`) | `""` | `[process].fd_output_base_directory` | Base for relative FD output. Empty uses the dataset root. |

## Archive initialization (`InitConfig`)

Configured in `config/InitConfig.hpp` and `config/pathconfig.hpp`. Compiled absolute paths are site-specific examples, not portable defaults.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `DatasetSpec::target` (`std::string`) | `"gband"` | `[init].datasets` | One nonempty output-directory component, not `.`, `..` or a path; unique within the dataset list. |
| `DatasetSpec::filename_match` (`std::string`) | `"c4d_" && "v1"` | `[init].datasets` | Case-sensitive literal basename substring expression. Quoted strings combine with `&&`, `\|\|`, and parentheses. |
| `SCIENCE_ROOT` (`const char*`) | `"/path/to/archive/science"` | `[init].science_root` | Readable science archive root. Stage 3 can use the parent header for [photometric calibration](#photometric-calibration) even when initialization is disabled. |
| `DQ_ROOT` (`const char*`) | `"/path/to/archive/dqmask"` | `[init].dq_root` | DQ archive root for `DecomType=2` with `Init_Dq=1`. |
| `OUTPUT_ROOT` (`const char*`) | `"/path/to/processed/dir"` | `[init].output_root` | Writable parent for dataset trees and published exposure lists. |
| `DATASETS` (`std::vector<DatasetSpec>`) | target `gband`, expression `"c4d_" && "v1"` | `[init].datasets` | Comma-separated `TARGET:EXPRESSION` entries. Enabled dataset phases execute sequentially in list order. |
| `DecomType` (`int`) | `2` | `[init].decomtype` | `1` extracts Science/DQ from the same archive under `science_root`. `2` uses separate Science/DQ roots. |
| `Init_Dq` (`int`) | `1` | `[init].init_dq` | `0` extracts Science only. `1` enables DQ extraction. Independent of `[lensing].include_mask`. |
| `Science_Ext` (`std::variant<std::string,int>`) | `""` | `[init].science_ext` | Science selector used in both modes. Name, layer suffix, or non-negative FITS extension number. Empty disables extension filtering. |
| `Dq_Ext` (`std::variant<std::string,int>`) | `""` | `[init].dq_ext` | DQ selector used when DQ is enabled in either mode. Same syntax as `Science_Ext`. |
| `ARCHIVE_SUFFIX` (`const char*`) | `".fits.fz"` | No | Case-sensitive configured suffix. Ordinary `.fits` files are also accepted. Matched suffixes are removed from exposure stems. |
| `CCDNUM_KEYWORD` (`const char*`) | `"CCDNUM"` | No | FITS keyword holding physical detector identity; do not substitute HDU sequence numbers. |
| `DQ_STEM_REPLACE_FROM` (`const char*`) | `"ood"` | No | Substring replaced throughout a DQ stem to match the Science exposure. Empty disables replacement. |
| `DQ_STEM_REPLACE_TO` (`const char*`) | `"ooi"` | No | Replacement substring; change together with the source token. |
| `EXISTING` (`const char*`) | `"fail"` | `[init].existing` | `fail`, `resume` or `overwrite`. Choose deliberately when outputs already exist. |
| `F77_MAX_PATH` (`int`) | `0` | `[init].f77_max_path` | A positive value caps generated path length in bytes and rejects whitespace. Zero allows spaces and disables the F77 length limit. Control characters remain invalid. |

INI keys are case-insensitive. An unquoted integer uses FITS extension numbering with `0` for PRIMARY and `1` for the first extension. A quoted integer remains an extension name. String comparison is case-sensitive. `SCI` matches both `SCI` and `DET11.SCI`, while `DET11.SCI` selects that complete name. Selection bypass is evaluated separately for each detector. A detector with one two-dimensional image bypasses the selector, including when the archive contains many detectors. Detectors with multiple image layers apply the selector. The internal shared extraction API accepts several product requests through one reader.

Output `CCDNUM` is resolved from an existing native integer `CCDNUM`, then `DET_ID`, a `DETnn` extension name, or a positive `EXTVER`. Images with missing or invalid detector identities are skipped. In shared-archive mode both products use the Science exposure stem, and published lists contain only detector pairs with successful Science and DQ outputs. Successfully extracted unpaired files remain available for a later `resume` run.

## Tile naming

Both definitions are in `config/pathconfig.hpp`. The full grammar is `<prefix>RA_DDD_DDD_Dec_[pm]DD_[pm]DD.dat`. Rebuild and regenerate or rename tiles after changing a prefix. Old-prefix files are not treated as current generated products.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `AstroCatConfig::ASTROMETRY_TILE_PREFIX` (`std::string_view`) | `"astra_"` | No | Gaia one-degree tile prefix; excludes the fixed `RA_` token. |
| `ExtCatConfig::SOURCE_CAT_TILE_PREFIX` (`std::string_view`) | `"extern_"` | No | External source one-degree tile prefix; excludes `RA_`. |

## Gaia preparation (`AstroCatConfig`)

Edit `config/AstroCatConfig.hpp` and `config/pathconfig.hpp`. See [Data Preparation: Gaia Catalog](DATA_PREPARATION.md#gaia-astrometric-catalog) for layout conventions and deduplication rules.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `ASTROCAT_INPUT_DIRECTORY` (`const char*`) | `""` | `[astrocat].input_directory` | Readable flat directory of raw RA/Dec files; only direct regular children are read. |
| `ASTROCAT_OUTPUT_DIRECTORY` (`std::string`) | `LensingConfig::ASTROMETRY_CAT` | `[astrocat].output_directory` | Output directory must be disjoint from input: neither may contain the other. Separate from the main-phase consumer at runtime. |
| `ASTROCAT_ADD_HEADER` (`bool`) | `true` | `[astrocat].add_header` | `true`: input starts with data; `false`: skip exactly one line per input. Output always has a header. |
| `ASTROCAT_READ_STRATEGY` (`int`) | `2` | No | `1` reads newline-aligned byte ranges across ranks. `2` dispatches whole input files dynamically from rank 0. |
| `ASTROCAT_EXISTING_POLICY` (`const char*`) | `"fail"` | `[astrocat].existing_policy` | `fail` or `overwrite`. Overwrite replaces only files matching the current generated-prefix contract. |

## External catalog preparation (`ExtCatConfig`)

Edit `config/ExtCatConfig.hpp` and `config/pathconfig.hpp`. See [Data Preparation: External Source Catalog](DATA_PREPARATION.md#external-source-catalog) for schema and column-mapping rules.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `EXTCAT_INPUT_DIRECTORY` (`const char*`) | `""` | `[extcat].input_directory` | Readable raw catalog root. |
| `EXTCAT_OUTPUT_DIRECTORY` (`const std::string&`) | `LensingConfig::SOURCE_CAT` | `[extcat].output_directory` | Writable published tile directory. Must not equal or be nested below the raw input. |
| `EXTCAT_FILENAME_TOKENS` (`std::vector<std::string>`) | `{}` | `[extcat].filename_tokens` | Case-sensitive basename tokens with OR matching; empty accepts all basenames. |
| `EXTCAT_RECURSIVE` (`bool`) | `true` | `[extcat].recursive` | Search subdirectories of the raw input. |
| `EXTCAT_DELIMITER` (`const char*`) | `"auto"` | `[extcat].delimiter` | `auto`, `whitespace`, `comma` or `tab`. |
| `EXTCAT_HEADER_MODE` (`const char*`) | `"auto"` | `[extcat].header_mode` | `auto`, `present` or `absent`. |
| `EXTCAT_MALFORMED_POLICY` (`const char*`) | `"fail"` | `[extcat].malformed_policy` | `fail` or `skip`. Skip explicitly accepts loss of malformed rows. |
| `EXTCAT_EXISTING_POLICY` (`const char*`) | `"fail"` | `[extcat].existing_policy` | `fail` or `overwrite` existing generated tiles. |
| `EXTCAT_READ_STRATEGY` (`int`) | `1` | No | `1` reads newline-aligned byte ranges across ranks. `2` dispatches whole input files dynamically from rank 0. |
| `EXTCAT_CHUNK_MIB` (`std::uint64_t`) | `64` | `[extcat].chunk_mib` | Positive value in MiB. Caps the nominal read range for strategy `1` and sets the staged-row buffer flush threshold for both strategies. |
| `EXTCAT_TOTAL_COLUMNS` (`std::size_t`) | `18` | `[extcat].total_columns` | Positive canonical catalog width in pass-through mode. |
| `EXTCAT_USE_EXPLICIT_COLUMNS` (`bool`) | `false` | `[extcat].use_explicit_columns` | Enable ordered projection; must be set explicitly in the INI. |
| `EXTCAT_INPUT_COLUMNS_ONE_BASED` (`std::vector<std::size_t>`) | `{1, 2, ..., 18}` | `[extcat].input_columns` | Nonempty list of positive raw column indices, in output order. Retain every field needed downstream. |
| `EXTCAT_USE_EXPLICIT_COORDINATE_COLUMNS` (`bool`) | `false` | `[extcat].use_explicit_coordinate_columns` | Use explicit raw RA/Dec positions instead of header discovery; set this flag explicitly. |
| `EXTCAT_RA_COLUMN_ONE_BASED` (`std::size_t`) | `5` | `[extcat].ra_column` | Positive one-based raw RA column. |
| `EXTCAT_DEC_COLUMN_ONE_BASED` (`std::size_t`) | `6` | `[extcat].dec_column` | Positive one-based raw Dec column. |
| `EXTCAT_MAG_G_COLUMN_ONE_BASED` (`std::size_t`) | `7` | `[extcat].mag_g_column` | One-based raw g magnitude column; `0` marks this band absent. |
| `EXTCAT_MAG_R_COLUMN_ONE_BASED` (`std::size_t`) | `9` | `[extcat].mag_r_column` | One-based raw r magnitude column; `0` marks this band absent. |
| `EXTCAT_MAG_I_COLUMN_ONE_BASED` (`std::size_t`) | `11` | `[extcat].mag_i_column` | One-based raw i magnitude column; `0` marks this band absent. |
| `EXTCAT_MAG_Z_COLUMN_ONE_BASED` (`std::size_t`) | `13` | `[extcat].mag_z_column` | One-based raw z magnitude column; `0` marks this band absent. |
| `EXTCAT_MAG_Y_COLUMN_ONE_BASED` (`std::size_t`) | `15` | `[extcat].mag_y_column` | One-based raw y magnitude column; `0` marks this band absent. |
| `EXTCAT_ZP_COLUMN_ONE_BASED` (`std::size_t`) | `17` | `[extcat].zp_column` | Positive one-based raw zp/photo-z column; not a magnitude zero point. |

## Catalog and calibration paths (`LensingConfig`)

Compiled definitions are in `config/pathconfig.hpp`. Runtime overrides do not modify header constants or automatically synchronize independent fields.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `ASTROMETRY_CAT` (`std::string`) | `"/path/to/gaia_cat"` | `[lensing].astrometry_cat` | Main-phase Gaia tile directory (supports Type 1 and Type 2 layouts). |
| `SOURCE_CAT` (`std::string`) | `"/path/to/source_cat"` | `[lensing].source_cat` / `[extcat].output_directory` | Source-tile input and extcat publication default; the INI aliases update one runtime field. |
| `FLAT_PATH` (`std::string`) | `"/path/to/super_flat"` | `[lensing].flat_path` | Readable super-flat FITS directory when `include_flat = 1`. |
| `PSF_PATH` (`std::string`) | `"/path/to/psf"` | `[lensing].psf_path` | Placeholder: replace with a readable external PSF root before enabling `ext_psf = 1`. |

## Branches and geometry (`LensingConfig`)

Edit `config/LensingConfig.hpp`.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `DEFAULT_CHIP_COUNT` (`int`) | `62` | `[lensing].nmax_chip` | Positive effective CCD count. |
| `pixel_size` (`double`) | `0.2628` | `[lensing].pixel_size` | Positive angular scale in arcsec/pixel. |
| `chipnx` (`int`) | `2046` | `[lensing].chipnx` | Positive physical CCD width used by geometry-dependent consumers. Stage 1 reads actual FITS axes. |
| `chipny` (`int`) | `4094` | `[lensing].chipny` | Positive physical CCD height; keep consistent with camera geometry. |
| `ASTROMETRY_trivial` (`int`) | `0` | `[lensing].astrometry_trivial` | `0` fits Gaia matches. `1` skips matching, uses the input chip CRPIX and CD with a shared CRVAL, and sets PU distortion to zero. |
| `ASTROMETRY_use_sip` (`int`) | `0` | `[lensing].astrometry_use_sip` | Set to `1` in the native or container INI to use FITS SIP distortion for the CCD sky footprint and the predicted Gaia pixel positions in Stage 1. The default `0` uses the existing projection. |
| `AstroCatType` (`int`) | `2` | `[lensing].astrometry_cat_type` | `1`: legacy large Gaia tiles; `2`: one-degree tiles. |
| `POFK_STAGE_PRIME` (`int64_t`) | `19` | No | Selects optional Stage 8 single-exposure POFK photometry. |
| `pofk_mask_radius` (`int`) | `1` | `[lensing].pofk_mask_radius` | Stage 8 iterative mask-interpolation radius: `1` selects 3×3 neighbors, `2` selects 5×5; other values are rejected. The driver passes `--mask-radius` to the Python worker. Layers first identify available neighbors, then reverse propagation transfers all six kernel weights to originally valid pixels for flux and covariance. The stamp remains 64×64. |
| `EXPOSURE_INFO_STAGE_PRIME` (`int64_t`) | `23` | No | Selects Stage 9 exposure diagnostics. |
| `CATALOG_COMBINE_STAGE_PRIME` (`int64_t`) | `29` | No | Selects Stage 10 catalog combination. Include Stage 9 in the same run. |
| `PROCESS_stage` (`int64_t`) | `340510170` | `[lensing].process_stage` | Stage primes `2,3,5,7,11,13,17,23,29` select the default shear stages. Factor `19` adds POFK photometry. All ten give `6469693230`. Stage 10 (`29`) requires Stage 9 (`23`). |
| `include_FLAT` (`int`) | `0` | `[lensing].include_flat` | `0` off; `1` applies super-flat correction. |
| `include_Mask` (`int`) | `2` | `[lensing].include_mask` | `0` skips external masks, `1` uses the flat mask, `2` uses DQ, and `3` combines both. |
| `include_BGsub` (`int`) | `1` | No | `0` off; `1` subtracts the fitted Science background. |
| `PreprocsType` (`int`) | `2` | No | `1`: historical F77 background/sigma estimators; `2`: current C++ estimators. |
| `ext_cat` (`int`) | `1` | `[lensing].ext_cat` | `0` disables external source catalog; `1` enables it. FD requires `1`. |
| `ext_PSF` (`int`) | `0` | `[lensing].ext_psf` | `0` fits exposure stars. `1` uses a fixed `psf_path/PSF.fits` for shear. See [PSF diagnostics](#psf-diagnostics-and-restarts). |
| `CCD_split` (`int`) | `2` | `[lensing].ccd_split` | `1`: whole CCD; `2`: amplifier halves. |
| `deblending` (`int`) | `1` | `[lensing].deblending` | `0` off; `1` enables source deblending. |
| `PSF_type` (`int`) | `1` | `[lensing].psf_type` | `1` uses a local polynomial. `2` adds a grid of interpolated residuals. |
| `PSF_Ms` (`int`) | `0` | `[lensing].psf_ms` | `1` adds PCA residuals when `ext_psf = 0` and `psf_type = 1`. `0` disables PCA. |

With SIP enabled, a plain `TAN` header uses the usual projection without a warning. For a valid `TAN-SIP` header, Stage 1 numerically inverts the forward `A` and `B` polynomials to map sky coordinates to pixels. The optional `AP` and `BP` inverse polynomials must appear together and supply an initial estimate for the solver. If the axis types disagree or the SIP metadata are incomplete or invalid, Stage 1 reports the exposure, CCD, image path and reason on `stderr` and uses the existing projection for that image.

**Detector identity.** Keep the physical CCD number in the image filename, DQ file, flat and astrometry table consistent. If the science `CCDNUM` differs from its filename suffix, Stage 1 first looks for the DQ file named by that physical number. A remap requires matching positive integer headers and matching axes. The same-name fallback must also identify that detector in this case. Unambiguous same-suffix calibrations may omit `CCDNUM`. Both stages use the same physical flat. An unresolved mismatch invalidates the calibration. This safeguard does not renumber input lists, output filenames or `.head` rows. Rebuild inconsistent lists and astrometry before a production run.

**Stage 2 validity** is stored per physical CCD in `astrometry/Head/<exposure>.head`. The fitted mode requires at least ten usable matches per contributing CCD and at least `3 × (npd + 3 × number_of_contributing_CCDs)` overall. With 33 PU terms a single detector needs at least 108 matches. The conditioning and sky-bound checks still apply. A slice of a mosaic whose tangent point is far outside that chip can fail even with many matches. Prefer the joint exposure fit when available.

In projected mode a chip explicitly rejected by Stage 2 produces empty Stage 3 source and candidate tables, and a comment-only `_orig.cat`. A missing, truncated or singular solution marked valid fails when the dependent stage reads it. A valid solution with no readable external tile header remains an input error. Blind detection can still run independently of Stage 2.

## PSF selection (`LensingConfig`)

All entries in this section are compiled settings in `config/LensingConfig.hpp`. Rebuild after editing. Tune scientific cuts on representative data, not merely to make a run pass.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `npo` (`int`) | `64` | No | Exposure PSF sample count; positive. |
| `nstar_min` (`int`) | `npo * 3 / 2 = 96` | No | Derived minimum stars for exposure PSF fitting; change `npo` rather than this expression alone. |
| `npl` (`int`) | `10` | No | Local PSF polynomial coefficient count minus one. |
| `nstar_min_local` (`int`) | `16` | No | Minimum retained stars for a local fit. |
| `PsfGroupingType` (`int`) | `4` | No | `1` F77 selection, `2` threshold graph, `3` mutual KNN, `4` adaptive pair/fraction cuts followed by spatial morphology. |
| `psf_exposure_min_candidates` (`int`) | `60` | No | Positive minimum exposure-wide PSF candidates. |
| `psf_count_pilot_clip_sigma` (`double`) | `3.0` | No | Positive pilot median/MAD clipping multiplier for integer star areas. |
| `psf_count_pilot_clip_iterations` (`int`) | `3` | No | Positive maximum pilot clipping passes. |
| `psf_count_zero_mad_quantile` (`double`) | `0.05` | No | Lower quantile for zero-MAD pilot; upper is `1-q`; require `0 <= q < 0.5`. |
| `psf_count_hist_range_sigma` (`double`) | `5.0` | No | Positive pilot-width multiplier for the local star-area search range; histogram bins remain fixed at two integer counts. |
| `psf_count_locus_sigma` (`double`) | `4.0` | No | Positive lower/upper count-MAD refinement multiplier; outer elbows may only widen final strict bounds. |
| `psf_count_locus_min_samples` (`int`) | `30` | No | Positive minimum samples for an integer star-area locus. |
| `psf_minchi_reference_fraction` (`double`) | `1.0 / 3.0` | No | Exposure top-size reference fraction in `(0,1]`. |
| `psf_minchi_reference_max_per_chip` (`int`) | `5` | No | Positive per-chip cap on reference stars. |
| `psf_minchi_sigma_cut` (`double`) | `4.0` | No | Multiplier for the reference-pair threshold, including the sparse Type 4 fallback. |
| `psf_knn_k` (`int`) | `20` | No | Positive number of retained neighbors for KNN grouping. |
| `psf_group_merge_ratio` (`double`) | `0.30` | No | Nonnegative secondary-group relative-size threshold. |
| `psf_group_merge_min_gaia` (`int`) | `1` | No | Nonnegative minimum Gaia matches in a merged group. |
| `psf_gaia_match_radius_pix` (`double`) | `2.0` | No | Positive Gaia match radius in pixels. |
| `psf_gaia_locus_min_matches` (`int`) | `5` | No | Positive minimum Gaia matches supporting the locus. |
| `psf_pair_chi_valid_peak_fraction` (`double`) | `0.3678794411714423216` | No | `exp(-1)`; strict relative-height threshold for a valid pair-chi peak; in `(0,1)`. |
| `psf_bad_fraction_valid_peak_fraction` (`double`) | `0.10` | No | Strict relative-height threshold for a valid bad-pair fraction peak; in `(0,1)`. |
| `psf_adaptive_elbow_search_height_fraction` (`double`) | `0.10` | No | Elbow candidates must lie below this fraction of the smoothed main peak; in `(0,1)`. |
| `psf_morphology_neighbors` (`int`) | `15` | No | Other candidates used for the Type 4 local median. Use an odd integer of at least 3. |
| `psf_morphology_sigma_cut` (`double`) | `4.0` | No | Positive multiplier of the robust scatter for each Type 4 morphology cut. |
| `psf_type4_minchi_sigma` (`double`) | `3.0` | No | Number of lower-side widths above the median nearest-neighbour distance. |
| `psf_type4_min_training` (`int`) | `12` | No | Minimum independent neighbours for recovery or training stars outside a held-out tile. |
| `psf_type4_peer_bad_fraction` (`double`) | `0.10` | No | Maximum fraction of incompatible pairs for a fallback voter. |
| `psf_type4_peer_size` (`double`) | `0.14` | No | Maximum relative deviation of total Fourier power and core area from their respective local medians for recovery. |
| `psf_type4_peer_e` (`double`) | `0.06` | No | Maximum distance from the local component-wise median Fourier ellipticity vector for recovery. |
| `psf_type4_size_ratio` (`double`) | `0.75` | No | A source can fail the extent check only if both Fourier size indicators fall below this fraction of both references. |
| `psf_type4_moment_sigma` (`double`) | `2.0` | No | Positive width in science-image pixels of the Gaussian used to weight Fourier moments. |
| `psf_type4_moment_ratio` (`double`) | `0.96` | No | Upper limit on the candidate-to-reference ratio of radial Fourier moments for the joint shape veto. Valid range `[0,1]`. Zero disables this veto. |
| `psf_type4_moment_e` (`double`) | `0.03` | No | Nonnegative lower limit on the distance between weighted Fourier ellipticity vectors for the same veto. |
| `psf_type4_snr_scale` (`double`) | `2.0` | No | PSF fit weight turnover as a multiple of `SNR_PSF`. Valid range `[0,2]`. Zero restores equal weights. |
| `psf_press_rejection_enabled` (`bool`) | `false` | No | Enable post-fit PRESS cleanup only after validating its effect on the target data. |
| `psf_press_sigma_cut` (`double`) | `4.0` | No | Positive standardized PRESS rejection sigma multiplier. |
| `psf_press_max_removals` (`int`) | `5` | No | Nonnegative maximum PRESS removals per chip. |
| `psf_loo_min_denom` (`double`) | `1.0e-6` | No | Minimum leave-one-out denominator in `(0,1)`; numerical guard. |
| `step_psf` (`int`) | `100` | No | Hybrid PSF grid spacing, at least `ns + 2` pixels. Each CCD axis must span at least one step. |

**Type 4 selection** uses one finite nearest-pair distance per candidate inside the size locus. For at least 30 such values the upper cut is the median plus `psf_type4_minchi_sigma × (median − 15.8655th percentile)`. A missing or zero width falls back to the reference-pair estimator. Types 1–3 keep their existing selection and fitting policies.

After the adaptive pair and fraction cuts, Type 4 can recover a rejected star using a fixed set of peers on that CCD. This set must have a majority of initially accepted stars. If that fails, at least three quarters of the input must qualify as fallback voters. Exclude the target itself and require agreement with **every** nearby voter on pair distance, plus the size and ellipticity limits above. Recovered stars never vote on other candidates.

The spatial check compares each provisional star to both its nearest neighbours and a robust affine prediction from outside its tile on a 3 × 3 grid. The four residuals cover Fourier ellipticity and the normalized power spectrum. Each has a per-CCD threshold of median plus `psf_morphology_sigma_cut × 1.4826 × MAD`. Two excesses for the same feature reject the star. An additional extent check compares total normalized Fourier power and area above the `exp(−1)` contour to medians in the neighbourhood and outside the tile. For a disputed size, the local reference can be recomputed once after excluding confirmed shape outliers. An unsupported comparison cannot veto a star. The CCD still needs `nstar_min_local` survivors.

The joint shape check measures signed power inside the disc centred on the true zero-frequency pixel of the comparison window. A Gaussian weight suppresses high-frequency noise. The radial moment is the weighted trace divided by the weighted flux. The ellipticity components are the difference of diagonal moments and twice the cross moment, each divided by the trace. Rejection requires a smaller radial moment ratio **and** a larger ellipticity-vector difference than the respective limits against **both** the local median spectrum and the prediction from outside the tile. Invalid or unavailable references cannot reject a star through this check. An elongated PSF shared by neighbouring stars need not fail. Recalibrate these limits for substantially different pixel scales or seeing.

**Type 4 fitting** uses `w = 1 / (1 + (psf_type4_snr_scale × SNR_PSF / max(SNR, SNR_PSF))²)` in the chip polynomial, mean and leverage calculation. The default weight ratio is bounded by 5. Weights are pulled toward their mean if necessary to keep `(Σw)² / Σw² ≥ nstar_min_local`. Missing or invalid S/N and samples at the minimum use equal weights. This also applies to the chip fit in the hybrid model. PRESS remains optional.

The per-CCD diagnostic in `stamps/svg_StarLocus/<chip-prefix>_type4_morphology.svg` maps the four residuals before the final minimum-star and PRESS decisions. Hover over a point to inspect its coordinates, residual, cut, size ratios and decision. The log records recovered counts and size vetoes.

## Stamps and detection (`LensingConfig`)

All entries without an INI mapping are in `config/LensingConfig.hpp` and require a rebuild. Keep camera geometry, stamp dimensions and detector-specific thresholds consistent.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `ns` (`int`) | `64` | No | Positive even stamp/Fourier-grid side length in pixels; coordinate all stamp/FFT changes. |
| `nsns` (`int`) | `ns * ns = 4096` | No | Derived pixel count in a Science stamp. |
| `chip_margin` (`int`) | `8` | No | Nonnegative extra chip-edge extraction margin in pixels. |
| `ns_2` (`int`) | `ns / 2 = 32` | No | Derived half stamp side. |
| `nl_2` (`int`) | `ns_2 + chip_margin = 40` | No | Derived half expanded extraction side. |
| `nl` (`int`) | `nl_2 * 2 = 80` | No | Derived expanded extraction side. |
| `flag_thresh` (`int`) | `3` | No | Nonnegative maximum accepted source extraction flag. |
| `chip_edge_margin` (`int`) | `chip_margin = 8` | No | Derived alias for chip-edge checks. |
| `dz_thresh` (`double`) | `0.1` | No | Nonnegative redshift tolerance for external-catalog matching. |
| `n_user_max` (`int`) | `500` | No | Maximum flux-ranked detections passed to astrometric pattern matching; a scientific selection limit, not a storage-capacity limit. |
| `ngal_max` (`int`) | `2000` | No | Initial reservation for projected rows during deblending. Larger inputs grow or replay the tile scan without truncating sources. |
| `nstar_max` (`int`) | `1000` | No | Initial star-vector reservation hint; not a hard star limit. |
| `src_npara` (`int`) | `12` | No | Stage-6 source-marker metadata field count; keep consumers consistent. |
| `npd` (`int`) | `33` | No | PU astrometric distortion coefficient count; change only with a coordinated model change. |
| `DetectionSigmaType` (`int`) | `1` | `[lensing].detection_sigma_type` | Stage 3 detection noise. `1` uses the Stage 1 variance plane. `2` applies a same-amplifier sky correction. Both `ext_cat` modes support either value, independently of `NstampType`. |
| `ProjectedSigmaTau` (`double`) | `0.0` | `[lensing].projected_sigma_tau` | Fractional scale for the external projection check. Use a finite, nonnegative number. `0` disables shrinkage. `0.01` means 1%. |
| `source_thresh` (`double`) | `2.0` | No | Positive source-detection S/N threshold. |
| `core_thresh` (`double`) | `4.0` | No | Positive source-core threshold. |
| `ext_source_tolerance` (`double`) | `2.0` | No | A footprint containing the pixel of the projected position always satisfies the distance check. Otherwise this limits the distance to the nearest footprint pixel centre. Zero requires membership and disables the aperture supplement. |
| `n_neighbor` (`int`) | `5` | No | Number of nearest fitted stars used for hybrid PSF residual interpolation. Use `1` through `nstar_min_local`. |
| `area_max` (`int`) | `ns * ns = 4096` | No | Derived maximum connected source area. |
| `area_thresh` (`int`) | `6` | No | Positive minimum connected source area in pixels. |
| `SNR_PSF` (`double`) | `100.0` | No | Positive minimum PSF-star signal-to-noise ratio. |
| `saturation_thresh` (`double`) | `25000.0` | No | Saturated-pixel threshold in detector counts; review gain and data calibration. |
| `gal_smooth` (`int`) | `0` | `[lensing].gal_smooth` | Nonnegative galaxy-stamp smoothing selector. |
| `star_smooth` (`int`) | `2` | `[lensing].star_smooth` | Nonnegative star-stamp smoothing selector. |

**Detection noise.** Set `detection_sigma_type = 2` in the INI `[lensing]` section to enable the correction without rebuilding. The alias `DetectionSigmaType` is also accepted. Set it to `1` to use the plane alone. An omitted key uses the compiled default. Other values fail validation.

With mode 2, Stage 3 labels a preliminary set of islands solely to estimate the surrounding sky. Within each amplifier, it measures sky scatter in Stage 1 noise units on 16 × 16 tiles for the default stamp size. Both the 192 × 192 and 128 × 128 windows exclude a central 96 × 96 region. The broad correction uses a slope estimated outside a strip around the target. It requires adequate coverage and a reduction in prediction error when the two sides of the amplifier predict one another. Strong variations in the nearer window have a separate significance test. Insufficient evidence leaves the scale at one.

The dimensionless scale `r` lies between 0.75 and 1.25. Bilinear interpolation stays within the amplifier and excludes at least the central 64 × 64 pixels. The final island search starts from the original bad-pixel mask and compares `normap / r` with the detection thresholds. The science image, the Stage 1 normalized FITS and the fitted noise planes remain unchanged.

* With `ext_cat = 0`, use the mean plane width over the final island times `r` at its peak. Star candidates come from the resulting source catalogue.
* With `ext_cat = 1`, use the plane width times `r` at the nearest pixel to the projection. The original subpixel position still determines association. Deblending uses the final island mask. Direct PSF candidates use the corrected blind detections, including stars absent from the external tile.

By default, the stamp recheck and the published `source_info` sigma, peak and half-light flux use the same detection width. Candidate S/N and downstream quantities derived from these fields can change. With `ext_psf = 1` the source branch still uses the selected width and the pipeline skips internal PSF candidates. Changing the detector requires rerunning Stage 3 and its consumers. The switch leaves the Stage 5 selection algorithm and the Stage 1 astrometric source list unchanged. See the [selection and PSF tests](MAIN_PROCESS_VALIDATION.md#stage-3-detection-noise).

**External projection check.** Set `projected_sigma_tau = 0.01` in `[lensing]` for a 1% scale. The alias `ProjectedSigmaTau` is also accepted. Omitting the key inherits the compiled value. An explicit `0` disables shrinkage even if the header selects a positive value. This setting has an effect only with `ext_cat = 1`, `detection_sigma_type = 2` and `NstampType = 2` or `3`. It works with either PSF source and either deblending setting.

Let `sigma0` be the fitted plane width at the nearest pixel and `d = r - 1`. For positive `tau`, the projected core, connected pixels, neighbor mask and centered aperture check use `sigma0 * (1 + d * d² / (d² + tau²))`. A ±1% correction at `tau = 0.01` moves these thresholds by ±0.5%. Larger corrections retain a greater fraction. The hard selection thresholds remain in place.

The published `source_info` sigma and the divisor of peak and half-light flux stay at `sigma0 * r`. Membership and summed pixels can change. The setting does not rescale the blank noise or covariance products, change the blind catalogue, or set PSF-star thresholds. Changing the mask or the accepted objects can shift later random draws and thus alter PSF stamps and fitted stars. Rerun Stage 3 and downstream consumers after changing this setting. See the [branch and PSF comparisons](MAIN_PROCESS_VALIDATION.md#stage-3-projected-sigma-shrinkage).

**Detection and association.** Stage 3 labels complete eight-connected islands at `source_thresh`. Islands with at least `area_thresh` pixels are excluded from blank selection even when they fail the core or upper-area cut. Blind detection requires a peak at `core_thresh`. A tied peak nearest the flux centroid wins. After local plane removal, the original peak pixel must still belong to a detected island containing a valid core.

For external targets with `NstampType = 2` or `3`, a masked centre is invalid. The match measures distance from the subpixel projection to the detected footprint, allowing the brightest pixel to be off centre. A detached peak can qualify at up to `min(3, ext_source_tolerance + 1)` pixels when the entire 3.5-pixel-radius aperture is usable. This supplement requires Gaussian-weighted signal of at least five times the nominal noise (width 1.75 pixels) and a weighted centroid within one pixel. Correlated noise changes the significance of this nominal S/N cut. Deblending considers the full redshift range of each connected patch across the input tiles.

## Background estimation (`LensingConfig`)

Row and column tests use clipped sky projections, excluding the protected source footprints. A segment must stand out relative to the global distribution and nearby parallel lines. Weaker segments need a same-sign continuation. For isolated positive excursions from 4 to below 6 robust scale units the program repeats the sky test after omitting the two-pixel rim around protected sources. This extra omission applies only to the test. Narrow bright tracks have a separate count of bright pixels with usable sky on both sides. Both directions are evaluated before updating the mask. Very short faint streaks can escape detection.

With `PreprocsType = 2`, Stage 1 uses the pilot polynomial to clip residuals symmetrically, expands the exclusion over source wings and refits at surviving pixel centroids. This temporary mask stays separate from the science mask. Optional row and column corrections require coverage of more than half the cells, significance above three estimated standard errors and support in an adjacent bin. Broad diffuse emission can enter a sky estimate. Inspect extended targets before enabling the correction on a new instrument.

Stage 1 records nonzero axis corrections as `FQSKYBIN` and `FQSKY` in the normalized FITS header. For each amplifier the serialized coefficients give X then Y bin values in science units. Stage 3 applies the same interpolation with constant ends. Older files missing both keywords retain polynomial-only subtraction. Partial metadata is an error. Regenerate normalized images when changing the fit and keep Stage 1 and Stage 3 executables in sync.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `nct` (`int`) | `12` | No | Number of background polynomial rectangle coefficients; positive. |
| `ncx` (`int`) | `3` | No | Background rectangle x count; keep consistent with `nct`. |
| `blocksize` (`int`) | `200` | No | Target side length of background blocks in pixels. |
| `bg_rough_grid_x` (`int`) | `32` | No | Positive rough-background grid column count. |
| `bg_rough_grid_y` (`int`) | `32` | No | Positive rough-background grid row count. |
| `bg_min_block_pixels` (`int`) | `1000` | No | Minimum valid pixels per background block. |
| `bg_min_clipped_pixels` (`int`) | `200` | No | Minimum surviving pixels after block clipping. |
| `bg_min_valid_frac` (`double`) | `0.25` | No | Minimum valid fraction per block, in `(0,1]`. |
| `bg_clip_low` (`double`) | `4.0` | No | Positive lower-side background clipping sigma. |
| `bg_clip_high` (`double`) | `2.5` | No | Positive upper-side background clipping sigma. |
| `bg_fit_clip_sigma` (`double`) | `3.0` | No | Positive plane-fit clipping sigma. |
| `bg_fit_max_iter` (`int`) | `4` | No | Maximum clipping iterations; nonnegative. |
| `bg_min_fit_factor` (`int`) | `3` | No | Positive minimum sample-to-coefficient factor for a fit. |
| `bg_refine_sigma` (`double`) | `3.5` | No | Two-sided outlier threshold in robust local sigma units. |
| `bg_refine_radius` (`int`) | `4` | No | Radius of the temporary sky exclusion in pixels. |
| `bg_profile_spacing` (`int`) | `64` | No | Minimum refinement bin size in pixels, at least 32 when enabled. Zero uses the ordinary block grid without axis profiles. |

## Noise products (`LensingConfig`)

Types 1 and 2 produce real-space stamps. Type 3 produces a power spectrum. Set `NstampType` in `config/LensingConfig.hpp` and rebuild. Both blind and external catalogues use the selected method.

**Type 2** uses a physical blank from the same amplifier. In random order it tries up to 16 positions on the second square ring and then 24 on the third ring. With `nl = 80`, the larger of the two coordinate offsets is 160 or 240 pixels.

Stage 1 supplies a smooth noise model per amplifier, `sigma0 = sqrt((a + b*x + c*y)/2)`, using one-based pixel coordinates. The blind catalogue averages this value over the detected island. External targets use the rounded projection. `DetectionSigmaType` controls any extra factor used for detection. Noise construction starts from the uncorrected plane width so that the Type 2 transfer is applied once and the Type 3 covariance quality check keeps its original reference.

Stage 3 measures the scatter of normalized sky around the target and each proposed blank. It builds one grid per CCD using the plane-based island mask. This is the preliminary mask in detection mode 2. Blank placement always uses the final mask. With the default stamp size the tiles are 16 × 16 pixels. The broad window is 192 × 192 with the central 96 × 96 excluded. A nearer window extends to 128 × 128 with the same exclusion. Centres snap to the nearest tile boundary. Both expanded 80 × 80 cutouts are excluded from the width estimates. A calibration on other parts of the amplifier determines how much of the broad variation is predictable. Strong nearby changes can also contribute. Insufficient coverage or weak evidence leaves the corresponding estimate at the Stage 1 value. The geometry derives from `ns` and `nl`. The covariance parameters starting at `noise_region_size` apply to Type 3.

Write the two predicted widths as `sigma_target` and `sigma_blank`. The first gate tests `sigma_blank / sigma_target`. The second tests `1.4826 * MAD(blank) / sigma_blank` after background subtraction. Both intervals are open. Tail and mask cuts still apply. Scale the accepted blank by `sigma_target / sigma_blank` and fill masked pixels in both cutouts with Gaussian draws of width `sigma_target`. The blank's measured MAD and RMS do not set the scale. The correction adjusts amplitude and preserves the chosen blank's fluctuations. It cannot reconstruct a different correlation pattern at the target. See the [Type 2 validation](MAIN_PROCESS_VALIDATION.md#type-2-local-noise-validation).

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `NstampType` (`int`) | `2` | No | `1` deterministic F77 real-space blank, `2` randomly sampled physical blank matched to local sky, `3` local covariance Fourier power. |
| `noise_sigma_ratio_min` (`double`) | `0.80` | No | Lower bound on the predicted local blank-to-target sigma ratio. |
| `noise_sigma_ratio_max` (`double`) | `1.25` | No | Upper bound on the predicted local blank-to-target sigma ratio. |
| `noise_mad_ratio_min` (`double`) | `0.70` | No | Lower bound on blank MAD-derived width divided by predicted local blank sigma. |
| `noise_mad_ratio_max` (`double`) | `1.30` | No | Upper bound on the same ratio. |
| `noise_tail_sigma` (`double`) | `2.5` | No | Positive tail-count sigma threshold. |
| `noise_max_tail_fraction` (`double`) | `0.05` | No | Maximum blank-stamp tail fraction, in `[0,1]`. |
| `noise_max_mask_fraction` (`double`) | `0.02` | No | Maximum masked fraction of a blank stamp, in `[0,1]`. |
| `noise_region_size` (`int`) | `192` | No | Positive even outer local-noise square side; must exceed inner size. |
| `noise_inner_size` (`int`) | `96` | No | Even central exclusion side; at least `nl`; outer-minus-inner must be even. |
| `noise_plane_min_valid_fraction` (`double`) | `0.30` | No | Minimum valid shell fraction for plane fitting, in `(0,1]`. |
| `noise_cov_padding_factor` (`double`) | `2.0` | No | Positive covariance FFT padding multiplier. |
| `noise_cov_fft_size` (`int`) | `ceil(noise_region_size * noise_cov_padding_factor) = 384` | No | Derived FFT side; must be at least `2*noise_region_size-1` for linear autocorrelation. |
| `noise_cov_max_lag` (`int`) | `63` | No | Maximum retained signed covariance lag; `0 <= lag < noise_region_size`. |
| `noise_cov_min_valid_pixels` (`int`) | `4096` | No | Positive minimum covariance-mask pixel count. |
| `noise_cov_min_pair_fraction` (`double`) | `0.50` | No | Minimum valid pair-count fraction for a lag, in `(0,1]`. |
| `noise_cov_sigma_ratio_min` (`double`) | `0.80` | No | Positive lower accepted covariance sigma ratio. |
| `noise_cov_sigma_ratio_max` (`double`) | `1.25` | No | Upper accepted covariance sigma ratio; above the lower bound. |
| `noise_cov_max_negative_fraction` (`double`) | `0.25` | No | Maximum negative-power fraction, in `[0,1]`. |
| `noise_cov_imag_tolerance` (`double`) | `1.0e-10` | No | Nonnegative imaginary FFT residual tolerance. |

## Sigma estimation (`LensingConfig`)

The default Stage 1 estimator averages the squared differences on the two diagonals of every usable square and fits the result at its centre. Its expected value for independent pixels of variance `σ²` is `2σ²`. Stage 3 evaluates the stored planes at one-based pixel positions and uses `sqrt(plane / 2)`. The right amplifier includes any extra column. Correlation persisting across the diagonal biases this estimate. Validate the difference lag and clipping calibration on representative images after resampling or changing instruments. See [main-process validation](MAIN_PROCESS_VALIDATION.md) for sample definitions, tests and limitations.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `sig_blocksize` (`int`) | `200` | No | Positive estimator block side length in pixels. |
| `sig_block_max` (`int`) | `sig_blocksize * sig_blocksize = 40000` | No | Derived maximum pixels per block. |
| `sig_max_blocks` (`int`) | `2048` | No | Positive maximum sampled blocks. |
| `sig_min_block_pixels` (`int`) | `1000` | No | Minimum valid pixels in one block. |
| `sig_min_block_triples` (`int`) | `1000` | No | Minimum valid four-corner samples per block. Legacy parameter name. |
| `sig_min_blocks` (`int`) | `4` | No | Minimum blocks for a plane fit. |
| `sig_hist_nbin` (`int`) | `256` | No | Positive mode-finding histogram bin count. |
| `sig_hist_range` (`double`) | `6.0` | No | Positive histogram range in sigma units. |
| `sig_min_mode_count` (`int`) | `500` | No | Minimum samples defining the mode. |
| `sig_min_lower_count` (`int`) | `1000` | No | Minimum lower-side samples. |
| `sig_lower_quantile` (`double`) | `0.3173105` | No | Lower-side width quantile in `(0,1)`; calibration constant. |
| `sig_clip_k` (`double`) | `3.0` | No | Positive symmetric clipping sigma multiplier. |
| `sig_rdil` (`int`) | `2` | No | Radius of the private noise-fit mask dilation. |
| `sig_difference_lag` (`int`) | `4` | No | Side length in pixels of the two-diagonal difference sample. The separation on either diagonal is `sqrt(2) × lag`. |
| `sig_clip_niter` (`int`) | `2` | No | Nonnegative clipping iteration count. |
| `sig_min_fit_triples` (`int`) | `1000` | No | Minimum valid four-corner samples in the final fit. Legacy parameter name. |
| `sig_min_fit_frac` (`double`) | `0.20` | No | Minimum retained fit fraction, in `(0,1]`. |
| `sig_median_ratio` (`double`) | `1.3862943611198906` | No | Median of a chi-squared variable with two degrees of freedom. Divide the block median by this value to estimate variance for independent Gaussian pixels. |
| `sig_plane_min` (`double`) | `1.0e-8` | No | Positive lower floor for the sigma plane. |
| `sig_max_plane_ratio` (`double`) | `4.0` | No | Maximum plane variation ratio; at least `1`. |
| `sig_gradient_max_shrink` (`double`) | `0.10` | No | Maximum fractional adjustment of the slope and of the variance level for a marginally steep plane. |
| `sig_gradient_block_tolerance` (`double`) | `0.10` | No | Fractional sigma agreement with clipped sky MADs. The adjustment requires 16 or more blocks, at least 90% support and all four quadrants. |
| `sig_pivot_min` (`double`) | `1.0e-8` | No | Positive numerical pivot floor. |
| `sig_scale_s1` (`double`) | `0.673475` | No | Stage-1 noise-calibration candidate. |
| `sig_scale_s2` (`double`) | `1.027786` | No | Stage-2 noise-calibration value. |
| `sig_scale` (`double`) | `sig_scale_s2 = 1.027786` | No | Active calibration selector; produces the published `2*sigma^2` convention. |

## Catalog indices (`LensingConfig`)

Compiled in `config/LensingConfig.hpp`. These derived schema positions must remain consistent with writers and readers. Do not edit them to change raw catalog column mapping; use `[extcat]` instead.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `iid` (`int`) | `1 - 1 = 0` | No | Standardized [polynomial quality score](#psf-diagnostics-and-restarts) in `poly_chi2`. |
| `ipixx` (`int`) | `2 - 1 = 1` | No | Source center x; zero-based index, not a selection threshold. |
| `ipixy` (`int`) | `3 - 1 = 2` | No | Source center y; zero-based index, not a selection threshold. |
| `isig` (`int`) | `4 - 1 = 3` | No | Stage 3 detection sigma in science units, including the configured local detection correction. `NstampType` independently selects the noise product. |
| `istar` (`int`) | `5 - 1 = 4` | No | Available PSF-star count; zero-based index, not a selection threshold. |
| `ipeak` (`int`) | `5 - 1 = 4` | No | Historical peak alias; zero-based index, not a selection threshold. |
| `i_imax` (`int`) | `6 - 1 = 5` | No | Peak x; zero-based index, not a selection threshold. |
| `i_jmax` (`int`) | `7 - 1 = 6` | No | Peak y; zero-based index, not a selection threshold. |
| `ih_flux` (`int`) | `8 - 1 = 7` | No | Half-light flux; zero-based index, not a selection threshold. |
| `ih_area` (`int`) | `9 - 1 = 8` | No | Source area; zero-based index, not a selection threshold. |
| `iflag` (`int`) | `10 - 1 = 9` | No | Quality flag; zero-based index, not a selection threshold. |
| `iPSF` (`int`) | `11 - 1 = 10` | No | Local PSF size; zero-based index, not a selection threshold. |
| `iSNR_F` (`int`) | `12 - 1 = 11` | No | Fourier S/N; zero-based index, not a selection threshold. |
| `ira` (`int`) | `13 - 1 = 12` | No | Right Ascension; zero-based index, not a selection threshold. |
| `idec` (`int`) | `14 - 1 = 13` | No | Declination; zero-based index, not a selection threshold. |
| `igf1` (`int`) | `15 - 1 = 14` | No | Field-distortion g1; zero-based index, not a selection threshold. |
| `igf2` (`int`) | `16 - 1 = 15` | No | Field-distortion g2; zero-based index, not a selection threshold. |
| `ig1` (`int`) | `17 - 1 = 16` | No | Fourier_Quad g1 estimator; zero-based index, not a selection threshold. |
| `ig2` (`int`) | `18 - 1 = 17` | No | Fourier_Quad g2 estimator; zero-based index, not a selection threshold. |
| `ide` (`int`) | `19 - 1 = 18` | No | Shear response estimator; zero-based index, not a selection threshold. |
| `ih1` (`int`) | `20 - 1 = 19` | No | Higher-order h1 estimator; zero-based index, not a selection threshold. |
| `ih2` (`int`) | `21 - 1 = 20` | No | Higher-order h2 estimator; zero-based index, not a selection threshold. |
| `icos2` (`int`) | `22 - 1 = 21` | No | Spin-2 cosine; zero-based index, not a selection threshold. |
| `isin2` (`int`) | `23 - 1 = 22` | No | Spin-2 sine; zero-based index, not a selection threshold. |
| `iparity` (`int`) | `24 - 1 = 23` | No | WCS parity; zero-based index, not a selection threshold. |
| `shear_cat_ncols` (`int`) | `iparity + 1 = 24` | No | Derived Stage-7 row width. |
| `expo_cat_ncols` (`int`) | `shear_cat_ncols + 1 = 25` | No | Derived per-exposure suffix width including `Chi2`. |
| `ichi2` (`int`) | `shear_cat_ncols = 24` | No | Zero-based exposure chi-square index within the pipeline suffix. |

## Calibration and PCA (`LensingConfig`)

Compiled in `config/LensingConfig.hpp`; rebuild after any deliberate change.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `g1_c` (`double`) | `0.0` | No | Additive field-distortion g1 correction; recalibrate for another dataset/band. |
| `g2_c` (`double`) | `0.0` | No | Additive field-distortion g2 correction; recalibrate for another dataset/band. |
| `chi2_thresh` (`double`) | `0.1` | No | Nonnegative maximum exposure PSF chi-square; distinct from `FDConfig::chi2_thresh`. |
| `rescale_size` (`double`) | `1.2` | No | Positive target PSF residual rescaling size for `PSF_Ms = 1`. |
| `procs_pn` (`int`) | `40` | No | Positive MPI ranks per PCA scheduling group; coordinate with resource allocation. |
| `work_pn` (`int`) | `10` | No | Maximum concurrent PCA workers in a rank group. Offset zero handles no worker requests. If no workers qualify, rank zero runs the jobs. |
| `nblocks` (`int`) | `2` | No | Positive PCA block count per CCD axis. Rebuild and rerun Stage 5 after changes. |
| `n_pcs` (`int`) | `100` | No | Positive maximum PCA principal components. |
| `npp6th` (`int`) | `28` | No | Sixth-degree two-dimensional polynomial term count; derived from the basis. |
| `pca_negative_eigenvalue_threshold` (`double`) | `-1.0e-5` | No | Nonpositive cutoff for invalid PCA eigenvalues. |
| `pi` (`double`) | `3.14159265358979323846` | No | Mathematical pi; do not tune. |
| `arc_convert` (`double`) | `pi / 180.0` | No | Derived degrees-to-radians conversion; do not tune. |

### PSF diagnostics and restarts

Stage 5 measures the squared distance between the fitted polynomial power and its constant reference in the central Fourier window at each selected star. The first line of a successful `_PSF_coe_local.dat` stores `nstar 1 mean sample_std`. Stage 7 evaluates the same distance at each source and reports `poly_chi2 = (distance - mean) / sample_std`. A zero-width reference gives zero only for an exact match. Other distances produce invalid rows. A chip with fit status `-1` produces a header-only shear file.

| Configuration | What enters the shear calculation | What enters the quality score |
| --- | --- | --- |
| Internal, `psf_type = 1` | Polynomial at normalized CCD coordinates, optionally with a PCA residual | Base polynomial and constant reference before PCA |
| Internal, `psf_type = 2` | Hybrid grid sampled from `_PSF_local.fits` | Polynomial and constant reference at native pixel coordinates |
| `ext_psf = 1` | Power of a finite, nonzero-flux `ns × ns` image in `psf_path/PSF.fits` | No fitted stars. The output stores `nstar = 0` and a neutral `poly_chi2 = 0`. |

**Hybrid runs** require Stage 5 to produce both the coefficient table and map in the same reduction. Regenerate Stage 5 if an existing successful coefficient header has only two fields. A Stage 7 replay with PCA loads the stored components and block coefficients on all ranks before exposure dispatch. Coefficient suffixes encode one-based block indices as `xy` for up to nine blocks per axis and `x_y` for larger grids. Blocks without an adequate fit use the base polynomial.

**Fixed external PSFs** skip the star FFT. Stage 5 publishes zero-star diagnostics and an unavailable empirical real-space PSF. Stage 8 flags uncalibrated sources with bit 32 and Stage 9 has zero calibrated stellar chips. The default FD cut rejects these rows because `starcut = 20`. Use the internal fit for stellar diagnostics and calibrated POFK photometry.

### Photometric calibration

If a split CCD lacks its integrated magnitude zeropoint, set `[init].science_root` to the original science archive directory **before Stage 3**. This also applies to a run with `run_process_init = false`. The parent search requires a unique archive stem matching the exposure. A directory containing only the extracted CCDs cannot supply a missing parent header.

Stage 3 checks `MAGZERO1` and `MAGZERO` on the CCD, then `MAGZERO` on the parent primary header. It can convert a rate zeropoint from `MAGZPT` and a positive exposure time. It records the integrated ADU zeropoint in `PFKZP` and its origin in `PFKZPSRC` on the primary HDU of each `*_photometry.fits`. Stage 8 requires `15 < PFKZP < 40`, a positive gain and an available real-space PSF.

Inspect the `# status=` line in `*_photometry.cat`, flag bit 32 and the logged `signed=` count. The catalogue retains failed rows, so a nonempty file can contain no measured flux. If the zeropoint was missing, regenerate the Stage 3 stamps with the correct archive root and rerun downstream processing. Stage 8 reads the stored stamp calibration.

## Spatial rearrangement (`ProcessRearrConfig`)

Compiled in `config/ProcessRearrConfig.hpp`; fixed names are physically defined in `config/pathconfig.hpp`. Every entry requires rebuilding after an edit.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `SKY_GRID_DEGREES` (`double`) | `0.1` | No | Positive sky tile width in degrees; coordinate grid count changes. |
| `RA_BIN_COUNT` (`int`) | `3600` | No | Full-sky RA bin count consistent with `SKY_GRID_DEGREES`. |
| `DEC_BIN_COUNT` (`int`) | `1800` | No | Full-sky Dec bin count consistent with `SKY_GRID_DEGREES`. |
| `SKY_TILE_COUNT` (`std::size_t`) | `RA_BIN_COUNT * DEC_BIN_COUNT = 6480000` | No | Derived total full-sky tile count. |
| `TARGET_SUBCAT_ROWS` (`std::uint64_t`) | `500000` | No | Positive target partition row count; controls file size and memory use. |
| `SUBCAT_PREFIX` (`std::string_view`) | `"subcat_"` | No | Published partition filename prefix. |
| `SUBCAT_EXTENSION` (`std::string_view`) | `".cat"` | No | Published partition filename extension. |
| `SUBCAT_ID_WIDTH` (`int`) | `6` | No | Positive minimum zero-padded partition-ID width. |
| `SUMMARY_FILENAME` (`std::string_view`) | `"catalog_summary.txt"` | No | Published summary filename. |
| `OUTPUT_PRECISION` (`int`) | `10` | No | Positive significant digits in catalog output. |
| `SUMMARY_PRECISION` (`int`) | `4` | No | Nonnegative decimal places in summary bounds. |
| `SKIP_MISSING_CATALOGS` (`bool`) | `true` | No | Continue past missing catalogs; `false` enforces strict completeness. |
| `SKIP_MALFORMED_ROWS` (`bool`) | `true` | No | Continue past malformed rows; `false` enforces strict row validity. |

The effective runtime schema determines catalog widths and offsets. Complete rows contain the external prefix, `EXPO_NUM`, `ccD_NUM`, 24 Stage-7 fields and exposure `Chi2`. The default is **18 + 2 + 25 = 45 columns** (`EXPO_NUM=18`, `ccD_NUM=19`, source base 20, `Chi2=44`, all zero-based). With `ext_cat = 0` the catalog has 27 columns. Regenerate older incompatible rows before rearrangement or FD processing.

## Output layout (`OutputLayout`)

Defined in `config/pathconfig.hpp`. They contain relative names below the dataset root, not independent input/output roots. One dataset-root mount normally covers them all. Changing names requires a rebuild and coordinated product regeneration.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `STAR_LOCUS_SVG_DIRECTORY` (`const char*`) | `stamps/svg_StarLocus` | No | Stage 5 star-selection diagnostic plots. |
| `PHOTOMETRY_STAMP_DIRECTORY` (`const char*`) | `stamps/fits_Photometry` | No | Stage 3 photometry stamps by exposure and CCD. |
| `REAL_PSF_DIRECTORY` (`const char*`) | `stamps/dat_Psfreal` | No | Stage 5 real-space PSF coefficients by exposure and CCD. |
| `PHOTOMETRY_CATALOGUE_DIRECTORY` (`const char*`) | `stamps/cat_photometry` | No | Stage 8 POFK catalogues by exposure and CCD. |
| `NON_CHIP_BASE_DIRECTORIES` (`std::array<const char*, 16>`) | `16 paths below` | No | Complete fixed dataset directories without a chip suffix. |
| `CHIP_PRODUCT_DIRECTORIES` (`std::array<const char*, 19>`) | `19 paths below` | No | Per-chip product directories. Initialization creates a subdirectory for each exposure in each listed directory. |

| `NON_CHIP_BASE_DIRECTORIES` | `CHIP_PRODUCT_DIRECTORIES` |
| --- | --- |
| `science` | `stamps/Norm` |
| `dqmask` | `stamps/cat_Orig` |
| `stamps` | `stamps/dat_StarCanInfo` |
| `expolists` | `stamps/fits_StarCan` |
| `result` | `stamps/fits_StarCanN` |
| `stamps/dat_StarInfo` | `stamps/fits_StarCanP` |
| `stamps/svg_StarLocus` | `stamps/dat_SrcInfo` |
| `stamps/fits_StarP` | `stamps/fits_Src` |
| `stamps/fits_PsfSrc` | `stamps/fits_Noise` |
| `stamps/dat_ExpoInfo` | `stamps/fits_SrcP` |
| `stamps/dat_StarComp` | `stamps/dat_PsfFit` |
| `stamps/dat_Rescale` | `stamps/fits_PsfLocal` |
| `stamps/dat_Pcs` | `stamps/dat_Shear` |
| `stamps/dat_StarCompV2` | `stamps/dat_StarXY` |
| `astrometry/Head` | `stamps/fits_PsfResi` |
| `astrometry/dat_Chk` | `astrometry/dat_Astro` |
| | `stamps/fits_Photometry` |
| | `stamps/dat_Psfreal` |
| | `stamps/cat_photometry` |

## Field distortion (`FDConfig`)

All entries are compiled in `config/FDConfig.hpp` and require rebuilding. `StaticMode` is the enum with the three enumerators described in the first row. There is no `[fd]` INI section. Runtime geometry and external-catalog magnitude mapping come from `[lensing]` and `[extcat]`.

| Parameter (type) | Compiled default | INI override | Meaning and constraints |
| --- | --- | --- | --- |
| `FD_STATIC_MODE` (`StaticMode`) | `StaticMode::PDF_SIGMA` | No | `PDF_SIGMA`: PDF chi-square estimate with analytic sigma; `PDF_JACK`: PDF estimate with jackknife sigma; `SWSE_JACK`: ratio estimate with jackknife sigma. |
| `FD_USE_PDF_STATIS` (`bool`) | `mode is PDF_SIGMA or PDF_JACK` | No | Derived PDF sign-test switch; change `FD_STATIC_MODE`, not this expression. |
| `FD_USE_JACKKNIFE` (`bool`) | `mode is PDF_JACK or SWSE_JACK` | No | Derived jackknife-uncertainty switch. |
| `FD_USE_SWSE_DATA` (`bool`) | `mode is SWSE_JACK` | No | Derived SWSE-data-model switch. |
| `FD_PER_EXPOSURE_STAR_BAR` (`bool`) | `false` | No | `false`: single global N-to-1 star bar; `true`: per-exposure N-to-N star bars. |
| `nmax_per_core` (`int`) | `20000000` | No | Maximum retained measurements per MPI rank. Storage grows on demand. Exceeding this limit fails the run. |
| `fd_num` (`int`) | `21` | No | Positive field-distortion spatial bin count. |
| `PDF_BINS` (`int`) | `4` | No | Positive equal-probability inner-bin count. |
| `gf_lim` (`float`) | `0.0015` | No | Positive spatial field-distortion half-range, from `-gf_lim` to `+gf_lim`. |
| `NMAX` (`int`) | `200` | No | Positive fine-grid sampling count. |
| `MAX_DUP` (`int`) | `5` | No | Positive maximum duplicate measurements. |
| `N_jack` (`int`) | `50` | No | Positive jackknife region count. |
| `nmax_total` (`int`) | `1000000` | No | Positive maximum sources used in k-means. |
| `Km_iter` (`int`) | `100` | No | Positive k-means iteration count. |
| `snrfcut` (`float`) | `4.0` | No | Minimum Fourier signal-to-noise ratio; nonnegative. |
| `snrlow` (`float`) | `0.0` | No | Optional lower source-S/N bound; zero disables it. |
| `snrhigh` (`float`) | `0.0` | No | Optional upper source-S/N bound; zero disables it; keep above the lower bound when both active. |
| `starcut` (`float`) | `20.0` | No | Minimum fitted PSF-star count `nstar` for an FD row. Fixed external PSFs report zero. |
| `chi2_thresh` (`float`) | `0.01` | No | Maximum exposure chi-square; separate from the `LensingConfig` threshold. |
| `flagcut` (`float`) | `0.0` | No | Maximum accepted source quality flag. |
| `imaxcut` (`float`) | `64.0` | No | Upper source-peak x coordinate cut; coordinate with stamp geometry. |
| `jmaxcut` (`float`) | `64.0` | No | Upper source-peak y coordinate cut; coordinate with stamp geometry. |
| `zplow` (`float`) | `0.0` | No | Minimum photometric redshift. |
| `zphigh` (`float`) | `3.0` | No | Maximum photometric redshift; greater than `zplow`. |
| `r_half_thresh` (`float`) | `0.0` | No | Optional half-light-radius threshold; zero disables it. |
| `star_bar_mltp` (`float`) | `3.0` | No | Positive stellar-locus sigma multiplier. |
| `psf_chi2_mltp` (`float`) | `3.0` | No | Upper bound on the Stage 7 `poly_chi2` score in fitted-star standard deviations. |
| `n_size_bins` (`int`) | `100` | No | Positive stellar-size histogram bin count. |
| `n_mag_bins` (`int`) | `20` | No | Positive magnitude histogram bin count. |
| `size_min` (`float`) | `-2.0` | No | Lower size-histogram bound. |
| `size_max` (`float`) | `2.0` | No | Upper size-histogram bound, greater than `size_min`. |
| `mag_min_val` (`float`) | `10.0` | No | Lower magnitude-histogram bound. |
| `mag_max_val` (`float`) | `30.0` | No | Upper magnitude-histogram bound, greater than `mag_min_val`. |
| `min_bin_count` (`int`) | `100` | No | Positive minimum sample count for a usable bin. |
| `peak_match_tol` (`float`) | `0.05` | No | Positive stellar-peak matching tolerance. |
| `min_concentration` (`float`) | `0.6` | No | Minimum stellar-locus concentration fraction in `[0,1]`. |
| `star_phy_min` (`float`) | `-0.5` | No | Lower physical stellar-size bound. |
| `star_phy_max` (`float`) | `0.2` | No | Upper physical stellar-size bound, above `star_phy_min`. |
| `stage1_snr` (`float`) | `40.0` | No | Nonnegative S/N threshold for histogram accumulation. |
| `stage2_snr` (`float`) | `0.0` | No | Optional second-pass S/N threshold; zero disables it. |
| `init_win_active` (`float`) | `0.1` | No | Positive initial size window for an active exposure. |
| `init_win_fallback` (`float`) | `0.15` | No | Positive fallback initial size window. |
| `default_s_init` (`float`) | `0.5` | No | Default initial stellar-size center. |
| `clip_nsigma` (`float`) | `3.0` | No | Positive iterative clipping sigma multiplier. |
| `min_clip_limit` (`float`) | `0.015` | No | Positive minimum clipping half-width. |
| `default_s_std` (`float`) | `0.05` | No | Positive default stellar-size scatter. |
| `fallback_scut_default` (`float`) | `0.6` | No | Fallback stellar-size cut. |
| `bad_ccds` (`int[]`) | `{-1}` | No | Backing CCD-ID array. With `n_bad_ccds=0` no CCD is excluded; the `-1` entry is inactive storage, not an active detector ID. |
| `n_bad_ccds` (`int`) | `0` | No | Active count of excluded CCD IDs. Keep this explicit count within the actual `bad_ccds` array length; it is not automatically inferred. |
| `chip_mask_edge` (`int`) | `50` | No | Nonnegative symmetric edge mask in pixels; inclusive bounds derive as `[edge, chipnx-edge]` and `[edge, chipny-edge]`. |

Per-exposure statistics use serialized `EXPO_NUM` identities, not file order or terminal `Chi2`. The runtime allocation follows the MPI-global maximum valid exposure ID; there is no separate configured exposure cap.

## Runtime selection and coupled values

The five INI sections are `[process]`, `[astrocat]`, `[extcat]`, `[init]` and `[lensing]`. All supported keys appear in the tables above. A sample with all keys is provided in `cpp_Standard/pipeline.example.ini`; its entries are commented until you opt in.

| Relationship | User action |
| --- | --- |
| **Main stages** | Select prime factors in `process_stage`. Include `23` whenever including `29`. |
| **Gaia producer and consumer** | Set `[astrocat].output_directory` and `[lensing].astrometry_cat` together when reusing newly produced tiles, and set `[lensing].astrometry_cat_type = 2`. |
| **External source tiles** | `[extcat].output_directory` and `[lensing].source_cat` address the same runtime field. Set only one, or make both identical. |
| **Projection** | Set `use_explicit_columns = true` together with `input_columns`; set `use_explicit_coordinate_columns = true` for explicit RA/Dec positions. |
| **Downstream-only lists** | An explicit `expo_list` is an existing file. Without it, the program derives one list per dataset from `output_root`. |
| **Main output** | Dataset roots come from the listed image layout; changing only `output_root` does not relocate an already prepared dataset. |
| **Rebuild** | Any header edit changes compiled settings only after a rebuild. An explicit INI still overrides mapped values. |
