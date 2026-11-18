# 🗂️ Data Preparation Guide

[🏠 Home](../README.md) · [🛠️ C++ User Guide](CPP_GUIDE.md) · [📋 Parameter Reference](CPP_PIPELINE_PARAMETERS.md) · [🔗 Container Paths](PATHS.md)

Prepare the four input data classes below before launching scientific processing. In native runs, paths are ordinary host filesystem paths; in containerized runs, paths must be mounted and referenced via their container destinations (see [PATHS.md](PATHS.md)).

![Survey Data Preparation: Sky-Tile Partitioning and Archive Extraction](figures/data_preparation.png)

---

## 📦 Overview of Required Inputs

| Input Class | Purpose | Minimum Requirement |
| :--- | :--- | :--- |
| **Science images** | Primary CCD exposures for source detection, PSF modeling, and shear measurement. | Multi-extension FITS/FZ archives matching configured dataset expressions and supplying detector identity. |
| **Gaia catalog** | High-precision sky-coordinate reference for source matching and PU astrometry. | Covers the Science footprint using either the **Type 1** ($10^\circ \times 10^\circ$) or **Type 2** ($1^\circ \times 1^\circ$) tile layout. |
| **External source catalog** | Supplies sky coordinates, photometric redshift (`zp`), and multi-band magnitudes. | Canonical $1^\circ \times 1^\circ$ tiles containing `ra`, `dec`, `zp`, and at least one observed-band magnitude. |
| **DQ masks** *(config-dependent)* | Identifies bad, saturated, cosmic-ray, or defective pixels on each CCD. | Required whenever `[lensing].include_mask != 0` (default `include_mask = 2` uses per-chip DQ masks). |

---

## 🔭 Science Images & DQ Masks

### 1. Science FITS/FZ Archives

`process_init` scans matching FITS/FZ archives, selects image extensions, normalizes detector identity into output `CCDNUM`, and writes per-dataset exposure lists. With `[init].DecomType=2` it reads separate Science/DQ roots. With `DecomType=1` it reads both products from each archive under `science_root`. Setting `Init_Dq=0` schedules Science extraction only and permits an empty DQ root.

| Convention | Default Value | Where to Configure | Rebuild Required? |
| :--- | :--- | :--- | :---: |
| **Archive suffix** | `.fits.fz`, plus ordinary `.fits` | `InitConfig::ARCHIVE_SUFFIX` (`config/InitConfig.hpp`) | Yes |
| **CCD identity keyword** | `CCDNUM` | `InitConfig::CCDNUM_KEYWORD` (`config/InitConfig.hpp`) | Yes |
| **DQ stem replacement** | `ood` → `ooi` | `DQ_STEM_REPLACE_FROM` / `DQ_STEM_REPLACE_TO` | Yes |
| **Dataset selection** | `gband: "c4d_" && "v1"` | `[init].datasets` (`TARGET:EXPRESSION` entries) | No (INI) |
| **Archive organization** | `2` | `[init].DecomType` (`1` shared, `2` separate) | No (INI) |
| **DQ extraction** | `1` | `[init].Init_Dq` (`0` Science only, `1` Science and DQ) | No (INI) |
| **Science/DQ extensions** | Empty disables extension filtering | `[init].Science_Ext`, `[init].Dq_Ext` | No (INI) |

Each dataset expression searches the complete basename, including its extension, for case-sensitive literal substrings. Single or double quotes delimit strings. Escape the matching quote or a backslash with a backslash. Parentheses group conditions, `&&` has higher precedence than `||`, and both operators short-circuit. Quoted commas, colons, `#`, and `;` belong to the substring. Empty strings and incomplete expressions produce startup configuration errors. For example, `gband: "_g_" && ("v1" || "v2")` selects either accepted version of the g-band files. With separate Science/DQ roots, the same expression is evaluated against each product's basename.

Top-level exposure and flat FITS lists include the current run's successful or validated-resume Science exposures. Narrowing an expression during resume or overwrite publishes the selected subset. Schema-4 initialization manifests record `filename_match` and the matched Science/DQ source counts.

For a Euclid NIR calibrated frame with 16 detectors and `SCI`, `RMS`, and `DQ` layers, use the following initializer settings and supply the input/output roots. Set the dataset expression to the identifying basename substring.

```ini
[init]
DecomType = 1
Init_Dq = 1
Science_Ext = SCI
Dq_Ext = DQ
datasets = nir: "EUC_NIR_"
```

The reader selects `DETnn.SCI` and `DETnn.DQ` and writes matched Science/DQ images under the same exposure stem. `RMS` can be selected through the internal multi-product extraction API. Integer selectors address physical FITS extensions, with `1` denoting the first extension after PRIMARY. Each CCD with one image bypasses its selector. An archive containing 16 CCDs with one image each therefore extracts all 16 images even when the selector name or number differs. Each CCD with multiple image layers applies the selector independently. Image headers must supply a supported detector identity. Science images continue to require `CRPIX1/2`, `CRVAL1/2`, and all four `CDi_j` cards.

### Initialization regression validation

Local validation uses GCC 15.2.0, Open MPI 5.0.10, and CFITSIO 4.6.4. Production requires a Linux C++17/MPI toolchain and the scientific dependencies in the [build guide](CPP_GUIDE.md#environment-and-dependencies). From `cpp_Standard`, build the executable and focused extension regression with the following commands. A site stack prefix can be supplied through the Makefile's `STACK_PREFIX` and compiler include/link flags.

```sh
make -j4
mpicxx -std=c++17 -O2 -Wall -Wextra -Iinclude -Iconfig \
  tests/RuntimeConfigTest.cpp src/RuntimeConfig.o \
  src/process_init/FilenameMatcher.o -o /tmp/RuntimeConfigTest
/tmp/RuntimeConfigTest pipeline.example.ini
mpicxx -std=c++17 -O2 -Wall -Wextra -Iinclude -Iconfig \
  tests/InitializerExtensionsTest.cpp src/RuntimeConfig.o \
  src/process_init/process_init.o src/process_init/Initializer.o \
  src/process_init/FilenameMatcher.o \
  src/process_init/FitsExtractor.o src/general/MPIScheduler.o \
  src/general/MPIUtils.o src/general/PathUtils.o -lcfitsio \
  -o /tmp/InitializerExtensionsTest
mpirun -np 1 /tmp/InitializerExtensionsTest
mpirun -np 2 /tmp/InitializerExtensionsTest
```

The same regression commands apply to Linux cluster allocations with the site's MPI launcher. Passing a new directory to the regression preserves its FITS fixtures and INI files for an executable `--config` smoke run.

### 2. Data Quality (DQ) Masks

DQ masks flag invalid pixels (saturation, bleed trails, bad columns) so they are excluded from background estimation, source detection, and Fourier power spectra. Controlled via `[lensing].include_mask` (`0` = disabled, `1..3` = active mask modes; default `2`). Verify that both `process_init` and `process_main` agree before omitting DQ inputs.

---

## Gaia Astrometric Catalog

Every Gaia tile consumed by the pipeline must reside directly under `[lensing].astrometry_cat`, begin with **exactly one header line**, and provide numeric `RA` and `Dec` in its first two columns (comma- or whitespace-separated; extra columns are ignored). Select the tile layout via `LensingConfig::AstroCatType` or `[lensing].astrometry_cat_type`:

| Layout Selector | Tile Size | Description |
| :--- | :---: | :--- |
| **`[lensing].astrometry_cat_type = 1`** *(default)* | $10^\circ \times 10^\circ$ | Legacy large-tile layout (`gaia_<p\|m><D>_<RR>.cat`). |
| **`[lensing].astrometry_cat_type = 2`** | $1^\circ \times 1^\circ$ | Canonical one-degree layout (`astra_RA_<RA0>_<RA1>_Dec_<Dec0>_<Dec1>.dat`), generated by `process_astrocat`. |

### Type 1: Legacy Large Tiles ($10^\circ \times 10^\circ$)

- **Mid-latitude (`|Dec| < 80°`):** `gaia_<p|m><D>_<RR>.cat`
  - `p` = non-negative Dec, `m` = negative Dec
  - `D = floor(|Dec| / 10) + 1` (`1` to `8`)
  - `RR = floor(RA / 10)` (`00` to `35`, zero-padded)
- **Polar caps (`|Dec| >= 80°`):** `gaia_<p|m>9.cat` (no RA suffix)

| Example Filename | Sky Coverage |
| :--- | :--- |
| `gaia_p1_00.cat` | `0° <= RA < 10°`, `0° <= Dec < 10°` |
| `gaia_m3_12.cat` | `120° <= RA < 130°`, `-30° < Dec <= -20°` |
| `gaia_p9.cat` | `0° <= RA < 360°`, `80° <= Dec <= 90°` |

> [!NOTE]
> For Type 1, to ensure that stars can still be selected for exposures located at the edges of the $10^\circ \times 10^\circ$ grid, expand the upper and lower Dec coverage limits of a single star catalog by 2°. Expand the upper and lower RA limits by 2°, 4°, and 6° within the 0°, 30°, and 60° ranges, respectively, as in the existing catalog-preparation convention.

### Type 2: Canonical One-Degree Tiles ($1^\circ \times 1^\circ$)

- **Filename Grammar:** `<ASTROMETRY_TILE_PREFIX>RA_<RA0>_<RA1>_Dec_<Dec0>_<Dec1>.dat`
- **Default Prefix:** `astra_` (defined in `config/pathconfig.hpp`, excluding `RA_`)
- **Formatting:** `RA0`/`RA1` are 3-digit integers (`000`–`360`); `Dec0`/`Dec1` use `p`/`m` plus 2-digit integers.
- **Example:** `astra_RA_123_124_Dec_m05_m04.dat` covers `123° <= RA < 124°`, `-5° <= Dec < -4°`.

> [!TIP]
> **Generating Type-2 Tiles (`process_astrocat`):** Point `[astrocat].input_directory` to a flat directory of raw RA/Dec files and set `[astrocat].output_directory`. The tool deduplicates exact/1-ULP coordinates (`0 <= RA <= 360` with `360` stored as `0`, `-90 <= Dec <= 90` with `90` in the final tile) and writes compliant Type-2 tiles with a header line. Set `add_header = true` if raw files have no header, or `false` to skip one input header line. Remember to set `[lensing].astrometry_cat_type = 2` and `[lensing].astrometry_cat` when consuming these tiles in `process_main`.

Set `ASTROCAT_READ_STRATEGY` in `cpp_Standard/config/AstroCatConfig.hpp` and rebuild to change how raw files are read. Strategy `1` splits each file into byte ranges. Strategy `2` is the default and dispatches whole files dynamically from rank 0. See the [Gaia parameter reference](CPP_PIPELINE_PARAMETERS.md#gaia-preparation-astrocatconfig).

---

## External Source Catalog

The external source catalog provides sky positions, photometric redshift (`zp`), and multi-band photometry for galaxy matching and Field-Distortion (`process_fd`) binning.

### 1. Minimum Schema Contract

| Field | Description | Notes |
| :--- | :--- | :--- |
| **`ra`** | Right Ascension (degrees) | Used for spatial matching and partitioning. |
| **`dec`** | Declination (degrees) | Used for spatial matching and partitioning. |
| **`zp`** | Photometric redshift | Treated as photo-$z$ by `process_fd` quality cuts (`zplow`..`zphigh`), **not** a magnitude zero point. |
| **Observed-band magnitude** | Magnitude in $\ge 1$ band (`g`, `r`, `i`, `z`, or `y`) | `process_fd` selects the first available band in **`i → z → r → g → y`** priority order. |

### 2. One-Degree Tile Convention (`process_extcat`)

| Property | Specification |
| :--- | :--- |
| **Tile footprint** | $1^\circ \times 1^\circ$ (`RA1 = RA0 + 1`, `Dec1 = Dec0 + 1`) |
| **Filename pattern** | `<SOURCE_CAT_TILE_PREFIX>RA_<RA0>_<RA1>_Dec_<Dec0>_<Dec1>.dat` |
| **Default prefix** | `extern_` (defined in `config/pathconfig.hpp`) |
| **Example** | `extern_RA_123_124_Dec_m05_m04.dat` (`123° <= RA < 124°`, `-5° <= Dec < -4°`) |
| **Header rule** | Exactly one header line precedes data rows |

Set `EXTCAT_READ_STRATEGY` in `cpp_Standard/config/ExtCatConfig.hpp` and rebuild to select byte ranges (`1`, the default) or dynamically dispatched whole files (`2`). `[extcat].chunk_mib` caps the nominal read range in strategy `1` and controls when buffered rows are flushed to temporary shards in both strategies. See the [external catalog parameter reference](CPP_PIPELINE_PARAMETERS.md#external-catalog-preparation-extcatconfig).

### 3. Column Mapping & Projection (`[extcat]`)

All column indices in `[extcat]` are **1-based indices into the raw input files** (`0` marks a magnitude band as absent):

- **Pass-Through Mode (`use_explicit_columns = false`):** Expects `total_columns` (default `18`) per row.
- **Explicit Projection (`use_explicit_columns = true`):** Outputs only the columns listed in `input_columns` in that exact order. Must retain `ra`, `dec`, `zp`, and all non-zero magnitude columns.
- **Coordinate Discovery:** Set `use_explicit_coordinate_columns = true` to use `ra_column` and `dec_column` directly instead of header-name discovery.
- **Producer vs. Consumer Alias:** `[extcat].output_directory` and `[lensing].source_cat` alias the same underlying runtime path in `Fourier_Quad_Pipe`.

---

## 📜 Existing Exposure Lists (Downstream-Only Runs)

When skipping `process_init` (`run_process_init = false`), supply an existing top-level list via `[process].expo_list` (or leave it empty to auto-derive `<output_root>/expo_<target>.list` per dataset):

1. **Top-Level List (`expo_<target>.list`):** One per-exposure chip-list path per line (an optional trailing chip count is accepted; quoted paths are supported).
2. **Per-Exposure Chip List (`<target>/expolists/<exposure>.list`):** One extracted Science CCD FITS path per line.

> [!IMPORTANT]
> `process_main` and `process_rearr` derive the `<target>` dataset root directly from the FITS paths inside the chip lists. Moving files or changing `[init].output_root` alone does not relocate an existing dataset unless the list paths are also updated.

---

## ✅ Pre-Flight Checklist

- [ ] **Archive & Detector Match:** Science and DQ archives share matching exposures and physical `CCDNUM` headers.
- [ ] **Catalog Sky Coverage:** Gaia and external source tiles completely cover the RA/Dec footprint of your exposures.
- [ ] **Layout Consistency:** `[lensing].astrometry_cat_type` matches your Gaia tile format (`1` for $10^\circ$ tiles, `2` for $1^\circ$ tiles).
- [ ] **Column Mapping:** 1-based `[extcat]` indices match your raw catalog schema, and at least one magnitude band is non-zero.
- [ ] **Pilot Validation:** Always test on a small sample of exposures and inspect `<exposure>_all.cat` before launching a full survey run.
