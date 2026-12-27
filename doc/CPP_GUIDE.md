# 🛠️ C++ Pipeline User Guide

[🏠 Home](../README.md) · [🗂️ Data Preparation](DATA_PREPARATION.md) · [📋 Full Parameter Reference](CPP_PIPELINE_PARAMETERS.md) · [🐳 Docker](DOCKER.md) · [🏔️ HPC](HPC.md)

This guide covers **native Linux and HPC deployment** of `Fourier_Quad_Pipe` (`cpp_Standard/`), including environment prerequisites, INI configuration, compilation, MPI execution, and output inspection.

---

## Environment and Dependencies

### Required Toolchain & Scientific Libraries

| Dependency | Purpose | Reference Stack Version |
| :--- | :--- | :--- |
| **C++17 MPI Wrapper** (`mpicxx`) | Parallel C++17 compilation and MPI dispatch | GCC `12.3.0` + OpenMPI `4.1.8` |
| **CFITSIO** | Reading and writing FITS / `.fits.fz` images | `4.6.4` |
| **FFTW3** (`fftw3` & `fftw3f`) | Double- and single-precision Fast Fourier Transforms | `3.3.11` |
| **Eigen3** | Header-only linear algebra and matrix operations | `3.4.0` |
| **BLAS & LAPACK** | Dense numerical linear algebra and eigensolvers | OpenBLAS / Reference LAPACK |
| **GNU Make** | Build automation (`all` and `clean` targets) | `4.x+` |

### Supported Scientific Capabilities (`cpp_Standard/`)

| Capability | Configuration Key | Options & Behavior |
| :--- | :--- | :--- |
| **Astrometry Reference** | `[lensing].astrometry_trivial` / `astrometry_cat_type` | Gaia reference tiles (`0`, Type `1` $10^\circ$ or Type `2` $1^\circ$) or identity mapping (`1`). |
| **Super-Flat Correction** | `[lensing].include_flat` | Disabled (`0`, default) or apply super-flat calibration (`1`). |
| **DQ Mask Handling** | `[lensing].include_mask` | Configurable mask mode (`0..3`; default `2` per-chip DQ masks). |
| **Source Selection** | `[lensing].ext_cat` | External source catalog matching (`1`, default) or standalone detection (`0`). |
| **PSF Input & Model** | `[lensing].ext_psf` / `psf_type` | Exposure stars (`0`) or external PSF (`1`); local polynomial (`1`) or hybrid model (`2`). |
| **PCA PSF Reconstruction** | `[lensing].psf_ms` | Optional multi-scale PCA residual reconstruction (`1`; default `0`). |
| **Source Deblending** | `[lensing].deblending` | Enabled (`1`, default) or disabled (`0`). |
| **Default Enabled Phases** | `[process].run_process_*` | `init`, `main`, `rearr`, and `fd` enabled by default (`astrocat` and `extcat` off). |

> [!TIP]
> If you prefer not to build the C++ scientific stack on your host machine, use the prebuilt toolchain container via [Docker](DOCKER.md) or [HPC Apptainer](HPC.md).

---

## Configuration

Rank 0 applies runtime INI overrides to the compiled defaults and broadcasts the selected configuration to every MPI rank.

![Configuration and ten-stage execution order](figures/main_stages.svg)

### Setting Up `pipeline.ini`

Copy the annotated template inside `cpp_Standard/`:

```bash
cd cpp_Standard
cp pipeline.example.ini pipeline.ini
```

> [!WARNING]
> `pipeline.example.ini` contains **commented blank entries** (`# key =`), not a ready-to-run survey setup. Commented keys retain the compiled header defaults (including original site-specific paths and default enabled phases). Always uncomment and populate your paths, datasets, and active phases before launching.

| INI Section | Scope | Key Responsibilities |
| :--- | :--- | :--- |
| `[process]` | Workflow Control | Top-level phase switches (`run_process_*`), explicit `expo_list`, and `rearr`/`fd` output paths. |
| `[astrocat]` | Gaia Tiling | Raw Gaia directory, output tile directory, header handling, and overwrite policy. |
| `[extcat]` | Source Tiling | Raw external catalog directory, 1-based column indices, magnitude mapping, and chunk size. |
| `[init]` | Archive Extraction | Science/DQ archive roots, `output_root`, per-dataset filename expressions (`TARGET:EXPRESSION`), and rerun policy. |
| `[lensing]` | Shear Pipeline | Prime stage selector (`process_stage`), camera geometry (`pixel_size`, `chipnx`, `chipny`), and catalog paths. |

### INI Syntax Rules: Omitted vs. Empty

```ini
[lensing]
# pixel_size =                  # Commented: retains compiled header value (0.2628).
pixel_size = 0.2628             # Active: explicitly overrides runtime value.
```

| INI Entry State | Runtime Behavior |
| :--- | :--- |
| **Omitted or commented (`# key =`)** | Retains the compiled default from `config/*.hpp`. |
| **Active empty string (`key =`)** | Clears a string setting (enabling downstream path derivation where supported). |
| **Active empty number or boolean** | Rejected with a configuration error (does not fall back to defaults). |
| **Active empty list** | Clears the configured list. Dataset phases require at least one dataset, and column projection lists require at least one column. |

- **Quoting & Comments:** Wrap paths containing `#`, `;`, or commas in quotes (`"..."`); unquoted `#` or `;` starts an inline comment.
- **Booleans:** Accept `true`/`false`, `1`/`0`, `yes`/`no`, and `on`/`off` (case-insensitive).
- **Compile-Time Only Parameters:** Settings marked `INI override: No` in the [Parameter Reference](CPP_PIPELINE_PARAMETERS.md) must be edited in `cpp_Standard/config/*.hpp` followed by `make clean && make -j4`.

---

## Build and Run

### 1. Compile the Executable

Build directly with `make` when libraries are on standard system paths, or pass path overrides:

```bash
cd cpp_Standard

# Standard system paths
make -j4

# Custom scientific stack prefix
make CXX=/path/to/mpicxx STACK_PREFIX=/opt/science-stack -j4

# Separate Eigen3 include path
make CXX=/path/to/mpicxx STACK_PREFIX=/opt/science-stack \
     EIGEN_INCLUDE=/opt/eigen/include/eigen3 -j4
```

| Make Variable | Default | Description |
| :--- | :--- | :--- |
| `CXX` | `mpicxx` | MPI C++17 compiler wrapper. |
| `STACK_PREFIX` | *(empty)* | Adds `<prefix>/include`, `<prefix>/include/eigen3`, and `<prefix>/lib`. |
| `EIGEN_INCLUDE` | *(empty)* | Explicit directory containing `Eigen/Dense`. |

> [!CAUTION]
> Always run `make clean` before rebuilding after modifying any `.hpp` header or switching compilers. Never run concurrent builds or clean operations in the same source directory while a job is executing.

### 2. Launch with MPI

Use at least **2 MPI ranks** for normal distributed processing:

```bash
mpirun -np 400 ./Fourier_Quad_Pipe --config /absolute/path/to/pipeline.ini
```

| Command-Line Invocation | Execution Behavior |
| :--- | :--- |
| `./Fourier_Quad_Pipe` | Uses compiled header defaults only (no automatic `pipeline.ini` lookup). |
| `./Fourier_Quad_Pipe --config file.ini` | Applies `file.ini` overrides on top of compiled defaults. |
| `./Fourier_Quad_Pipe --config=file.ini` | Equivalent single-argument syntax. |

*(All other application CLI flags are rejected; MPI launcher flags such as `mpirun -np` belong to the MPI runtime.)*

---

## Workflow Phases & Main Stages

### Top-Level Phase Execution Order

Catalog preparation phases (`astrocat`, `extcat`) execute once per run. Enabled dataset phases (`init`, `main`, `rearr`, `fd`) then execute sequentially for each configured `TARGET:EXPRESSION` dataset.

| Order | Phase Name | `[process]` Switch | Input | Primary Output |
| :---: | :--- | :--- | :--- | :--- |
| **1** | `process_astrocat` | `run_process_astrocat` | Raw 2-column Gaia files | Canonical $1^\circ \times 1^\circ$ Gaia tiles (`astra_*.dat`) |
| **2** | `process_extcat` | `run_process_extcat` | Raw external source catalogs | Canonical $1^\circ \times 1^\circ$ source tiles (`extern_*.dat`) |
| **3** | `process_init` | `run_process_init` | Science & DQ `.fits.fz` archives | Extracted CCD FITS tree + `expo_<target>.list` |
| **4** | `process_main` | `run_process_main` | Extracted CCDs + reference tiles | Per-exposure shear catalogs (`<exposure>_all.cat`) |
| **5** | `process_rearr` | `run_process_rearr` | Per-exposure shear catalogs | Spatially partitioned subcatalogs (`baked/subcat_*.cat`) |
| **6** | `process_fd` | `run_process_fd` | Spatial subcatalogs + metadata | Field-Distortion shear recovery (`fdout/FD_test_comb.dat`) |

### Scientific Measurement Stages (`process_main`)

Inside `process_main`, exposures are dynamically load-balanced across MPI ranks while chips within each exposure are processed sequentially. The prime factors in `[lensing].process_stage` select which stages run, in numerical stage order.

| Stage | Prime Factor | Core Function |
| :---: | :---: | :--- |
| **1** | `2` | Background/noise preprocessing and Gaia matching |
| **2** | `3` | PU polynomial astrometric solution |
| **3** | `5` | Source detection, deblending, and star-candidate identification |
| **4** | `7` | Star-candidate 2D Fourier power spectra |
| **5** | `11` | PSF star selection ($\chi^2$ clustering) and spatial polynomial / PCA modeling |
| **6** | `13` | Galaxy 2D Fourier power spectra and noise subtraction |
| **7** | `17` | Fourier_Quad deconvolution, 5 shear estimators ($g_1, g_2, de, h_1, h_2$), and morphology |
| **8** | `19` | Optional POFK single-exposure, real-space total photometry |
| **9** | `23` | Exposure-level diagnostics aggregation (`MPI_Allreduce`) |
| **10** | `29` | Catalog combination and quality cuts using the Stage 9 exposure diagnostics |

- The default shear run selects stages 1–7, 9 and 10 with `2 * 3 * 5 * 7 * 11 * 13 * 17 * 23 * 29 = 340510170`.
- The 64-bit product of all ten primes is `6469693230`.
- For a partial run, multiply the primes of the stages to execute and provide their upstream products. Stage 10 requires Stage 9 in the same run, so every selection containing `29` must also contain `23`. With prepared Stage 3 and Stage 5 products, `19` runs POFK alone.

When updating an existing INI, change an explicit photometry-only selector from `29` to `19`. Change an explicit nine-stage shear selector from `223092870` to `340510170`, or omit the setting to use the compiled default.


---

### Choosing PSF products

For a standard stellar fit, use `ext_psf = 0`. The local polynomial (`psf_type = 1`) supports optional PCA residuals. The hybrid option (`psf_type = 2`) uses a residual grid and also requires the Stage 5 polynomial table for its quality score. A fixed external PSF supplies shear measurements without a training-star count. The default FD star-count cut excludes those measurements.

See [PSF diagnostics and restarts](CPP_PIPELINE_PARAMETERS.md#psf-diagnostics-and-restarts) for the meaning of `poly_chi2`, external calibration limits and Stage 7 replays. The [architecture and validation guide](ARCHITECTURE_VALIDATION.md) covers memory use, parallel execution and regression tests.

For Stage 8 photometry, keep `[init].science_root` pointed at the original archives during Stage 3 if the split CCDs lack zeropoints. Check [photometric calibration](CPP_PIPELINE_PARAMETERS.md#photometric-calibration) when the log reports `signed=0`.

## Common Run Recipes

Merge the relevant snippet below into your `pipeline.ini` and launch with `mpirun -np 4 ./Fourier_Quad_Pipe --config /path/to/pipeline.ini`.

<details>
<summary><b>Recipe 1: Prepare Gaia & External Source Tiles Only</b></summary>

```ini
[process]
run_process_astrocat = true
run_process_extcat   = true
run_process_init     = false
run_process_main     = false
run_process_rearr    = false
run_process_fd       = false

[astrocat]
input_directory  = /data/gaia/raw
output_directory = /data/gaia/tiles
add_header       = true
existing_policy  = fail

[extcat]
input_directory  = /data/sources/raw
output_directory = /data/sources/tiles
```

> Match `[lensing].astrometry_cat` (with `[lensing].astrometry_cat_type = 2`) and `[lensing].source_cat` to these output directories in subsequent measurement runs.
</details>

<details>
<summary><b>Recipe 2: Initialize Science/DQ Archives Only</b></summary>

```ini
[process]
run_process_astrocat = false
run_process_extcat   = false
run_process_init     = true
run_process_main     = false
run_process_rearr    = false
run_process_fd       = false

[init]
science_root = /data/archive/science
dq_root      = /data/archive/dq
output_root  = /data/work
datasets     = g2019: "c4d_19" && "v1"
existing     = fail             # fail | resume | overwrite
```
</details>

<details>
<summary><b>Recipe 3: Run Main Shear Measurement on an Existing Exposure List</b></summary>

```ini
[process]
run_process_astrocat = false
run_process_extcat   = false
run_process_init     = false
run_process_main     = true
run_process_rearr    = false
run_process_fd       = false
expo_list            = /data/work/expo_g2019.list

[init]
datasets = g2019: "c4d_19"

[lensing]
astrometry_cat = /data/gaia/tiles
source_cat     = /data/sources/tiles
process_stage  = 340510170
```
</details>

### Single-exposure POFK photometry

To obtain one measurement per source per CCD from an existing reduction, run the main phase with this INI. Set the exposure list for your survey. During dataset initialization, `process_init` creates one subdirectory per exposure in `stamps/fits_Photometry/`, `stamps/dat_Psfreal/` and `stamps/cat_photometry/`. Stage 8 uses the photometry stamps generated by Stage 3 and the spatial PSF table generated by Stage 5.

```ini
[process]
run_process_astrocat = false
run_process_extcat = false
run_process_init = false
run_process_main = true
run_process_rearr = false
run_process_fd = false
expo_list = /data/work/expo_rband.list

[lensing]
process_stage = 19
pofk_mask_radius = 1            # 1: 3x3 (default); 2: 5x5
ext_cat = 0
```

Run `mpirun -np 4 ./Fourier_Quad_Pipe --config pofk.ini` from `cpp_Standard`. Every nonempty CCD uses three inputs under `<dataset-root>/stamps/`, each with the exposure subdirectory and chip prefix.

| Stage | Directory | Filename suffix | Content |
|---|---|---|---|
| 3 | `fits_Photometry` | `_photometry.fits` | One plane-subtracted 64×64 image extension per target. Masked pixels are stored as `-99999.9` in ADU, and the existing `NFILL` header records their count. The primary header carries the integrated ADU zeropoint and gain. Each valid image header carries the three local sky coefficients and their covariance. Stage 3 fits a plane to the eight-pixel border of a 112×112 cutout, excluding the central 96×96. The central 64×64 uses one-based plane coordinates 25–88 on both axes. |
| 3 | `dat_SrcInfo` | `_source_info.dat` | Stage 8 reads one-based positions and sky RMS in ADU from columns 2–4 (`xp yp sigma`). Stage 6 appends `flux2 SNR_F` after the original columns. |
| 5 | `dat_Psfreal` | `_PSF_real_cubic.dat` | The first line lists `# valid nused nx ny`, followed by the fit status. A valid model has a 55×55 grid, ten spatial cubic coefficients per grid point and the positions of its calibration stars. |

With prior Stage 1 and astrometry products available, `process_stage = 7315` runs Stages 3, 4, 5 and 8 together. Stage 3 selection follows the configured catalogue mode. Stage 8 can read its products in either mode and uses only the chip names from the exposure list. Stage 8 pairs catalogue rows with image extensions in Stage 3 publication order. Stage 5 writes the real PSF at the end of the per-exposure routine after completing the selected local or hybrid power fit. Different positions, including their pixel phases, can yield different PSF kernels.

Stage 8 detects masks directly from stamp values `< -99999.0`, before gain or flux-unit conversion. It does not use `NFILL` to locate masks or decide whether a stamp is masked. `[lensing].pofk_mask_radius` selects a fixed square neighborhood: `1` means 3×3 and is the default; `2` means 5×5. Other values are rejected. The C++ driver passes this setting to the Python worker as `--mask-radius`. Neighborhoods include diagonals, exclude the pixel itself and are clipped to the existing 64×64 stamp.

Weight redistribution follows two passes:

1. **Build interpolation layers.** Begin with the originally valid pixels. In each synchronous round, every remaining masked pixel with at least one available neighbor is assigned the mean of its available neighbors conceptually, and their dependency is recorded. Available neighbors are originally valid pixels or pixels assigned in earlier rounds. Pixels assigned in the current round become available only in the next round, so the result does not depend on the order of pixels within a round. Repeat until all masked pixels have been assigned.
2. **Propagate weights back to measured pixels.** Start from the six original kernels and traverse those layers in reverse order. Divide each interpolated pixel's **current accumulated** six weights equally among the neighbors recorded for that pixel, then set its effective weights to zero. Weights received from later layers continue through earlier layers. The final effective weights are supported only on originally valid pixels.

An initially empty local neighborhood no longer causes measurement-failure bit 64. For a finite stamp with at least one originally valid pixel, the layers can reach every masked pixel on the connected 64×64 grid. In particular, a fully masked 5×5 block surrounded by valid pixels is handled over successive rounds. The local radius remains fixed, but a chain of dependencies can carry influence across a larger masked region. Dependencies exist only in memory: no extra FITS headers, image extensions, mask files or interpolation records are written. If the entire stamp is masked, there is no measured pixel to use; Stage 8 sets invalid-input bit 4 together with mask bit 8 and does not fabricate a zero-flux measurement.

The six fluxes and all 21 covariance entries use the resulting effective weights on valid pixels. Sentinel values are excluded from both flux and pixel-noise calculations. The fitted sky-plane covariance is propagated with the same effective weights and the coordinates of those valid pixels, so reused pixels contribute their combined weight to the covariance. The C++ total-flux inference and its frozen calibration coefficients are unchanged.

For a fixed mask, this is algebraically equivalent to the layered local-mean interpolation above. It preserves each kernel's weight sum when at least one originally valid pixel remains, but assumes that the interpolated mean approximates the missing surface brightness; it does not guarantee the original response or total flux for arbitrary masked structure. The covariance propagates measurement noise, not interpolation bias. The default 3×3 neighborhood keeps each averaging step more local, which can better preserve detail and limit curvature bias. The optional 5×5 neighborhood offers more potential initial neighbors and can require fewer rounds, at the cost of more work per round and averaging over a larger area. Neither radius is universally more accurate or faster.

Stage 8 writes each CCD catalogue to `<dataset-root>/stamps/cat_photometry/<exposure>/<chip-prefix>_photometry.cat`. The 33 columns are quality flags, six signed fluxes, 21 lower-triangular covariance entries and `flux error lo68 hi68 mag`. Position and source ID come from the corresponding source-info row. Common flux units have zeropoint 22.5. Every unavailable numeric measurement in this final catalogue is written as the literal `-99999.9`. A measured nonpositive flux retains its signed value and has `mag = -99999.9`. An unflagged measurement has `flags = 0`. Bits 8 (stamp contains masked pixels) and 16 (PSF evaluated outside the calibration-star footprint) are informational and can be combined. Bits 4 (invalid source or stamp, including an entirely masked stamp), 32 (unavailable calibration) and 64 (measurement or inference failure) invalidate total flux. Non-finite pixel values and other measurement failures retain the existing failure handling. To select successful total fluxes including flagged-but-measured targets, require `(flags & 100) == 0`. For magnitudes also require positive flux.

The native build needs Python 3 with NumPy, SciPy, and Astropy for the pixel worker. `FQ_POFK_PYTHON` selects the interpreter (default `python3`); `FQ_POFK_WORKER` overrides the packaged `src/process_main/pofk/worker.py` path relative to the executable. The Docker and Apptainer launchers mount the same source tree, and newly built images include these Python dependencies.

The bundled worker handles up to 16 detectors sequentially per Python process. Its input files, measurements and catalogues remain separate for each detector. A custom worker set with `FQ_POFK_WORKER` receives one detector per invocation. Deploy the matching Python sources together with the native executable.

### Updating POFK mask redistribution

After replacing the source files, run `make clean` and then rebuild the executable in `cpp_Standard` with `make -j4` and your usual compiler/library options. Deploy the accompanying Python worker files as well; if `FQ_POFK_WORKER` points elsewhere, update that copy too.

Keep the original exposure list, `ext_cat` mode and other reduction settings. The stages to rerun depend on how the existing `_photometry.fits` files store masked pixels:

| Existing Stage 3 photometry product | Main-stage selection | Required action |
|---|---|---|
| Masked pixels already stored as `-99999.9` | `19` | Rerun Stage 8 with the updated worker and corresponding Stage 5 PSF tables. Stage 3 does not need to run again. |
| Masked pixels replaced with random noise by an older version | `95` (`5 * 19`) | Regenerate Stage 3 and rerun Stage 8, using existing Stage 1/2 products and the corresponding Stage 5 PSF tables. `NFILL` counts cannot recover the overwritten mask locations. |

For existing sentinel-based stamps, use:

```ini
[lensing]
process_stage = 19              # Stage 8 only; use 95 for old random-filled stamps
pofk_mask_radius = 1            # Default 3x3; set 2 for 5x5
```

Use the photometry recipe's main-only phase switches above, then run:

```bash
mpirun -np 4 ./Fourier_Quad_Pipe --config /path/to/pofk.ini
```

Once this version has been built and deployed, changing `pofk_mask_radius` only requires an INI update and another Stage 8 run; it does not require recompilation or regenerating Stage 3/5 products.

If migration from random-filled stamps requires Stage 3, that stage also rewrites the source-info table, source/noise stamps, star-candidate products and, in external-catalogue mode, the matched original catalogue. Its source-info table no longer contains columns previously appended by Stage 6. When maintaining the shear reduction as well, rerun the dependent stages together: use `process_stage = 1078282205` for Stages 3–10 with existing Stage 1/2 inputs, or `6469693230` for all ten stages. Run `rearr` and `fd` again if you also need to refresh their derived shear products. These downstream shear reruns are not required for a Stage 8-only update to existing sentinel-based stamps.

Stage 8 publishes the final per-CCD `_photometry.cat` directly. Stage 10 combines shear catalogues and does not read or merge these photometry files; it is not needed solely to publish the updated POFK measurements.

---

## Output Directory Structure & Products

```text
<output_root>/
├── expo_<target>.list                  # Top-level exposure list (per-exposure chip lists)
├── fits_<target>.list                  # Extracted Science FITS manifest
└── <target>/                           # Dataset root (e.g., g2019/)
    ├── science/                        # Extracted per-CCD Science FITS
    ├── dqmask/                         # Extracted per-CCD DQ mask FITS
    ├── expolists/                      # Per-exposure chip lists
    ├── astrometry/                     # WCS headers and astrometric residuals
    ├── stamps/                         # Intermediate stamps, power spectra, PSF models
    ├── result/
    │   └── <exposure>_all.cat          # Per-exposure combined shear catalog
    ├── baked/
    │   └── subcat_*.cat                # Spatially partitioned subcatalogs (process_rearr)
    └── fdout/
        └── FD_test_comb.dat            # Field-distortion calibration table (process_fd)
```

- With the default 18 external columns and `ext_cat = 1`, `<exposure>_all.cat` has 45 columns. These comprise the external fields, `EXPO_NUM`, `ccD_NUM`, 24 Stage-7 fields, and exposure `Chi2`.

---

## Troubleshooting

| Symptom / Error | Cause & Resolution |
| :--- | :--- |
| **MPI compiler or library not found** | Check `CXX`, `STACK_PREFIX`, `EIGEN_INCLUDE`, and loaded `module` environment. |
| **Unknown CLI option** | Only `--config PATH` is accepted; move all phase/path options into `pipeline.ini`. |
| **Unknown INI key** | Verify section and key spelling against [CPP_PIPELINE_PARAMETERS.md](CPP_PIPELINE_PARAMETERS.md). |
| **Commented INI entry has no effect** | `# key =` retains compiled defaults; remove `#` and provide an explicit value. |
| **Missing Gaia or source tiles** | Check directory path, Type-1 vs. Type-2 naming (`astrometry_cat_type`), prefix, and sky footprint. |
| **Stage 10 (`29`) rejected** | Include Stage 9 (`23`) in `[lensing].process_stage`. |
| **Rerun refuses existing outputs** | Set `[init].existing` (or catalog `existing_policy`) to `resume` or `overwrite`. |
| **Outputs written to unexpected path** | Downstream phases derive dataset roots from the FITS paths inside `expo_<target>.list`, not solely from `[init].output_root`. |
