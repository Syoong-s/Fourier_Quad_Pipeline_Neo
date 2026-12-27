# Runtime architecture and validation

[Native guide](CPP_GUIDE.md) · [Parameters](CPP_PIPELINE_PARAMETERS.md) · [Detection and PSF science tests](MAIN_PROCESS_VALIDATION.md)

The comparison baseline is commit `8a7e2f8`. It already contains the local-noise detector, the optional projection shrinkage and the Type 4 star-selection changes. These are held fixed for performance comparisons. The production random number initialization and order of random draws within each exposure are unchanged.

## Execution and data ownership

| Component | Work and lifetime | Correctness checks |
| --- | --- | --- |
| Configuration and preparation | Rank zero reads the INI. All ranks validate the schema. The two catalogue adapters share the tile pipeline. Paths, offsets and starting rows travel in batches. | Quoted list paths retain spaces. A record missing its required count fails even at end of file. Initialization retains the physical CCD number. |
| MPI scheduling | An exposure belongs to a worker until completion. The manager consumes one termination request from every active worker. PCA counts eligible ranks in each full or partial rank group. A job with no eligible workers runs on rank zero. | Empty queues, delayed workers, fewer jobs than ranks, singleton and throttled layouts are exercised. |
| Stage 1 | Release flat and DQ arrays after applying calibrations. Transfer ownership of the science plane to defect detection. Share the quadratic inverse and evaluate adjacent interior centers in batches. | Edge patches and non-finite inputs follow the scalar implementation. The default background polynomial retains the coefficient accumulation order. |
| Stage 2 | The WCS solver retains its projection, polynomial basis, pivoted QR and quality checks. Cache repeated powers within each coordinate transform or derivative. | Test the inverse, forward projection, field distortion, RA wrap and physical CCD keys. Keep a recorded rejection separate from a missing or damaged solution. |
| Stage 3 | A bitmap preserves the original island seed and flood-fill order. Reuse the normalized-image buffer after detection. For complete stamp rims only, reuse QR when all ordered coordinates match. Each fit uses fresh pixel values and variance. | Check both catalogue modes, partial bitmap words, threshold equality, DQ handling, both detection sigma modes, all three noise products and nonpositive half-light areas. |
| Stages 4 and 6 | `PowerCube` reads paired FITS cubes in batches of up to 64 planes. Source metadata uses fixed-width rows. A failed source keeps its position and a zero power plane. | Validate both input shapes and counts. Noise type 3 supplies power directly. The source center is inspected before power correction. Only the star branch applies final star normalization. |
| Stage 5 | Reuse fit metadata and read the chosen star planes in runs. PCA streams residuals in sample order. Only CCDs with usable block surfaces occupy full shared component slots. | Validate stored counts, CCD identity, finite coefficients, model orientation and fallback. The covariance and eigenvector calculation still requires dense matrices for a populated detector. |
| Stage 7 | Check the fitted-star calibration before applying any residual. Evaluate polynomial coefficients in contiguous pixel order. Cache radii for the current Fourier grid and keep the strict circular cutoff and accumulation order inside the window. | Compare the radius, five shear quantities, positions, parity, usable rows and diagnostic column. A Stage 7 replay restores the PCA cache collectively. |
| Stage 8 | A bundled worker processes up to 16 CCDs sequentially per interpreter. The separable FFT skips zero input rows and unused output rows. Single-detector worker overrides remain supported. | Check source order, signed flux, covariance, flags, finite handling and catalogue publication for each CCD. |
| Stages 9–10 | Reduce the six exposure parameters in place. The paired reader consumes one source and one external row before applying cuts. | Stage 10 requires Stage 9 in the same invocation. Compare complete merged rows and exposure summaries. |
| Spatial rearrangement | Keep rows in pages of 4,096 during reading. A single rank retains its own pages. Multiple ranks send batches in source order and release each consumed page. The emitted list comes from the current nonempty partitions. | Earlier files are left on disk. Use the new list to avoid consuming stale partitions. Sort keys retain exposure and source order for ties. |
| FD | Grow the selected fields on demand up to `nmax_per_core`. Release star-selection inputs after compaction. The manager also reads data on a one-rank run. | Missing inputs and capacity overflows fail. The default four-bin estimator uses exact integer prefix counts within the float precision limit. Larger totals preserve the original reduction layout. |

The bounded FITS writers check the expected count and close the temporary cube before publishing it. The limits above apply to pixel batches. Source metadata, retained stellar samples, catalogue partitions, active PCA components and FD measurements still depend on input size. For a populated PCA fit the covariance alone grows as `ns^4`. Budget memory per concurrent worker.

The rearranger skips the sky grid for one partition. For multiple partitions a shared bitmap represents occupied tiles. Only their weights enter the reduction. Rank zero splits them in the original weighted k-d order and broadcasts the compact assignments. Integer bins preserve the ordering of the original tile centers. Numeric send buffers hold up to 8 MiB per rank, or one wider row. The MPI datatypes express counts and displacements in whole rows. Each sender writes to a checked range in the receiving table. Ranks with no remaining rows complete all rounds. Each rank still needs memory for its assigned catalogue rows and sort keys.

The optional FD jackknife draws from populated ranks only. Empty workers previously contributed artificial sky positions. Spherical k-means assigns blocks of up to 32 positions, retains the first matching center on ties and sums in source order. It stops early only after an iteration with exactly unchanged centers and no empty-cluster reseeding. The regression checks the next random draw as well as the centers.

### External detection and list formats

External deblending visits the catalogue in file order. Every parseable row contributes to the original row number, including rows outside the CCD. All in-bounds redshifts in the allowed interval contribute to the island decision even at the chip edge. Candidates with sufficient stamp margins wait until all tiles have been processed. If their records and text exceed an 8 MiB payload budget, discard that cache and rescan the tiles for extraction. This preserves draw order and bounds retained records. It does not cap the whole process RSS. The accepted external lines and source metadata stream to disk in matching order.

The initializer writes one image path per line, preserving internal spaces. Main, rearrangement and FD directory discovery share this parser. The top-level list uses a quoted path followed by its chip count. The FD partition list contains path tokens with quotes for embedded whitespace. Set `f77_max_path` to a positive byte limit for compatibility with whitespace-delimited F77 consumers.

## Scientific comparisons

Use the [PSF diagnostics table](CPP_PIPELINE_PARAMETERS.md#psf-diagnostics-and-restarts) for branch-specific outputs. Two branches previously divided by an absent polynomial deviation, which invalidated all 24 fields. The PCA branch compared the corrected power with a zero buffer. These cases require a distinct check of the repaired diagnostic and the original 23 remaining fields.

1. Use separate output roots with identical image bytes, physical CCD numbers, DQ maps, WCS and catalogue columns. Keep MPI layout, build flags and math libraries fixed for each pair.
2. For replay tests, retain immutable inputs at the stage boundary. For end-to-end testing, start each run from fresh products. Preserve the same test seed or reuse identical random inputs. Independent production runs can draw different noise even when configured identically.
3. Check complete file inventories, source IDs, retained coordinates, valid rows, selected stars and the five Fourier quantities. Use SHA-256 for FITS bytes and replace only the temporary root in text before hashing. An empty or all-sentinel table can still have a stable hash.
4. For a hybrid fit, independently evaluate the polynomial at the training stars and target coordinates. Recompute the sample mean, deviation and standardized distances. Check the actual shear against the hybrid map. For PCA compare the score with the polynomial-only result and check both an active block and a fallback block.
5. Time each executable separately from hashing. Alternate execution order. Report the median wall time and maximum resident memory per process. On a distributed job the maximum rank RSS and the total node memory answer different questions.

For Stage 8, separate an uncalibrated pass from one that computes flux. Check the [photometric calibration](CPP_PIPELINE_PARAMETERS.md#photometric-calibration) stored by Stage 3. In a paired calibrated test, provide identical target rows, image extensions and PSF coefficients, then compare all 33 fields including flags and signed flux. Timing a catalogue with zero successful measurements captures startup and error handling only.

## Build environments

| Dependency | Linux local test | PI2 CPU test |
| --- | --- | --- |
| C++17 / MPI | GCC 15.2.0, Open MPI 5.0.10 | GCC 12.3.0, Open MPI 4.1.6 |
| FITS and FFT | CFITSIO 4.6.4, FFTW 3.3.11 in both precisions | CFITSIO 4.3.1, FFTW 3.3.8 in both precisions |
| Linear algebra | Eigen 3.4.0, OpenBLAS 0.3.33, LAPACK 3.11.0 | Eigen 3.4.0, Netlib BLAS/LAPACK 3.11.0 |
| Python worker | Python 3.12.13, NumPy 2.5.0, SciPy 1.18.0, Astropy 8.0.0 | Python 3.12.13, NumPy 2.4.3, SciPy 1.17.1, Astropy 8.0.0 |

The native build uses GNU Make (4.4.1 locally). Run from `cpp_Standard` with the MPI wrapper and dependency search paths available. Configure `pipeline.ini` for a writable dataset as described in the [configuration guide](CONFIGURATION.md).

```sh
make -f Makefile -j4 CXX=mpicxx
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export FQ_POFK_PYTHON="$(command -v python3)"
./Fourier_Quad_Pipe --config pipeline.ini
```

### Local overrides

Use the optional include and library search paths for a non-system installation. Set `STACK_PREFIX` to the dependency prefix and `EIGEN_INCLUDE` to the directory containing `Eigen/`.

```sh
make -j4 CXX=mpicxx STACK_PREFIX="$STACK_PREFIX" EIGEN_INCLUDE="$EIGEN_INCLUDE"
```

### Checkout regression tests

Run after building in a checkout. Make exposes these tests through `GNUmakefile`. Source release archives omit this file and the test directories. The production `Makefile` is self-contained.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
make stage1-test main-science-test stage5-selection-test
make architecture-test MPIEXEC=mpiexec TEST_RANKS=4
make pofk-stamp-test pofk-psf-test pofk-inference-test pofk-catalogue-test
python3 -B -m unittest discover -s tests -p 'POFK*Test.py'
python3 -B -m unittest discover -s ../cpp_docker/tests
```

`architecture-test` checks FITS streaming, polynomial and PCA models, MPI scheduling, numerical binning, partition publication and FD failure paths. The launcher tests exercise configuration and command generation. They can run independently of a container build.

### Cluster execution

On PI2 the test jobs loaded the MPI compiler stack and linked the local CFITSIO installation. Adjust module names, dependency prefix and launcher to the target installation. Build and run inside a scheduler allocation as in the [HPC guide](HPC.md).

```sh
module load gcc/12.3.0 openmpi/4.1.6-gcc-12.3.0
module load fftw/3.3.8-gcc-12.3.0 eigen/3.4.0-gcc-11.2.0 netlib-lapack/3.11.0-gcc-9.3.0
make -f Makefile -j2 CXX=mpicxx STACK_PREFIX="$STACK_PREFIX"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export FQ_POFK_PYTHON="$(command -v python3)"
mpiexec -np "$SLURM_NTASKS" ./Fourier_Quad_Pipe --config pipeline.ini
```
