# Main-process validation

[Parameter reference](CPP_PIPELINE_PARAMETERS.md) · [C++ guide](CPP_GUIDE.md) · [Test sources](../cpp_Standard/tests/)

The [projection check](#stage-3-projected-sigma-shrinkage) tests the optional shrinkage for external positions, including its indirect effect on PSF stamps through the shared random stream.

The [Stage 3 detection comparison](#stage-3-detection-noise) tests the independent `DetectionSigmaType` switch, including projected targets and the impact on PSF selection. It uses the same local Type 2 blank model on both sides.

The [Type 2 follow-up](#type-2-local-noise-validation) measures the additional effect of local blank matching. The earlier comparison against `7d11e92` below used the amplifier plane for Type 2. Read its source counts, PSF results and timings as the baseline for the follow-up.

## Scope and operating choices

The comparison is against `7d11e92`. Keep the data, physical detector assignments, configuration and input order identical between versions. The tests cover image preprocessing, blind and external source extraction, and the local Type 4 PSF fit. They do not measure shear calibration, rerun the astrometric solution or validate every combination of the legacy, hybrid and multiscale paths.

* **Stage 1** fits each amplifier separately. The initial polynomial prevents the local clipping step from following a steep sky gradient. Symmetric clipping, exclusion of a four-pixel neighbourhood and refitting at the centroids of retained pixels reduce residuals from source wings and irregular holes. The optional 64-pixel axis profiles require adjacent support. They are stored in the normalized FITS file so Stage 3 can reproduce the subtraction. Broad astronomical light can still enter the fit.
* **Masking** separates the temporary sky exclusion from the published mask. Physical detector identity, finite SCI, flat, DQ, saturation and the amplifier geometry are checked before use. The sharp-gradient test considers both endpoints. Line tests use a transverse comparison, continuation along the line and a second check away from star wings for isolated marginal positive excursions. A connected source touching a genuine defect can still be excluded.
* **Stage 3** reconstructs the noise amplitude from a variance plane calibrated with both four-pixel diagonals of usable squares. A weakly supported, implausible gradient is checked against local robust widths. This estimate can be biased when pixel correlations persist to that separation. The real-space noise stamp uses randomly ordered blank candidates in the same amplifier, with an outer ring as a fallback. A fitted amplitude ratio scales the blank. The measured random fluctuation is preserved. The chosen blank can change the power spectrum between runs.
* **Source association** uses eight-connected islands and the original blind peak after local background subtraction. In external mode the projected position must be supported by a nearby footprint or a limited aperture check. A masked centre is invalid. The blind search thresholds remain 2σ for the island, 4σ for the core and six pixels for the minimum area.
* **Stage 5** estimates the Type 4 pair cutoff from the lower half of the nearest-neighbour distance distribution, subject to a minimum sample size. A fixed, mutually consistent group can restore compatible stars. Provisional stars face independent neighbourhood and spatial comparisons that include Fourier extent and a joint radial-moment and ellipticity check. An absolute ellipticity cut would discard genuine anisotropic PSFs. A bounded S/N weight limits noisy candidates' influence on the fit. The minimum remains 16 stars and the weights are shrunk when their effective sample size would fall below 16. Grouping types 1–3 retain their selection criteria. They can still receive different Stage 3 candidates.

Run Stages 1 and 3 with matching executables and regenerate downstream products. A new executable accepts polynomial-only normalization from older runs. An old executable cannot account for new `FQSKY` profiles. Calibrations with conflicting detector IDs should be corrected at the input. A DQ remap leaves the science, list and astrometric row identifiers unchanged.

## Reproduction

From `cpp_Standard` use a C++17 MPI wrapper, CFITSIO, single and double precision FFTW, Eigen, BLAS and LAPACK. The examples assume the dependency prefixes have already been set. Use the checkout's GNUmakefile for tests. Release archives may omit tests.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
make -f Makefile -j2 CXX=mpicxx STACK_PREFIX="$STACK_PREFIX" EIGEN_INCLUDE="$EIGEN_INCLUDE"
make -j2 CXX=mpicxx STACK_PREFIX="$STACK_PREFIX" EIGEN_INCLUDE="$EIGEN_INCLUDE" stage1-test main-science-test stage5-selection-test
python3 tests/MainProcessSynthetic.py --program ./Fourier_Quad_Pipe --baseline "$OLD_PIPE" --seeds 43 97 173 > comparison.csv 2> comparison.log
```

`OLD_PIPE` points to a separately built reference executable. Omit `--baseline "$OLD_PIPE"` to test only the current one. The script generates FITS images in a temporary directory, runs the native pipeline, reads the normalization metadata and matches the selected stars to the injected positions. It needs Python, NumPy, SciPy and Astropy. The blank control CCD deliberately has no usable PSF model. A failed sky estimate is recorded as an invalid CCD and excluded from paired residuals.

For a survey run, use a fresh output tree per build and set `expo_list` in an INI with only the main process enabled. Invoke `./Fourier_Quad_Pipe --config run.ini` inside the scheduler allocation. The paired benchmark used `sbatch --partition=cpu --nodes=1 --ntasks=1 --cpus-per-task=1` per array element. Two cores were used for compilation. No image processing ran on the login node.

| Environment | Versions used |
| --- | --- |
| Local WSL | GCC 15.2.0, Open MPI 5.0.10, CFITSIO 4.6.4, FFTW 3.3.11, Eigen 3.4.0, BLAS/LAPACK 3.11, OpenBLAS 0.3.33 |
| Local validation | Python 3.12.13, NumPy 2.5.0, SciPy 1.18.0, Astropy 8.0.0, pandas 3.0.3, Matplotlib 3.11 |
| Cluster | GCC 12.3.0, Open MPI module 4.1.6 with FFTW 3.3.8 loading 4.1.5, Eigen 3.4.0, Netlib LAPACK 3.11.0, CFITSIO 4.3.1 |
| Cluster diagnostics | Python 3.12.13, NumPy 2.4.3, SciPy 1.17.1, Astropy 8.0 |

## Survey comparison design

The six full DES r-band exposures were `c4d_141116_073945`, `c4d_151001_003014`, `c4d_170821_094125`, `c4d_181209_034820`, `c4d_161103_040443` and `c4d_180916_053408`, all with suffix `_ooi_r_v1`. The final two provided an additional check during development. The final version was also checked on 12 CCDs from each of `c4d_140124_004246` and `c4d_181214_022033` after the algorithm was frozen. Those CCDs were 1, 5, 11, 17, 21, 26, 32, 39, 44, 50, 56 and 62. They are reported separately.

The primary comparison uses private, correctly paired SCI and DQ links for **both** versions. Match `CCDNUM`, detector position, extension name, exposure number, dimensions and WCS reference coordinates before comparing algorithms. Test the archive's original naming separately. The native settings are `PreprocsType=2`, `NstampType=2`, `PsfGroupingType=4`, `process_stage=2310`, `ext_cat=0`, `ext_psf=0`, `include_mask=2`, `astrometry_trivial=1`, `psf_type=1` and `psf_ms=0`. A separate run uses `ext_cat=1`, the existing astrometric solution, `astrometry_trivial=0` and `process_stage=385` on each version's Stage 1 output.

The timing builds have identical private hooks for a fixed random seed (53460231 plus MPI rank), elapsed wall time and process CPU time. These hooks are absent from the distributed code. New and old runs alternate order across exposures and use one rank on the same node for each pair. Totals sum stage times over exposures and exclude queuing, compilation and diagnostic scripts. Load on a shared filesystem can change wall times. Separate runs with normal random seeds check repeatability.

### Scoring

* **Sky and noise** use up to 448 fixed 64 × 64 windows per CCD. More than 85% of a window must be usable in the raw input. Exclude samples beyond 3.8 robust standard deviations and a four-pixel rim. More than 65% must survive. Fit an independent local plane, estimate its residual RMS and compare both models on identical pixels. The sky statistic is the absolute mean background residual divided by the window RMS. The noise statistic is the absolute fractional difference between the model RMS and that local RMS. Take medians within each CCD, then across paired CCDs. This check is a local proxy. Simulations with known sky and variance provide the absolute calibration test.
* **Object labels** use a DES Y6 match within 0.6 arcsec with the runner-up beyond 0.8 arcsec and `FLAGS_FOOTPRINT=1`, `FLAGS_FOREGROUND=0` and `FLAGS_GOLD=0`. Treat `EXT_MASH` 0–1 as point-like and 3–4 as extended. A Gaia association uses a two-pixel radius. The selection does not depend on these labels. See the [DES Y6 Gold field definitions](https://userquery.linea.org.br/metadata/des_y6_gold/des_y6_gold/). A flagged fraction is not a true contamination rate. Image ellipticity uses a Gaussian window of width four pixels and four centroid updates on the central 33 × 33 pixels. The Fourier comparisons use separate definitions.
* **PSF prediction** uses the same candidate coordinates in both versions with a point-like label or Gaia match and no extended label. Reconstruct the 64 × 64 polynomial coefficients and means with independent QR solves. Require agreement within 10⁻⁷. For an included star divide the residual by one minus its leverage. A withheld candidate has zero leverage. Compare the residual L2 norm with the observed spectrum's L2 norm. Selection and weights stay fixed. Skip models at the 16-star minimum and degenerate leverage cases. This diagnostic tests interpolation on the measured spectra. It does not rerun selection for each removed star.
* **Direction and completeness** use the same positions and pixels for a Moffat profile at two orthogonal angles. The widths are 2.42 and 1.53 pixels in `(1 + r²/6.5)^−3.25`. Peak amplitudes run from 3.3σ to 25σ. Require a clean central 11 × 11 region, at least 1.5 arcsec from a Y6 object and a recovered peak within three pixels. Estimate paired differences with CCD-clustered standard errors. This is a selection test on specific scenes. A shear calibration would require a separate end-to-end experiment.
* **Point and extended injections** use stacks of bright stars in each CCD, subpixel shifts, additional shot noise and either Gaussian or exponential extensions in actual detector backgrounds. There are 32 CCDs per profile family. The point templates use bright reference stars accepted by the old pipeline, so the test does not cover every possible PSF. The smallest extensions increase the median weighted size by only 3.6–3.8%. The other three groups have median size increases of about 10–29%.

## Measurements

### Six complete DES exposures

In total 363 CCDs were attempted. The comparison of residuals uses 159,143 windows on 360 mutually valid CCDs. Counts and times use all attempted CCDs. Individual medians and totals have different denominators.

| Measurement | Reference | Updated |
| --- | ---: | ---: |
| Successful Stage 1 outputs | 360 | 361 |
| Median absolute window sky residual in local noise units | 0.02988 | 0.02543 |
| Signed median residual in the same units | −0.00238 | +0.00372 |
| Median absolute relative error in the local noise amplitude | 1.0424% | 0.9442% |
| Signed median relative noise error | −0.7067% | −0.3720% |
| Masked fraction among DQ-clean pixels, pooled over common CCDs | 3.7166% | 2.5423% |
| DQ-bad pixels left usable in the correctly paired run | 0 | 0 |
| Initial blind detections | 316,855 | 337,433 |
| Published blind sources | 253,524 | 283,709 |
| Published blind sources matched to Y6 | 229,823 | 256,241 |
| PSF candidates | 36,039 | 42,324 |
| Final fitting stars | 23,785 | 30,521 |
| CCDs with a local PSF | 344 | 356 |
| Fitting stars with an extended Y6 label | 44 (0.185%) | 49 (0.161%) |
| Fitting stars with weighted image ellipticity above 0.20, after cleaning | 0 | 0 |
| Median relative PSF prediction error at 28,158 shared reference positions | 4.333% | 4.067% |
| Median change in ellipticity vector between observation and prediction | 0.00873 | 0.00832 |
| Stage 1 wall seconds | 2,504.76 | 1,635.44 |
| Stage 3 wall seconds | 584.41 | 495.97 |
| Stage 5 wall seconds | 89.31 | 104.36 |
| Total wall seconds for Stages 1–5 | 3,212.61 | 2,266.94 |
| Total process CPU seconds | 2,992.31 | 2,093.50 |

All six paired exposures had lower total wall time. The absolute sky statistic improved on 331 of 360 CCDs, and the noise amplitude statistic improved on 327. The signed median sky residual moved slightly above zero. Each of the 360 shared CCDs had more valid blind sources. Their total rose from 253,524 to 283,190. The additional valid CCD provided 519 sources. PSF interpolation improved on 289 of the 339 CCDs with comparable scores. The sample is too small to establish survey-wide performance. Stage 5 consumed 10.72 additional CPU seconds over the six exposures while the total wall time fell by 29.4%.

Both versions rejected CCD 31 on `141116_073945` and `181209_034820`. The new checks reported excessive variance-plane variation and a retained fraction below 20% after the private noise mask, respectively. CCD 48 on `161103_040443` recovered. Fourteen local models were gained and two were lost. CCDs 32 and 47 on `141116_073945` fell below the required number of stars. A shortage of reliable references is still grounds for skipping a fit.

In the separate test with the original SCI and DQ filenames, 36 of 40 CCDs succeeded previously and 480,251 pixels flagged by the physically correct DQ remained usable. The updated version produced 40 of 40 normalizations with zero such pixels. This gain is excluded from the main matched-detector comparison.

### Source selection and noise

* In 112 real CCD backgrounds there were 59,860 nonblank positions with paired orthogonal injections. The initial detection count rose from 101,845 to 104,739 out of 119,720 trials. The final count rose from 89,928 to 98,743. The new version recovered 9,331 trials missed previously and lost 516. Each version accepted 6 of 17,214 blank controls. A negative-residual test on 28 CCDs returned 12 and 13 accepted sources respectively, with no PSF candidates. Neither check measures the full false-positive rate.
* Tightening the recovery radius from three pixels to one gives 62,731 and 69,000 accepted trials. Among the 89,412 trials recovered by both versions within three pixels, only nine return a different peak pixel. On all recovered trials the median radial offset from the injected position is 0.721 and 0.719 pixels respectively. The updated mean x and y offsets are +0.0031 ± 0.0026 and +0.0031 ± 0.0027 pixels, with one CCD-clustered standard error. These are peak-pixel offsets conditional on detection, independent of the directional difference in completeness.
* For the 0° minus 90° pair, final completeness changed from −0.113 to −0.282 percentage points. The difference of these contrasts is −0.169 ± 0.107 percentage points. For 45° minus 135° the corresponding values are −0.423, −0.504 and −0.081 ± 0.098. Uncertainties are one CCD-clustered standard error. Of the 150 net missing 45° recoveries in the new run, 104 correspond to the net difference in masked centres, 43 to the remaining difference in initial detections and 3 to later stamp decisions. In a vertical reflection test, 52,018 trials agreed exactly for centre masks and detections. Final acceptance differed for 147 trials. The updated 45° minus 135° contrast has a CCD-clustered standard error of 0.163 percentage points. When both orientations survive both masks, the contrast is −0.246 ± 0.167 percentage points. This conditioning changes the population. Do not interpret these measurements as proof of zero selection bias.
* Real-space noise stamps had a median ratio of measured to model amplitude of 1.00094, previously 1.00414. The median absolute discrepancy decreased from 0.850% to 0.795%. An independent comparison of eight short-lag correlation coefficients on 91,834 matched stamps gave median RMS differences of 0.00842 and 0.00857 from the local sky. Amplitude calibration improved. Spatial covariance reconstruction remains a limitation.
* On 42 CCDs in external mode published sources **decreased** from 33,732 to 32,747. Among entries linked to a projected position, offsets above five pixels dropped from 2,881 to 158, excess assignments to the same peak from 1,094 to 118 and invalid centres from 36 to zero. A large offset can be real for an extended source. The local models covered 41 CCDs in both runs, fitting stars increased from 2,724 to 3,492 and extended labels increased from 7 to 10. Median prediction error on 3,277 common point-like candidates fell from 4.113% to 3.905%. The combined Stage 3–5 wall time fell from 165.65 to 149.89 s. Two of six pairs ran more slowly.
* On 28 of those 42 CCDs, 2,902 previous matches disappeared and 2,317 appeared. A separate Gaussian aperture of width 2.5 pixels found median S/N of 2.66 among measurable losses with a distant peak, compared with 27.67 for new associations. The losses still include 22 clean point-like matches with aperture S/N of at least 10. Of these, 10 failed masking, 5 failed later stamp checks, 3 lacked a valid core, 3 lacked an acceptable blank and 1 was too far from the detected footprint. Among 31 previously unmasked centres lost to new masks, 20 were associated with column tests and 11 with the halo test. Fourteen of the column cases were on physical columns with evidence in all four exposures. Recurrence is supporting evidence and does not establish an individual object's identity.

### Isolating Stage 5

For each row below the same upstream candidate table and the same Fourier stamps were supplied to both versions of Stage 5. The two rows have different reference samples.

| Upstream data | Candidates | Fitted, old → new | Local models | Extended labels | Shared point-like checks | Median prediction error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Reference | 36,039 | 23,785 → 26,414 | 344 → 350 | 44 → 47 | 28,345 | 4.340% → 4.173% |
| Updated | 42,324 | 26,990 → 30,521 | 352 → 356 | 46 → 49 | 32,736 | 4.171% → 3.935% |

Using the updated survivors with equal fit weights on the second row gave 4.146%. The S/N weights therefore account for part of the gain. The fixed-sample QR checks agreed with the saved model to better than 10⁻⁷ and the fitted effective sample size stayed at least 16 up to floating-point roundoff.

Of the 42,324 updated candidates, 20,123 were labelled point-like and 4,728 extended. Switching Stage 5 alone raised the point-like retention from 15,623 (77.64%) to 17,768 (88.30%). The number of retained extended labels rose from 46 (0.973%) to 49 (1.036%). These are fractions within each candidate class. Using all fitted objects with a clean point or extended label as the denominator, the full-run extended fraction was 44/13,973 (0.315%) previously and 49/17,817 (0.275%) after the update.

The full comparison added 7,249 fitting stars and lost 513. Of the additions, 6,341 were within two pixels of Gaia positions. Eight added and three lost stars carried extended labels. The largest cleaned image ellipticity among the eight was 0.0715. Four new fitting stars exceeded 0.15 and all four were point-like in Y6 with a Gaia neighbour. Among the updated fitting stars, 12,704 had no clean Y6 classification. Of 49 extended labels, 29 were also near a Gaia position. Neither the slight change in label fraction nor a visually round image establishes the contamination rate.

Dropping the extended labels invalidated the 16-star fit on CCD 15 of `141116_073945`. In the remaining 43 affected CCDs the median of the per-CCD median relative prediction changes on a 15 × 30 grid was 0.076%. At the edge of CCD 29 in the same exposure, removing one high-leverage object at (1935, 3667) changed the most sensitive grid point by 36.7%. This object is present in both versions, lies 0.052 pixels from a Gaia match and has a cleaned ellipticity of 0.084. Inspect sparse edge fits before science use. A large leave-one-out change indicates poor support and does not by itself identify a galaxy.

### Additional checks

| Test | Reference | Updated |
| --- | ---: | ---: |
| Two additional exposures, 24 CCDs, median absolute sky residual | 0.03699σ | 0.02656σ |
| Same CCDs, median absolute noise error | 0.895% | 0.849% |
| Valid blind sources | 14,207 | 15,734 |
| Fitting stars and local models | 1,952 / 13 | 2,399 / 20 |
| Extended labels in fitted sample | 0 | 0 |
| Prediction error at 2,344 common positions | 3.811% | 3.680% |
| Wall time summed over these two runs | 192.35 s | 143.01 s |
| 512 injected point sources in 64 DES CCDs | 382 fitted | 466 fitted |
| 768 compact, round or elongated extended injections | 0 fitted | 0 fitted |
| 256 barely resolved injections | 5 fitted | 5 fitted |
| Synthetic fields with valid Stage 1 results | 21 / 27 | 27 / 27 |
| Median sky RMS on the 21 shared fields | 0.01656σ | 0.00479σ |
| Noise amplitude RMS on the short-range correlated subset | 8.658% | 0.197% |
| Point and extended fits in the 21 shared fields | 1,413 / 11 | 1,458 / 0 |

The five barely resolved objects accepted by the old and updated selectors are disjoint. The updated five have model-to-PSF weighted size ratios between 1.029 and 1.037 and cleaned ellipticities below 0.087. Of 512 injected points, 377 were recovered in both runs, 89 only in the update and five only in the reference. This controlled test has no fitted objects among the 768 more extended injections. The small nonzero barely resolved count remains a source of uncertainty.

Three ordinary production runs on each of 18 DES CCDs produced identical normalized pixels, initial catalogues, source positions and candidate positions. The totals of accepted stars were 1,549, 1,556 and 1,555. On a local copy of `CORR-0001300-001` with its own SCI, DQ and saved astrometry, the reference and updated comparisons yielded 124 and 161 candidates, 69 and 93 fitted stars. Three production reruns gave 94, 93 and 94. The target at (905, 693) carries a Tractor EXP label, has a nearby astrometric match and a measured ellipticity of about 0.062. Both versions retain it. The PSF-labelled object at (1808, 1579) has measured ellipticity of about 0.243 and also survives both versions. These cross-matches are proxies.

**Limits for line defects and diffuse light.** On seven synthetic scenes with 700 stars and no injected lines, the stripe and connected-mask test removed 296 of 4,900 star centres previously and zero with the update. In denser scenes the loss fell from 1,204 to 801 of 18,200. For long lines at ±0.5σ the covered pixel fraction rose from 70.1% to 78.6%. On weak 90- and 130-pixel segments at ±0.7σ it fell from 47.2% to 40.7%. In a separate test, subtract two fitted backgrounds of the same image with and without an added exponential source. Measure absorbed flux inside 1.5 half-light radii relative to the injected flux there. The median absorption at radii 20, 100 and 160 pixels was 1.10%, 8.51% and 25.16% previously and 0.71%, 9.84% and 24.26% after the update. Each radius used 12 trials at peaks 0.2σ or 0.8σ. For extended low-surface-brightness photometry use dedicated masks and independent sky controls.


## Regression and compatibility checks

The optimized WSL executable passed the 20 targeted tests for preprocessing, FITS, astrometry, synthetic sky and masks, source association, noise products, Fourier steps, candidate quality and PSF fitting. The production cluster build passed the main-science and Stage 5 test targets. The three test targets in the build instructions also passed locally with AddressSanitizer and UndefinedBehaviorSanitizer. The sanitized blind synthetic run with seed 257 passed on nine CCDs, including the deliberately blank control. Leak detection was disabled. On this WSL installation the sanitizer build required `OMPI_MCA_memory=^patcher` at MPI startup. The ordinary executables were run with the standard MPI settings.

After the survey measurements a strict matching corner case was corrected. With `ext_source_tolerance=0`, the projected position must lie in a selected pixel, with no requirement that the position equal its centre. A regression with a fractional projection failed before this change and passed afterwards. The change affects membership checks only for external projections with tolerance smaller than the distance to the centre of the containing pixel, at most √0.5 pixels. Neither the blind path nor the default 2-pixel criterion changes. The earlier timing measurements are retained. A repeat with the corrected code on the 42 external CCDs regenerated the Stage 1 products, restored the same astrometry, and compared 180 initial, external, published, candidate and PSF tables byte by byte. All matched. The fixed-seed `0001300` image and catalogue checks and the 27 synthetic measurements also matched.

Fixed-input replays on the real single CCD used both the 124-candidate and 161-candidate lists. With the same upstream data, the old and new executables produced byte-identical selection, fit and power files for grouping types 1–3. Type 1 requires 192 candidates with the current settings and skipped the exposure in both cases. Type 2 used 64 and 58 stars respectively, Type 3 used 31 and 38. A separate dense synthetic exposure with 1,096 candidates gave 609, 617 and 581 fitted stars with types 1, 2 and 3 respectively. Those results were also byte-identical for the two executables. This checks isolation of the grouping and fitting changes. The number and content of upstream candidates can still affect every mode.

### Single-CCD alternatives

On `0001300_001`, change one compiled option at a time from the main blind comparison, keep grouping type 4 and use the same astrometric inputs. Counts below are for this one CCD. All output noise products were finite. The lower threshold in the exposure-wide Type 4 check is 60 candidates. The reference run with the legacy preprocessor fell below it.

| Compiled setting | Published sources | Candidates | Fitted | Tractor EXP in the fit | Stage 3 wall seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| `NstampType=1` | 1,932 → 2,031 | 152 → 167 | 86 → 97 | 1 → 1 | 15.22 → 13.52 |
| `NstampType=3` | 1,904 → 1,996 | 147 → 162 | 84 → 92 | 1 → 1 | 152.58 → 155.24 |
| `PreprocsType=1` | 816 → 1,568 | 49 → 92 | 0 → 57 | 0 → 0 | 4.69 → 5.54 |

The repeated EXP label belongs to (905, 693). The legacy preprocessing option still uses its original sky and noise estimators, while the shared defect checks and source extraction have changed. The alternative runs were local compatibility tests with overlapping CPU workloads. Use the paired cluster timings above for performance conclusions.

## Type 2 local noise validation

This comparison changes only the Type 2 noise treatment in Stage 3. Both builds include the Stage 1, detection and PSF changes above. The reference build used the smooth Stage 1 model for the blank gate and transfer. The new build estimates the residual sky scatter at the target and the proposed blank independently of the pixels in both cutouts. See [noise products](CPP_PIPELINE_PARAMETERS.md#noise-products-lensingconfig) for the two quality ratios and their defaults.

### Estimation and safeguards

In each amplifier, keep only unmasked sky pixels outside detected islands and within four nominal sigmas. Require 75% usable pixels per tile and an absolute tile mean at most 0.5 nominal sigma. Subtract the tile mean, take the sample standard deviation and bound its deviation from unity to ±0.25. Store the count and first two moments in a summed-area table. The following sizes refer to the default 64-pixel stamp.

* The broad shell requires 27 of 108 possible tiles. Learn a slope from pairs of disjoint central and surrounding regions elsewhere in the same amplifier. Exclude training rows within 384 pixels of the snapped target row so the training pixels cannot include the target or any possible blank. Require 32 pairs, subtract two nominal slope errors and clamp the gain to [0, 1]. Neighbouring training windows overlap. This subtraction is a regularization choice.
* A near shell with at least 14 of 28 tiles can increase or reduce the prediction when its deviation from unity exceeds four nominal errors. Its weight then grows smoothly from zero. The threshold uses the larger of the observed tile scatter and a Gaussian sampling floor. Correlated pixels affect that floor. With insufficient broad coverage the estimate uses the plane alone.
* For this blank-only comparison `DetectionSigmaType=1` keeps source detection, peak and catalogue significance on the Stage 1 plane. Stage 3 uses the predicted blank width for masking that blank and the target width for replacing masked pixels in both cutouts. Stages 4 and 6 consume the resulting noise spectra. Changes to the blank mask can alter how many random numbers are consumed and which physical blanks are chosen later. The Type 4 selection rules are unchanged.

### Known noise and detector data

For a local check, build as in [Reproduction](#reproduction). Point `OLD_PIPE` to the pre-local Type 2 executable. The test runs the native pipeline from Stage 1 and compares emitted stamp widths to the square root of the mean injected variance over the target stamp.

```sh
make -j2 main-science-test
python3 tests/MainProcessSynthetic.py --program ./Fourier_Quad_Pipe --baseline "$OLD_PIPE" --local-noise --seeds 313 427 769 > local-noise.csv 2> local-noise.log
```

The paired test used the private fixed seed above. Across three skies the two versions each returned 11,659 sources and 3,251 candidates. The fitted counts were 1,896 and 1,893, all matched to injected points. On three more skies (1871, 2081, 3109) with ordinary production seeds, both returned 11,681 sources and 3,229 candidates. The 1,916 and 1,919 fitted samples each included one extended injection. Exact results with ordinary seeds vary. CCD 9 is the empty control.

| Synthetic CCD | Noise field | Median absolute fractional stamp error before | After |
| --- | --- | ---: | ---: |
| 1 | Uniform | 0.745% | 0.745% |
| 2 | 12% smooth modulation | 6.792% | 1.981% |
| 3 | Same modulation with correlated pixels | 6.804% | 1.954% |
| 4 | ±10% steps | 9.981% | 4.746% |
| 5 | Repeated local enhancements | 4.028% | 1.764% |
| 6 | 3% smooth modulation | 1.768% | 0.974% |
| 7 | 125-pixel period with correlated pixels | 2.870% | 2.788% |
| 8 | Isolated 17% increase | 0.780% | 0.861% |

Values are the median of the three per-CCD medians in the paired test. On CCD 8 the median worsened while the 95th percentile improved from 4.655% to 3.520%. Small or abrupt features remain difficult. A separate native `findNoise` experiment used eight fields, eight seeds and 1,000 target draws per field and seed. All 64,000 draws succeeded per build. Median absolute error fell from 6.899% to 1.876% for smooth modulation and from 10.901% to 4.955% for steps. Both uniform-field results rounded to 0.77%.

The DES test used 42 external-mode CCDs from the six exposures above and a disjoint blind set of 24 CCDs from `c4d_141116_073945` plus the two 12-CCD samples from `c4d_140124_004246` and `c4d_181214_022033`. Use fixed Stage 1 products, the same WCS and one rank per job. For the independent width proxy, exclude the central 32 × 32 from the target's 64 × 64 square. Mask detected islands and extreme pixels with a four-pixel margin. Require more than 40% usable area within the same amplifier, remove a plane and cap squared normalized residuals at nine with a Gaussian variance correction. This region is disjoint from the local sky tiles. Real-sky widths have sampling error and can include faint light. For each pair take the relative error against this proxy, then the root mean square over valid targets.

| Mode | Valid / total | Target sigma RMS before → after | Delivered stamp RMS before → after | Median absolute stamp error before → after |
| --- | ---: | ---: | ---: | ---: |
| Blind | 24,281 / 24,290 | 1.709% → 1.577% | 2.009% → 1.973% | 1.315% → 1.298% |
| External | 32,740 / 32,747 | 1.402% → 1.390% | 1.797% → 1.797% | 1.197% → 1.200% |

The first ten columns of the source lists agreed for all 90 CCDs. Candidate counts were 3,989 and 4,670 in both builds. The blind fit changed from 2,928 to 2,919 stars and the external fit from 3,492 to 3,511. The clean Y6 extended-label counts stayed at one and ten respectively. This sample gives no guarantee of equal shear calibration or purity elsewhere.

In a separate diagnostic, restart the random stream at each target using the same pixel-derived seed in each build. Three starting seeds (163891, 3591239, 63804127) gave 171,111 paired draws on the same 57,037 sources. The chosen blank coordinates agreed for 171,085 draws. Restricting to identical coordinates and adequate reference sky, stamp RMS error fell from 2.003% to 1.970% for blind targets (72,821 draws) and from 1.800% to 1.795% for external targets (98,216 draws). For the exposure with the strongest gradient, all matched draws gave 2.326% → 2.267% and 2.238% → 2.161% respectively. Candidate tables agreed in all 270 CCD comparisons. Within each stream the final fitted count differed by at most two per mode. The diagnostic controls random-number consumption between targets. The production executable keeps its usual random stream.

Stage 3 summed wall time changed by +1.17% in blind mode and −1.10% in external mode. CPU time changed by +0.45% and −0.65%. External Stage 3 was repeated in reverse order. For one pass through Stages 3–6, wall times changed by +1.85% and +0.93%. These figures include filesystem effects. Each blind build recorded the same diagnostic columns. The external timing passes omitted diagnostics.

On `CORR-0001300-001`, Type 2 retained the same 1,952 sources, 161 candidates and 93 fitted stars. One blank at (184, 237) for target (424, 77) changed width by −0.266%. The other 1,951 were identical. In separate fixed-seed tests of Types 1 and 3 all 17 downstream files per type agreed byte for byte.

## Stage 3 detection noise

Set `detection_sigma_type = 2` under `[lensing]` to enable the local correction. Mode 1 is the default. Both use the [same detection thresholds](CPP_PIPELINE_PARAMETERS.md#stamps-and-detection-lensingconfig) and leave the normalized image unchanged. Keep the Stage 1 and astrometric products fixed and rerun Stage 3 and downstream processing in a fresh output tree for each setting. The initial mask for estimating local sky is temporary. The corrected detection and stamp recheck determine the source catalogue.

### Reproduction and branch coverage

Use the [build instructions and versions above](#reproduction). The following comparisons use one binary, synthetic data and both catalogue paths. Each command writes a row per seed, setting and CCD. Include the prescribed blank control in the output. A PSF failure on that control is expected.

```sh
make -j2 main-science-test stage1-test stage5-selection-test pofk-stamp-test
python3 tests/MainProcessSynthetic.py --program ./Fourier_Quad_Pipe --local-noise --compare-detection-sigma --seeds 43 44 45 > blind.csv 2> blind.log
python3 tests/MainProcessSynthetic.py --program ./Fourier_Quad_Pipe --local-noise --compare-detection-sigma --external-targets --seeds 43 44 45 > external.csv 2> external.log
```

The native science test uses two amplifiers with opposite noise excursions. It checks the island mask, threshold crossings in both directions, the projected catalogue, the direct and catalogue-based PSF candidate paths, the two reported widths and the independence of the blank amplitude. Run it after rebuilding each `NstampType`. The local regression used types 1, 2 and 3. A separate 72-run check crossed those builds with both detection settings, both values of `ccd_split`, internal and external PSF flags and three source paths (blind, projected without deblending, projected with deblending). All 36 pairs of Stage 3 catalogues agreed byte for byte when toggling only `ext_psf`. This checks the source branch through Stage 3. It does not exercise loading an external PSF in later stages.

### Selection tests

The matched injections used the native Stage 3 island, source, deblending and projected catalogue routines. Evaluate a blind match within three pixels and a projected match by the identity of the input row. An external tile contained the injected targets at a common redshift. Hold the position, sky pixels and subpixel centre fixed while varying the axis ratio and orientation. The Moffat profiles preserve area at fixed scale. The input distortion has amplitude `χ = (1 − q²) / (1 + q²)` and components `χ cos(2θ)`, `χ sin(2θ)`. Compare their means among selected noncircular inputs. Test dependence on amplitude separately with the recovery rate for `q=0.5` minus the rate for `q=1`. Group all repeated renders of a sky together for paired delete-one-sky jackknife errors.

* At fixed true peak S/N with ±10% noise steps, 32 independent skies gave 248,832 renders including swaps of high and low noise. The difference in recovery between high and low noise dropped from 23.55 to 6.52 percentage points in blind mode and from 23.58 to 6.47 points in projected mode. A 125-pixel sinusoid was too rapid for these windows. In uniform white noise all 50,544 selections agreed in each branch. Correlated uniform noise gave one and two changes in 46,656 renders.
* In a smooth 12% modulation, an apparent shift in the second component on the first 31 skies did not recur on 64 new skies. In the combined 95 skies the changes were (−0.000055, +0.000092) and (−0.000127, +0.000115) in blind and projected mode, respectively. All four paired 95% intervals included zero. Both branches share the same image for each comparison.
* The selection function still depends on shape. For example, in the low-noise part of those smooth skies the blind recovery contrast for elongated versus circular sources changed from −0.96 to −1.52 percentage points, with a 95% interval of [−0.91, −0.20] points on the change. Supplying the exact noise field gave −1.68 points. The new setting moves this contrast closer to the known-noise control. At fixed physical flux the high-noise regions are intrinsically shallower.
* At fixed flux on a stepped field, the projected shape contrast changed from −0.635 to −0.402 percentage points in 48 skies. The exact-width result was −0.312. The paired change was +0.233 points with a 95% interval of [+0.023, +0.444]. The additional 32 skies on their own were inconclusive. Correlated noise with the same step and no injected objects gave 653 → 306 blind detections in 201,326,592 pixels and 270 → 162 projected acceptances at 210,112 blank positions. The exact-width control gave 141 and 113.
* As independent directional tests, rotate an elliptical Gaussian PSF of distortion 0.10 and apply a separate finite difference with input reduced shears of ±0.025 to the Moffat profiles. The former test used 221,184 renders. The largest absolute change in PSF alignment was 0.000273. The change in half the trace of the response of selected intrinsic distortion to shear was +0.00420 and +0.00008 for the blind and projected stepped fields. The corresponding values for the smooth correlated fields were +0.00506 and +0.00132. All of these paired intervals included zero. The response intervals are about ±0.01. These tests stop at selection and cannot calibrate the final shear measurement.

### Injections on survey sky

On real DES images, inject one round profile and four rotations of a profile with `q=0.5` per position, after Stage 1. Require a usable 13 × 13 centre and separation of more than 15 pixels from a blind peak and 1.5 arcseconds from the Y6 reference list. Use a detrended 64 × 64 square with the central 32 × 32 excluded as a separate local width reference. It is a noisy proxy. The injected peak is 2.8, 3.2, 3.6 or 4.0 times that reference. Group repeated renders by physical CCD. All reported intervals are descriptive paired 95% intervals without a multiple-comparison correction.

The initial 32 CCDs included 12 from `c4d_141116_073945` and four each from five other exposures. Of 177,370 renders, 118,880 → 118,647 passed in the blind branch and 125,784 → 125,509 in the projected branch. Outside the first exposure these changes were 0 and −2. The projected branch showed a borderline decrease in mean distortion amplitude when giving each axis ratio equal weight. Its change of −0.000158 had a CCD interval of [−0.000315, −0.00000028] and an exposure interval of [−0.000508, +0.000193]. On 12 unused CCDs from the first exposure, this changed sign to +0.000272 with interval [−0.000032, +0.000576].

Across those 44 CCDs the RMS difference from the sky-width reference fell from 1.674% to 1.537% in units of the Stage 1 plane width. The changes in mean input distortion were (−0.000025, +0.000022) in blind mode and (−0.000172, −0.000028) in projected mode. All four intervals included zero. Within the 24 CCDs of the first exposure, the projected first component changed by −0.000358 [−0.000707, −0.000009]. The smallest profile scale contributed most strongly.

An independent 16 chips from that exposure were then tested at 16 new layouts per chip. Their projected first-component change was −0.000187 [−0.000467, +0.000094] overall and −0.000345 [−0.000922, +0.000233] for the smallest scale. The sign persisted. The independent set by itself was inconclusive. On the 40 chips of this one exposure, pooling 293,360 renders gave −0.000260 [−0.000470, −0.000050]. The targeted checks deliberately oversample this exposure.

Across all 60 chips the 81,779 positions gave 408,895 renders. The width-reference RMS changed from 1.760% to 1.595%. The following intervals use CCDs as blocks. Values in the last column are changes in the recovery gap in percentage points.

| Path | Recovered | Change in mean χ1 | Change in mean χ2 | Change in elongated minus round |
| --- | ---: | ---: | ---: | ---: |
| Blind | 272,819 → 271,775 | −0.000087 [−0.000231, +0.000057] | +0.000006 [−0.000182, +0.000193] | −0.0028 [−0.0736, +0.0681] |
| Projected | 289,660 → 288,590 | −0.000178 [−0.000329, −0.000026] | −0.000148 [−0.000344, +0.000048] | +0.0107 [−0.0539, +0.0753] |

For the projected first component, blocking on six exposures gave [−0.000644, +0.000289]. Averaging six individual exposure effects with equal weight gave −0.000021 [−0.000146, +0.000104]. The first exposure supplied 72% of renders. This dependence on the sample warrants caution for directional backgrounds. The 0° minus 90° recovery contrast was unchanged in the initial peak list, but changed by −0.083 percentage points for projected targets, which have their own stamp check.

On the 40 chips from the streaked exposure, replaying 234,688 noncircular projections reproduced both catalogue decisions row for row. Switching just the island mask and associated blank availability gave a first-component change of −0.000007 [−0.000030, +0.000016]. Holding that new mask fixed and switching the width in the stamp recheck added −0.000253 [−0.000461, −0.000045]. Fixing the width to the four-rotation mean at each position gave a total change of −0.000260. Fixing it to the pre-injection sky value gave −0.000230 [−0.000464, +0.000003]. The shift in this field is mainly associated with how the recheck threshold selects objects, with little evidence that the width has to follow the rendered orientation.

### Survey sources and PSF membership

The survey pairs used CCDs 1, 3, 10, 21, 44, 53 and 62 of each of the first six DES exposures listed above. They used `NstampType=2`, `PsfGroupingType=4`, `psf_type=1`, `ext_psf=0`, `deblending=1` and the same Stage 1 images, DQ masks and WCS within each pair. The setting changed the common initial count from 39,035 to 38,935. Mode 1 reproduced the existing projected source files on all 42 CCDs. Use physical positions for blind matching and original catalogue IDs for projected matching. Count final stars from the valid blocks of `star_comp_expo.dat`.

| Path | Final sources | Added / lost | Candidates | Added / lost | Valid PSF chips |
| --- | ---: | ---: | ---: | ---: | ---: |
| Blind | 32,663 → 32,616 | 63 / 110 | 4,852 → 4,852 | 2 / 2 | 41 → 41 |
| Projected | 32,747 → 32,750 | 17 / 14 | 4,670 → 4,670 | 2 / 2 | 41 → 41 |

The blind counts use exact peak coordinates. A shifted peak can contribute one loss and one addition. Of the 173 changes, 163 were in `c4d_141116_073945`. Median stacks of raw, unrotated 41 × 41 cutouts for both the 106 departures and 57 arrivals showed diagonal streaks. All 163 had unflagged central six-pixel radii. Median background products for pixel offsets of (5, −5) and (5, 5) were 0.0685 and 0.0222 in units of locally estimated variance. On the same CCDs of `c4d_151001_003014` they were 0.0039 and 0.0043. A scalar width cannot remove directional correlations.

For a separate shape diagnostic, measure Gaussian-weighted image moments on the actual source stamps. Require finite components and positive flux and trace, bound magnitudes at unity, and assign the same averaged shape to positions common to both catalogues. The change in the blind mean second component was +0.001009 [0.000062, 0.001956] by CCD. Grouping by six exposures instead gave [−0.001660, +0.003678]. Excluding the streaked exposure gave +0.000016. On unambiguous Y6 extended matches the changes were +0.000146 and +0.000083 for the blind and projected branches. Both intervals included zero. The raw image test measures the actual sample mix, including image artifacts. Known-input tests probe selection by intrinsic orientation.

All four changed candidate positions were in both initial catalogues. In the blind replay one crossed the S/N gate from 100.47 to 98.90. Three changed at the neighbour-mask overlap test. Switching only the detection width reproduced the changes at all four positions. All four had usable noise stamps. CCD 21 in `c4d_141116_073945` was already below the minimum of 16 accepted PSF stars.

| Random stream | Blind fit | Projected fit |
| --- | ---: | ---: |
| Position-matched 163891 | 3,594 → 3,592 | 3,505 → 3,502 |
| Position-matched 3591239 | 3,595 → 3,595 | 3,503 → 3,502 |
| Position-matched 63804127 | 3,601 → 3,600 | 3,512 → 3,511 |
| Same initial seed 53460231 | 3,588 → 3,580 | 3,511 → 3,483 |
| Normal production seeds, one pair | 3,616 → 3,601 | 3,468 → 3,508 |

Matching the random draws by target position is a private diagnostic. The production executable consumes a stream per rank. When one object changes, subsequent blanks and repaired pixels can change even at a fixed starting seed. The native run is one realization. The three matched runs show the direct effect of the switch. No seed override is needed for normal use.

Across the position-matched fits there were nine distinct positions that joined at least once. None had a clean Y6 extended label. Their maximum raw-image weighted ellipticity was 0.084. The union of fitted Y6 extended labels had the same ten positions with either detector across all five pairs, seven with Gaia associations. Their radii were 0.985–1.020 times the median of same-chip fitted Gaia matches without an extended label. This comparison uses a three-pixel Gaussian, four centroid updates, and the central 25 × 25 pixels after subtracting annular sky on raw 41 × 41 cutouts. The radius is the square root of the moment trace. A compact source can look stellar under this test.

On `CORR-0001300-001` both settings yielded 2,258 detections, 1,952 sources, 161 candidates and 93 fitted stars at the same initial seed. Three position-matched trials yielded 94, 93 and 95 fitted stars with identical fit tables within each pair.

The synthetic comparison above used seeds 43–52 and position-matched draws. In each branch the 80 populated CCDs supplied 10,765 → 10,827 candidates, including 3,978 → 4,015 known extended inputs. All 6,349 → 6,373 Type 4 fit entries matched injected points. The ten blank controls remained invalid. These simulated extensions are mostly large enough to distinguish readily.

On a separate set of 32 simulated CCDs, add known Gaussian extensions convolved with the point profile. The round classes had median weighted radius excesses of 1.25% and 3.85%. They contributed 405 → 408 and 329 → 326 Type 4 entries out of 480 inputs per class and branch. Overall, nine entered and nine left this compact sample. Both elongated classes with median radius excesses of 7.36% and 16.11% had 0 → 0 admissions out of 480 each. The fitted points changed from 2,554 to 2,578 and 2,577 for blind and projected inputs. Tiny round extensions can still enter the fit.

### Sensitivity to PSF grouping

One mixed synthetic exposure used four CCDs from each of the two profile families. Reuse the same Stage 4 data across groupings within each setting. Both catalogue modes yielded the counts below. The 1,066 → 1,073 candidates contained 399 → 402 known extended inputs.

| Grouping | All fits | Round compact | Mildly elongated | More elongated |
| --- | ---: | ---: | ---: | ---: |
| 1 | 665 → 668 | 94 → 96 | 0 → 0 | 0 → 0 |
| 2 | 702 → 748 | 104 → 106 | 0 → 7 | 0 → 0 |
| 3 | 688 → 707 | 96 → 97 | 29 → 33 | 0 → 12 |
| 4 | 696 → 701 | 96 → 98 | 0 → 0 | 0 → 0 |

The twelve more elongated additions in Type 3 came from CCD 6. Its 128 candidate positions were identical. Aligning cubes by position and exchanging just the seven other CCDs was sufficient to reproduce the change. The shared minimum-distance threshold rose from 0.0062872 to 0.00733697. In isolated diagnostic builds, holding it at the lower value admitted zero of these twelve with either input, and holding it at the higher value admitted all twelve with either input. Type 4 admitted zero in all eight mixed-input checks. This is one stress case. No PSF threshold or production random stream was changed.

For comparison, the same four groupings were evaluated at one matched seed (163891) on the 42 survey CCDs. Each grouping read identical copies of the candidate lists, images and powers for a given detection setting. All input hashes were verified. No new fit position had a clean Y6 extended label or a raw weighted image ellipticity greater than 0.15. Type 2 gained two valid CCDs in blind mode, both in the streaked exposure. This small real-data test did not reproduce the simulated contamination.

| Grouping | Blind fits | Projected fits | Valid chips, blind | Valid chips, projected |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1,813 → 1,812 | 1,988 → 1,987 | 35 → 35 | 35 → 35 |
| 2 | 2,588 → 2,643 | 2,428 → 2,426 | 39 → 41 | 41 → 41 |
| 3 | 1,886 → 1,886 | 1,858 → 1,857 | 41 → 41 | 41 → 41 |
| 4 | 3,594 → 3,592 | 3,505 → 3,502 | 41 → 41 | 41 → 41 |

### Cost

The paired survey measurement ran Stages 3–5 together (`process_stage=385`) with one MPI rank and one CPU core per task. Across four controlled seed pairs per exposure CPU time rose 4.15% in blind mode and 1.38% in projected mode. The combined difference was +2.23% CPU and +2.59% wall time. These timings include FITS traffic and exclude upstream stages, scheduling and diagnostics. Costs depend on the density of detected islands and the cost of the configured noise branch.

## Stage 3 projected sigma shrinkage

`ProjectedSigmaTau` is a separate [projection-check setting](CPP_PIPELINE_PARAMETERS.md#stamps-and-detection-lensingconfig). To try a 1% scale, set `ext_cat = 1`, `detection_sigma_type = 2` and `projected_sigma_tau = 0.01` under `[lensing]`. `NstampType` must be 2 or 3. A scale of zero keeps the **full** local correction. Choosing `detection_sigma_type = 1` uses the plane.

Run `make -j2 main-science-test` from `cpp_Standard` using the build settings in [Reproduction](#reproduction). The regressions cover the compiled default and INI overrides, both signs of the local correction, a projected core and its connected pixels, neighbor overlap, the aperture supplement, flux normalization and the local blank amplitude. They also plant two marginal targets on different amplifiers. With Type 2 or 3 the projected catalogue should exchange the two targets. Type 1 keeps the original nearest-core decision.

### Catalogue and branch checks

The reference build includes the local detection option and all working-tree changes immediately before `ProjectedSigmaTau` was added. On a simulated CCD, the test crossed `NstampType` 1–3 with both values of `ccd_split`, `ext_cat`, `deblending`, `DetectionSigmaType` and `ext_psf`. With a common initial seed, the omitted key and explicit zero each reproduced all 960 Stage 1–3 products in 96 configurations. At 1%, all 792 products in the 80 inactive configurations matched. Only the 16 projected local checks with stamp types 2 or 3 changed results. The blind detections and candidate lists stayed fixed. In another 32 configurations with `NstampType=2`, a 1% compiled default and an explicit INI zero reproduced the respective INI 1% and zero controls (640 products).

The real-image test uses six DES r-band exposures with seven CCDs each. Each exposure has identical Stage 1 pixels, external input rows, WCS, masks and input order across the projection comparisons. A test build fixes the initial rank seed at 53460231 for paired runs. Production seeding is unchanged. The main comparison uses `NstampType=2`, `ccd_split=2`, `deblending=1`, `ext_psf=0` and grouping 4.

| Stage 3 to 5 comparison | Sources before → after | Stage 3 candidates | Fitted stars before → after | Product files changed |
| --- | ---: | ---: | ---: | ---: |
| Projected, local sigma, key omitted | 32,750 → 32,750 | 4,670 | 3,483 → 3,483 | 0 of 575 |
| Projected, local sigma, explicit zero | 32,750 → 32,750 | 4,670 | 3,483 → 3,483 | 0 of 575 |
| Blind, local sigma, 1% scale | 32,616 → 32,616 | 4,852 | 3,580 → 3,580 | 0 of 533 |
| Projected, plane sigma, 1% scale | 32,747 → 32,747 | 4,670 | 3,511 → 3,511 | 0 of 575 |
| Projected, local sigma, 1% scale | 32,750 → 32,746 | 4,670 | 3,483 → 3,500 | 325 of 575 |

All comparisons hash the complete FITS files and normalize only the temporary directory prefix in text products. The 1% projected check added 10 external IDs and lost 14. The 32,736 retained IDs had identical coordinates, sigma, peak S/N and individual photometry FITS extensions. The growth and mask changes affected 73 rows of auxiliary measurements. The 24 membership changes first differed at the core threshold (13), neighbor mask (8) or association and aperture check (3). Membership differed from the plane selection on 9 IDs, down from 31 with the full correction. Agreement with the plane alone does not establish unbiased shear selection.

**Random draws.** Stage 3 processes external targets before drawing the direct PSF candidates' background stamps. A changed mask or a new or lost source can change how many Gaussian draws are consumed. The same starting seed therefore leaves 13,933 source and 14,148 noise stamps different among the 32,736 common IDs. All 4,670 candidate positions and S/N values stayed fixed, but 32 fitted stars left and 49 entered. The same 41 CCDs had valid PSF fits. A diagnostic build restarted the random stream at each target in both runs. In that comparison only 115 common source stamps changed. The common noise stamps, candidate pixels and 3,517 fitted stars were identical at both settings. This diagnostic changes the initial draw sequence and is separate from the production executable.

### Downstream PSF selection

Replaying Stage 5 with the same Stage 4 products and switching only `projected_sigma_tau` reproduced all 687 output files in 30 exposure and model pairs. The table below instead reruns the upstream extraction at both settings with the usual sequential draws and a common starting seed. The fit counts include only CCDs with valid models. Changes in those CCDs can move many stars at once.

| `PsfGroupingType` | `psf_type` | Fitted stars, zero → 1% | Lost | Gained | Valid CCDs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 2,150 → 1,980 | 269 | 99 | 35 → 35 |
| 2 | 1 | 2,661 → 3,090 | 103 | 532 | 39 → 41 |
| 3 | 1 | 1,798 → 1,847 | 25 | 74 | 39 → 41 |
| 4 | 1 | 3,483 → 3,500 | 32 | 49 | 41 → 41 |
| 4 | 2 | 3,483 → 3,500 | 32 | 49 | 41 → 41 |

With `PsfGroupingType=4` and the same 1% setting, changing the initial seed alone removed 53 fitted stars and added 63. These membership changes do not establish an improvement in PSF quality or purity.

### Rotation check

On the DES background of CCD 29, 133 positions received one blank, one round and four rotated elliptical profiles each. The C++ check retained 475, 480 and 483 targets at zero, 1% and 2%. No blank passed. All 2,394 decisions agreed with the independent threshold calculation. The numbers of positions accepting only some of the four orientations were 39, 38 and 36. Some orientations of a marginal source can still fail at 1%. One detector cannot calibrate the survey selection response.

### Runtime with projection shrinkage

Six single-core tasks each ran `process_stage=385` three times per setting, rotating the order within the same allocation. Each pass checked 30 catalogue files after stopping the timer. The 54 passes reproduced all 1,620 reference hashes. The elapsed totals include I/O and downstream fitting.

| Setting | Runs | Elapsed sum (s) | CPU sum (s) |
| --- | ---: | ---: | ---: |
| Before the change | 18 | 458.80 | 407.60 |
| Explicit zero | 18 | 457.58 | 406.65 |
| 1% scale | 18 | 462.04 | 409.98 |

Enabling the 1% scale increased aggregate elapsed time by 0.98% and CPU time by 0.82% relative to explicit zero. Per-exposure elapsed changes ranged from −0.88% to +3.12%. These measurements include differences in the selected objects and do not isolate the cost of the threshold calculation.
