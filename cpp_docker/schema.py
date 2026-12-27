"""INI key catalogue; shared by template generation and configuration checks."""
from collections import OrderedDict

# kind: path, relative_path, bool, int, positive, nonnegative, float, nonnegative_float,
#       text, tokens, datasets, columns, or a | separated set of strings.
COMMON = OrderedDict([
    ('process', OrderedDict([
        ('run_process_astrocat', ('bool', 'Repartition raw Gaia catalogs into one-degree tiles.')),
        ('run_process_extcat', ('bool', 'Repartition raw external source catalogs.')),
        ('run_process_init', ('bool', 'Extract Science/DQ archives and publish datasets and exposure lists.')),
        ('run_process_main', ('bool', 'Run the numerical measurement phase.')),
        ('run_process_rearr', ('bool', 'Spatially rearrange the main-phase catalogs.')),
        ('run_process_fd', ('bool', 'Run scientific field-distortion measurement; not a container diagnostic.')),
        ('expo_list', ('path', 'Existing exposure-list file for downstream-only runs; empty derives from output_root.')),
        ('rearr_output_directory', ('relative_path', 'Rearranged catalog directory; relative to rearr_output_base_directory or the dataset root.')),
        ('rearr_output_base_directory', ('path', 'Rearranged output base; empty uses the dataset root.')),
        ('rearranged_expo_list_filename', ('relative_path', 'Rearranged exposure-list filename, not a directory.')),
        ('rearranged_expo_list_directory', ('path', 'Rearranged list directory; empty uses the input-list parent.')),
        ('fd_expo_list', ('path', 'FD exposure-list file; empty uses the rearranged list.')),
        ('fd_output_directory', ('relative_path', 'FD output directory name or absolute directory.')),
        ('fd_output_base_directory', ('path', 'FD output base; empty uses the dataset root.')),
    ])),
    ('astrocat', OrderedDict([
        ('input_directory', ('path', 'Flat directory of raw Gaia catalogs beginning with RA/Dec columns.')),
        ('output_directory', ('path', 'Published Gaia tiles; usually share one mount with lensing.astrometry_cat.')),
        ('add_header', ('bool', 'true: input starts with data; false: skip exactly one input header line.')),
        ('existing_policy', ('fail|overwrite', 'Existing Gaia tile policy.')),
    ])),
    ('extcat', OrderedDict([
        ('input_directory', ('path', 'Raw external source-catalog directory.')),
        ('output_directory', ('path', 'Published external source-catalog tiles.')),
        ('filename_tokens', ('tokens', 'Comma-separated basename tokens (OR); empty selects all files.')),
        ('recursive', ('bool', 'Search raw catalog subdirectories recursively.')),
        ('delimiter', ('auto|whitespace|comma|tab', 'Input column delimiter.')),
        ('header_mode', ('auto|present|absent', 'Input header handling.')),
        ('malformed_policy', ('fail|skip', 'Malformed-row policy.')),
        ('existing_policy', ('fail|overwrite', 'Existing external tile policy.')),
        ('chunk_mib', ('positive', 'Nominal byte-range size cap and staged-row buffer flush threshold in MiB.')),
        ('total_columns', ('positive', 'Positive external catalog width for pass-through mode.')),
        ('use_explicit_columns', ('bool', 'Set true to use the ordered input_columns projection.')),
        ('input_columns', ('columns', 'Comma-separated one-based input column indices in output order.')),
        ('use_explicit_coordinate_columns', ('bool', 'Set true to use explicit RA/Dec positions rather than header discovery.')),
        ('ra_column', ('positive', 'One-based RA column in the raw input.')),
        ('dec_column', ('positive', 'One-based Dec column in the raw input.')),
        ('mag_g_column', ('nonnegative', 'One-based g-magnitude column; 0 marks the band absent.')),
        ('mag_r_column', ('nonnegative', 'One-based r-magnitude column; 0 marks the band absent.')),
        ('mag_i_column', ('nonnegative', 'One-based i-magnitude column; 0 marks the band absent.')),
        ('mag_z_column', ('nonnegative', 'One-based z-magnitude column; 0 marks the band absent.')),
        ('mag_y_column', ('nonnegative', 'One-based y-magnitude column; 0 marks the band absent.')),
        ('zp_column', ('positive', 'One-based zp/photo-z column in the raw input; not a magnitude zero point.')),
    ])),
    ('init', OrderedDict([
        ('science_root', ('path', 'Raw Science FITS/FZ archive root.')),
        ('dq_root', ('path', 'Raw DQ FITS/FZ archive root.')),
        ('output_root', ('path', 'Dataset output root; science, dqmask, stamps, result, astrometry and expolists share this mount.')),
        ('decomtype', ('int', 'Science and DQ archives. 1 uses the same archive, 2 uses separate roots (default).')),
        ('init_dq', ('int', 'Extract Science only (0) or include DQ images (1, default).')),
        ('science_ext', ('extension', 'Science FITS extension number or EXTNAME. An empty value disables filtering.')),
        ('dq_ext', ('extension', 'DQ FITS extension number or EXTNAME. Quote numeric names to preserve them.')),
        ('datasets', ('datasets', 'Comma-separated TARGET:EXPRESSION entries; quoted basename substrings support &&, ||, and parentheses.')),
        ('existing', ('fail|resume|overwrite', 'Existing dataset policy.')),
        ('f77_max_path', ('nonnegative', 'A positive length limit also disallows whitespace in generated paths. Zero disables both F77 restrictions.')),
    ])),
])
LENSING_COMMON = OrderedDict([
    ('process_stage', ('positive', 'Product of enabled stage primes. Stage 8 POFK photometry uses 19. Stage 10 catalog combination (29) requires Stage 9 exposure diagnostics (23). The default shear run uses 340510170. All ten stages use 6469693230.')),
    ('pofk_mask_radius', ('int', 'POFK mask redistribution radius: 1 for 3x3 (default), 2 for 5x5.')),
    ('astrometry_cat', ('path', 'Gaia tile directory read by the main phase.')),
    ('source_cat', ('path', 'Source tiles: aliases extcat.output_directory.')),
    ('ccd_split', ('int', 'CCD partition: 1 for the whole CCD, 2 for amplifier halves.')),
    ('detection_sigma_type', ('int', 'Stage 3 detection in both catalogue modes. 1 uses the fitted plane (default), 2 uses a local sky correction.')),
    ('projected_sigma_tau', ('nonnegative_float', 'Shrink only the projected check for ext_cat=1, detection_sigma_type=2 and NstampType=2 or 3. 0 disables shrinkage (default), 0.01 means 1%.')),
    ('gal_smooth', ('nonnegative', 'Galaxy-stamp smoothing selector; non-negative.')),
    ('star_smooth', ('nonnegative', 'Star-stamp smoothing selector; non-negative.')),
    ('pixel_size', ('float', 'Pixel scale in arcsec/pixel; positive.')),
    ('nmax_chip', ('positive', 'Positive CCD count.')),
    ('chipnx', ('positive', 'Physical CCD width in pixels; positive.')),
    ('chipny', ('positive', 'Physical CCD height in pixels; positive.')),
])
LENSING_ADDITIONAL = OrderedDict([
    ('astrometry_trivial', ('int', '0 fits Gaia matches. 1 uses the input linear WCS with zero PU distortion.')),
    ('astrometry_use_sip', ('int', 'Stage 1 Gaia projection. 0 disables SIP (default), 1 reads valid TAN-SIP coefficients.')),
    ('astrometry_cat_type', ('int', 'Gaia layout: 1 for legacy large tiles, 2 for one-degree tiles.')),
    ('include_flat', ('int', 'Super-flat correction: 0 off, 1 on.')),
    ('include_mask', ('int', 'Mask mode: 0, 1, 2 or 3.')),
    ('flat_path', ('path', 'Directory containing super-flat FITS images.')),
    ('psf_path', ('path', 'External PSF FITS root.')),
    ('ext_cat', ('int', 'External sources: 0 off, 1 on; FD requires 1.')),
    ('ext_psf', ('int', 'PSF input: 0 for exposure stars, 1 for external PSF.')),
    ('deblending', ('int', 'Deblending: 0 off, 1 on.')),
    ('psf_type', ('int', 'PSF model: 1 local polynomial, 2 hybrid.')),
    ('psf_ms', ('int', 'PCA/multi-scale PSF reconstruction: 0 off, 1 on.')),
])

def sections():
    result = OrderedDict((s, OrderedDict(values)) for s, values in COMMON.items())
    result['lensing'] = OrderedDict(LENSING_COMMON)
    result['lensing'].update(LENSING_ADDITIONAL)
    return result


def path_keys():
    return {s + '.' + k: kind for s, values in sections().items()
            for k, (kind, _) in values.items() if kind in ('path', 'relative_path')}


# Always writable when explicitly mapped. Catalog outputs can instead be readonly
# when their preparation stage is not selected; they are also main-stage inputs.
OUTPUT_PATHS = {
    'init.output_root', 'process.rearr_output_directory',
    'process.rearr_output_base_directory', 'process.rearranged_expo_list_directory',
    'process.fd_output_directory', 'process.fd_output_base_directory',
}
FILE_PATHS = {'process.expo_list', 'process.fd_expo_list'}

# An absolute rearranged-list filename is a file path, not a directory.
FILE_PATHS.add('process.rearranged_expo_list_filename')
OUTPUT_PATHS.add('process.rearranged_expo_list_filename')
