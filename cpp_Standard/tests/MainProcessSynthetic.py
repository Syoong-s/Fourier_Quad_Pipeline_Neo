"""Opt-in end-to-end benchmark for the default main process, without survey data."""

import argparse
import csv
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import convolve1d
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parents[1]
NX, NY = 2048, 2000


# ==========================================
# Function: Make one science image, its DQ map and exact noise and sky fields
# Method: Use two amplifiers, isolated and blended Moffat profiles, optional
#         correlated noise, coherent defects, missing data and blank controls.
# ==========================================
def make_input(directory, seed, chip, local_noise=False):
    rng = np.random.default_rng(1234 * seed + chip)
    y, x = np.ogrid[:NY, :NX]
    u, v = (x % 1024) / 511.5 - 1, y / 999.5 - 1
    sky = np.full((NY, NX), 160.) + 12 * (x >= 1024)
    variance = np.full_like(sky, 64.)
    if chip not in (1, 9):
        sky += 8 * (u + .8*v + u*v) + 12*v**2 + 4*u**2 - 2.5*u*v**3
        variance *= 1 + .18*u - .26*v
    if chip in (4, 6):
        sky += 63*v + 40*u**2 - 13*v*u**2 + 5*v**3
        variance = 64 * (1 + .04*u + .55*v)
    sigma = np.sqrt(variance)
    if local_noise:
        if chip in (2, 3, 6, 7):
            wx, wy = (125., 125.) if chip == 7 else (670., 580.)
            amplitude = .03 if chip == 6 else .12
            sigma *= 1. + amplitude * np.sin(2*np.pi*x/wx) * np.cos(2*np.pi*y/wy)
        elif chip == 4:
            sigma *= np.where((x % 450 < 225) != (y % 560 < 280), .9, 1.1)
        elif chip == 5:
            sigma *= 1. + .16 * np.exp(-((x % 450 - 225)**2 + (y % 400 - 200)**2) / 20000.)
        elif chip == 8:
            sigma *= np.where((x > 210) & (x < 565) & (y > 350) & (y < 717), 1.17, 1.)
    noise = rng.standard_normal(sky.shape)
    if chip in (3, 7):
        kernel = np.array([.085, 1., .085])
        kernel /= np.linalg.norm(kernel)
        for axis in (0, 1):
            noise = convolve1d(noise, kernel, axis=axis, mode="wrap")
    image = sky + sigma * noise
    yy, xx = np.mgrid[-20:21, -20:21]
    truth = []
    for j in range(0 if chip == 9 else 570):
        cx, cy = rng.integers(56, NX - 55), rng.integers(56, NY - 55)
        sx, sy = rng.uniform(-.5, .5, size=2)
        a = 1.64 * (1 + .03*u[0, cx] + .035*v[cy, 0])
        b = a * (.955 + .02*v[cy, 0])
        theta = .45 + .25*u[0, cx]
        extended = 95 <= j < 155
        if extended:
            theta = rng.uniform(0, np.pi)
            a, b = (3.2, 1.78) if j < 130 else (2.32, 2.07)
        peak = rng.uniform(54, 175) if j < 155 else rng.choice([3.3, 4., 5., 6., 8., 10., 15., 25.])
        if j >= 155 and j % 2 == 0:
            extended = True
            theta = 0. if j % 4 else np.pi / 2
            a, b = 2.42, 1.53
        dx = np.cos(theta)*(xx-sx) + np.sin(theta)*(yy-sy)
        dy = np.cos(theta)*(yy-sy) - np.sin(theta)*(xx-sx)
        radius2 = (dx/a)**2 + (dy/b)**2
        image[cy-20:cy+21, cx-20:cx+21] += sigma[cy, cx]*peak*(1 + radius2/6.5)**-3.25
        truth.append([cx + 1 + sx, cy + 1 + sy, extended, abs(a*a - b*b)/(a*a + b*b)])
    dq = np.zeros_like(sky, dtype=np.uint8)
    if chip not in (1, 9):
        dq[:, 483:485] = 1
        dq[600:720, 1300:1340] = 1
        dq[102:108, 990:1510] = 1
        image[dq > 0] = 10000
        image[300:900, 1877] += sigma[300:900, 1877]*2.4
        image[1640, 200:770] -= sigma[1640, 200:770]*2.1
        image[1793, 1245] = 95000
        if chip == 5:
            dq[560:1010, 310:640] = 1
            image[560:1010, 310:640] = -1000
        if chip == 8:
            image[1117, 642] = np.nan
            image[208, 1965] = np.inf
    header = fits.Header(dict(CCDNUM=chip, CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
                              CRPIX1=1024. + (chip-4)*2048, CRPIX2=1000.,
                              CRVAL1=31., CRVAL2=-1.5, CD1_1=-7.2e-5, CD1_2=0.,
                              CD2_1=0., CD2_2=7.2e-5))
    fits.writeto(directory / f"sim_{chip}.fits", image.astype("f4"), header)
    fits.writeto(directory / f"dq_{chip}.fits", dq, header)
    np.savez(directory / f"truth_{chip}.npz", objects=np.asarray(truth).reshape(-1, 4),
             sky=sky.astype("f4"), sigma=sigma.astype("f4"))


# ==========================================
# Function: Project the injected positions into the default external tile scheme
# Method: Evaluate the input TAN WCS at the subpixel centres. All sources
#         have the same redshift so isolated objects survive deblending.
# ==========================================
def make_external_targets(directory):
    tiles = directory / "targets"
    tiles.mkdir()
    sky = []
    for chip in range(1, 9):
        with np.load(directory / f"truth_{chip}.npz") as data:
            wcs = WCS(fits.getheader(directory / f"sim_{chip}.fits"))
            sky.append(wcs.all_pix2world(data["objects"][:, :2], 1))
    points = np.concatenate(sky)
    assert np.all(np.floor(points[:, 1]) == -2)
    for ra in np.unique(np.floor(points[:, 0]).astype(int)):
        rows = points[np.floor(points[:, 0]) == ra]
        file = tiles / f"extern_RA_{ra:03d}_{ra+1:03d}_Dec_m02_m01.dat"
        np.savetxt(file, np.column_stack((rows, np.full(len(rows), .3))),
                   fmt="%.15g", header="ra dec zp", comments="")


# ==========================================
# Function: Start the production executable on an isolated exposure
# Method: Use a fresh output tree per setting, the same input pixels and
#         optional projected positions. Bypass external astrometric catalogues.
# ==========================================
def run_pipeline(program, directory, name, detection_sigma_type=None, external=False):
    out = directory / name
    out.mkdir()
    layout = (ROOT / "config/pathconfig.hpp").read_text().split("namespace OutputLayout {")[-1]
    for path in re.findall(r'"([\w/]+)"', layout):
        (out / path / "sim").mkdir(parents=True, exist_ok=True)
    images = []
    for chip in range(1, 10):
        science = out / "science/sim" / f"sim_{chip}.fits"
        science.symlink_to(directory / science.name)
        (out / "dqmask/sim" / science.name).symlink_to(directory / f"dq_{chip}.fits")
        images.append(str(science))
    (out / "run.list").write_text("\n".join(images) + "\n")
    (out / "expo.list").write_text(f"{out}/run.list {len(images)}\n")
    ini = out / "run.ini"
    ini.write_text(f"""[process]
expo_list = {out}/expo.list
run_process_init = false
run_process_main = true
run_process_rearr = false
run_process_fd = false
[lensing]
ext_cat = {int(external)}
ext_psf = 0
include_mask = 2
astrometry_trivial = 1
chipnx = {NX}
chipny = {NY}
process_stage = 2310
psf_type = 1
psf_ms = 0
""")
    if detection_sigma_type is not None:
        with ini.open("a") as config:
            config.write(f"detection_sigma_type = {detection_sigma_type}\n")
    if external:
        with ini.open("a") as config:
            config.write(f"""[extcat]
output_directory = {directory / 'targets'}
total_columns = 3
ra_column = 1
dec_column = 2
zp_column = 3
mag_g_column = 0
mag_r_column = 0
mag_i_column = 0
mag_z_column = 0
mag_y_column = 0
""")
    subprocess.run([program, "--config", ini], cwd=out, stdout=sys.stderr, check=True,
                   env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    return out / "stamps"


# ==========================================
# Function: Track known extended and elongated objects through both PSF cuts
# Method: Associate the nearest input within three pixels. The ellipticity
#         threshold labels injected profiles and never enters selection.
# ==========================================
def classify(truth, positions):
    if not len(positions) or not len(truth):
        return 0, 0, 0
    distance, index = cKDTree(truth[:, :2]).query(positions)
    matched = truth[index[distance < 3]]
    return len(matched), int(matched[:, 2].sum()), int(np.sum(matched[:, 3] > .4))


# ==========================================
# Function: Compare saved models to known fields independently of the C++ reader
# Method: Rebuild the polynomial and optional profiles, then score rms errors
#         on every DQ-valid pixel and classify fitted stars by nearest truth.
# ==========================================
def measure(root, chip, selected):
    norm, header = fits.getdata(root / f"Norm/sim/sim_{chip}_norm.fits", header=True)
    if norm[0, 0] > 0:
        return dict(valid=0)
    base = root.parents[1]
    dq = fits.getdata(base / f"dq_{chip}.fits")
    with np.load(base / f"truth_{chip}.npz") as data:
        sky, sigma, truth = data["sky"], data["sigma"], data["objects"]
    width = NX // 2
    y, x = np.ogrid[:NY, :width]
    model, std = np.empty_like(sky), np.empty_like(sigma)
    for amp in range(2):
        start = amp * width
        col = slice(start, start + width)
        coeff = np.array(header[f"BG{amp+1}CO"].split(), float).reshape(4, 3).T
        model[:, col] = np.polynomial.polynomial.polyval2d(
            *np.broadcast_arrays(2*x/(width-1)-1, 2*y/(NY-1)-1), coeff)
        if "FQSKYBIN" in header:
            step = header["FQSKYBIN"]
            nc, nr = max(1, width//step), max(1, NY//step)
            profile = np.array(header["FQSKY"].split(), float).reshape(2, nc+nr)[amp]
            model[:, col] += np.interp((x+.5)*nc/width-.5, np.arange(nc), profile[:nc])
            model[:, col] += np.interp((y+.5)*nr/NY-.5, np.arange(nr), profile[nc:])
        a, b, c = map(float, header[f"SIG{amp+1}CO"].split())
        std[:, col] = np.sqrt((a + b*(x+start+1) + c*(y+1))/2)
    sky_error = ((model-sky)/sigma)[dq == 0]
    noise_error = (std/sigma-1)[dq == 0]
    masked = norm < -900
    stripes = np.r_[masked[300:900, 1877], masked[1640, 200:770]]
    matched, extended, elongated = classify(truth, selected)
    files = ("cat_Orig/sim/sim_{}.cat", "dat_SrcInfo/sim/sim_{}_source_info.dat",
             "dat_StarCanInfo/sim/sim_{}_star_can_info.dat")
    detected, sources, candidates = [len((root / f.format(chip)).read_text().splitlines()) - 1
                                     for f in files]
    positions = np.loadtxt(root / files[2].format(chip), skiprows=1, usecols=(1, 2),
                           ndmin=2) if candidates else []
    _, candidate_extended, candidate_elongated = classify(truth, positions)
    return dict(valid=1, sky_rms_sigma=np.sqrt(np.mean(sky_error**2)),
                sigma_fractional_rms=np.sqrt(np.mean(noise_error**2)),
                dq_leaks=int(np.sum((dq != 0) & ~masked)),
                stripe_recovery=stripes.mean() if chip not in (1, 9) else None,
                detected=detected, sources=sources, candidates=candidates,
                candidate_extended=candidate_extended, candidate_elongated=candidate_elongated,
                fitted=len(selected), point=matched-extended, extended=extended,
                elongated=elongated, unidentified=len(selected)-matched)


# ==========================================
# Function: Validate Type 2 blank amplitudes against the injected noise
# Method: Compare each emitted real-space stamp's measured standard deviation
#         to the root mean injected variance around the catalogue position.
#         Keep the plane error and the delivered stamp error separate.
# ==========================================
def measure_blanks(root, chip, count):
    if not count:
        return {}
    with np.load(root.parents[1] / f"truth_{chip}.npz") as data:
        variance = np.square(data["sigma"], dtype=np.float64)
    table = root / f"dat_SrcInfo/sim/sim_{chip}_source_info.dat"
    xy = np.loadtxt(table, skiprows=1, usecols=(1, 2), ndmin=2)
    cube = fits.getdata(root / f"fits_Noise/sim/sim_{chip}_noise.fits")
    if len(xy) != count or cube.size != count * 64**2 or not np.isfinite(cube).all():
        raise ValueError("invalid 64-pixel Type 2 blank cube")
    x, y = np.floor(xy + .5).astype(int).T - 1
    bounds = (x >= 32) & (y >= 32) & (x <= NX-32) & (y <= NY-32)
    if not np.all(bounds):
        raise ValueError("blank reference position outside the CCD")
    integral = np.pad(variance.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    expected = (integral[y+32, x+32] - integral[y+32, x-32]
                - integral[y-32, x+32] + integral[y-32, x-32]) / 64**2
    measured = np.var(cube.reshape(count, -1), axis=1, dtype=np.float64)
    ratio = measured / expected
    error = np.abs(np.sqrt(ratio) - 1.)
    return dict(blank_abs_median=np.median(error), blank_abs_p95=np.quantile(error, .95),
                blank_variance_bias=ratio.mean() - 1.)


# ==========================================
# Function: Report per-CCD results for two builds or two detection settings
# Method: Generate each seed once and keep all products in a private temporary
#         directory. Write CSV to standard output and pipeline logs to stderr.
# ==========================================
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program", type=Path, default=ROOT / "Fourier_Quad_Pipe")
    comparison = parser.add_mutually_exclusive_group()
    comparison.add_argument("--baseline", type=Path)
    comparison.add_argument("--compare-detection-sigma", action="store_true",
                            help="run the same binary with detection_sigma_type = 1 and 2")
    parser.add_argument("--external-targets", action="store_true",
                        help="use ext_cat = 1 and the injected input positions")
    parser.add_argument("--seeds", type=int, nargs="+", default=[43])
    parser.add_argument("--local-noise", action="store_true",
                        help="inject sub-amplifier variations and score 64-pixel Type 2 blanks")
    args = parser.parse_args()
    cases = (("baseline", args.baseline, None), ("current", args.program, None))
    if args.compare_detection_sigma:
        cases = (("plane", args.program, 1), ("local", args.program, 2))
    writer = csv.DictWriter(sys.stdout, lineterminator="\n", fieldnames=[
        "seed", "build", "ccd", "valid", "sky_rms_sigma", "sigma_fractional_rms", "dq_leaks",
        "stripe_recovery", "detected", "sources", "candidates", "candidate_extended",
        "candidate_elongated", "fitted", "point", "extended", "elongated",
        "unidentified"] + (["blank_abs_median", "blank_abs_p95", "blank_variance_bias"]
                              if args.local_noise else []))
    writer.writeheader()
    for seed in args.seeds:
        with tempfile.TemporaryDirectory(prefix="fq-sky-") as tmp:
            directory = Path(tmp).resolve()
            for chip in range(1, 10):
                make_input(directory, seed, chip, args.local_noise)
            if args.external_targets:
                make_external_targets(directory)
            for name, program, detection in cases:
                if program is None:
                    continue
                root = run_pipeline(program.resolve(strict=True), directory, name, detection,
                                    args.external_targets)
                selected = {}
                for line in next((root / "dat_StarComp").glob("*.dat")).read_text().splitlines():
                    values = line.split()
                    if len(values) == 3:
                        chip = int(values[0])
                        selected[chip] = []
                    elif values:
                        selected[chip].append([float(x) for x in values[:2]])
                for chip in range(1, 10):
                    row = measure(root, chip, selected.get(chip, []))
                    if args.local_noise and row["valid"]:
                        row.update(measure_blanks(root, chip, row["sources"]))
                    writer.writerow(dict(seed=seed, build=name, ccd=chip, **row))


if __name__ == "__main__":
    main()
