"""Measure CCDs in order from Stage 3 photometry stamps and Stage 5 real-space PSFs."""
import argparse
from pathlib import Path
import os

# Each Python process is a worker of an already parallel MPI job.
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from astropy.io import fits

from detector import CalibrationUnavailable, detector_gain
from empirical import EmpiricalPSF, MASK_THRESHOLD, UnavailablePSF, measure_stamp

PLANE_COV_KEYS = ("BGCAA", "BGCAB", "BGCAC", "BGCBB", "BGCBC", "BGCCC")


# Stage 3 and Stage 6 publish x, y and sky RMS in the same three columns.
def source_rows(path):
    with path.open() as source:
        next(source)
        return [tuple(map(float, line.split()[1:4])) for line in source]


# Convert the upper triangle of the fitted sky plane into its symmetric covariance.
def plane_covariance(header):
    aa, ab, ac, bb, bc, cc = [header[k] for k in PLANE_COV_KEYS]
    return np.array([[aa, ab, ac], [ab, bb, bc], [ac, bc, cc]], dtype=float)


# Project each stamp in source_info order and send its flag, local flux unit and moments.
def compress(stamps, source_info, psf, output, mask_radius=1):
    if mask_radius not in (1, 2):
        raise ValueError("POFK mask radius must be 1 or 2")
    rows = source_rows(source_info)
    packets = np.full((len(rows), 29), np.nan)
    packets[:, 0] = 0
    with fits.open(stamps, memmap=True) as images:
        primary = images[0].header
        status = "empty" if not rows else "ok"
        calibrated = False
        if rows:
            try:
                field = EmpiricalPSF.read(psf)
                zp = float(primary.get("PFKZP", np.nan))
                if not 15 < zp < 40:
                    raise CalibrationUnavailable("Stage 3 has no calibrated integrated zeropoint")
                scale = 10.0 ** (0.4 * (22.5 - zp))
                gain = detector_gain(primary, field.nx)
                calibrated = True
            except (CalibrationUnavailable, UnavailablePSF) as exc:
                status = str(exc)
                packets[:, 0] = 32
        reported_failure = False
        for index, (x, y, rms) in enumerate(rows):
            hdu = images[index + 1]
            head = hdu.header
            flags = int(packets[index, 0])
            # Stage 6's failed rows also have a negative RMS.
            if not head["PFKVALID"] or not np.isfinite(rms) or rms <= 0:
                packets[index, 0] = flags | 4
                continue
            masked = hdu.data < MASK_THRESHOLD
            if np.any(masked):
                flags |= 8
            # Local gaps are repaired iteratively. Only an entirely masked
            # stamp has no observation from which a repair can start.
            if np.all(masked):
                packets[index, 0] = flags | 4
                continue
            packets[index, 0] = flags
            if not calibrated:
                continue
            left = int(np.floor(x + 0.5)) - 1 - 32
            try:
                if not field.in_support(x, y):
                    flags |= 16
                weights = field.kernels(x, y)
                moments, cov = measure_stamp(hdu.data, weights, rms, gain[left:left + 64],
                                             plane_covariance(head), scale, mask_radius)
                packets[index, 1] = scale * rms
                packets[index, 2:8] = moments
                packets[index, 8:] = cov[np.tril_indices(6)]
            except (ValueError, ArithmeticError, RuntimeError) as exc:
                flags |= 64
                if not reported_failure:
                    reported_failure = True
                    print(f"POFK row {index+1} failed: {exc}", flush=True)
            packets[index, 0] = flags
        with output.open("w") as handle:
            print(f"# status={status}", file=handle)
            print("# normalization=10^(0.4*(22.5-PFKZP))*source_info.sigma per target", file=handle)
            np.savetxt(handle, packets, fmt=["%d"] + ["%.17g"] * 28)


# ==========================================
# Function: Measure a batch of independent CCD products.
# Method: Reuse imports only. Each call opens and closes its own FITS files.
# ==========================================
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("stamps", "source-info", "psf", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--mask-radius", type=int, choices=(1, 2), default=1,
                        help="iterative mask neighborhood radius: 1=3x3, 2=5x5 (default: 1)")
    parser.add_argument("--next-chip", nargs=4, type=Path, action="append", default=[],
                        metavar=("STAMPS", "SOURCE_INFO", "PSF", "OUTPUT"),
                        help="another CCD with the same mask radius")
    args = parser.parse_args()
    for chip in [(args.stamps, args.source_info, args.psf, args.output), *args.next_chip]:
        try:
            compress(*chip, args.mask_radius)
        except Exception as exc:
            raise RuntimeError(f"POFK measurement failed for {chip[0]}") from exc


if __name__ == "__main__":
    main()
