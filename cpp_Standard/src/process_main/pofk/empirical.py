"""Read Stage 5's spatial ePSF and compress a Stage 3 photometry stamp."""
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

from response import DETECTOR, solve_empirical_kernels

# Stage 5 stores ten coefficients at each point of the native 55-pixel grid.
_PSF_SIDE = 55
_PSF_COORDINATES = np.arange(_PSF_SIDE) - _PSF_SIDE // 2


class UnavailablePSF(ValueError):
    """Stage 5 explicitly reports insufficient stars or an unusable calibration."""


# ==========================================
# Function: Construct cubic interpolation from empirical grid to detector pixels
# Method: Evaluate the four Keys (a=-0.5) taps, with zero response off the grid.
# ==========================================
def _interpolator(phase):
    distance = np.abs((DETECTOR - phase)[:, None] - _PSF_COORDINATES)
    inner = (1.5*distance - 2.5)*distance**2 + 1.
    outer = ((-.5*distance + 2.5)*distance - 4.)*distance + 2.
    return np.where(distance < 1., inner, np.where(distance < 2., outer, 0.))


# ==========================================
# Function: Evaluate a selected-star, real-space spatial PSF model
# Method: Form the detector-coordinate cubic and sample its pixel-integrated
#         empirical image at the phase of the specified Stage 3 position.
# ==========================================
class EmpiricalPSF:
    def __init__(self, nx, ny, coefficients, support):
        """Use the actual retained star positions to bound spatial interpolation."""
        self.nx, self.ny = nx, ny
        self.coefficients = coefficients
        positions = np.asarray(support, dtype=float)
        self._hull = ConvexHull(positions/[nx, ny]).equations
        self._last_psf = None
        self._last_kernels = None

    @classmethod
    def read(cls, path):
        """Parse the single calibration table, including Stage 5's failure record."""
        with Path(path).open() as handle:
            valid, nstars, nx, ny = map(int, handle.readline().split()[1:])
            if not valid:
                raise UnavailablePSF(f"Stage 5 could not calibrate the real PSF ({nstars} stars)")
            next(handle)  # Human-readable fit status.
            support = [tuple(map(float, next(handle).split()[2:])) for _ in range(nstars)]
            grid = np.loadtxt(handle, dtype=float).reshape(_PSF_SIDE, _PSF_SIDE, 10)
        return cls(nx, ny, grid, support)

    # ==========================================
    # Function: Distinguish interpolation inside the actual calibration-star footprint
    # Method: Test all convex-hull half-spaces in scaled detector coordinates.
    # ==========================================
    def in_support(self, x, y):
        """Include detector positions on a hull edge."""
        offset = self._hull[:, :2] @ [x/self.nx, y/self.ny] + self._hull[:, 2]
        return bool(np.all(offset <= 1e-11))

    def sample(self, x, y):
        """Evaluate the asymmetric native effective PSF at a one-based FITS position."""
        X, Y = 2.*x/self.nx-1., 2.*y/self.ny-1.
        basis = np.array([1., X, Y, X*X, X*Y, Y*Y, X**3, X*X*Y, X*Y*Y, Y**3])
        grid = self.coefficients @ basis
        phase_x, phase_y = x-np.floor(x+.5), y-np.floor(y+.5)
        sx, sy = (_interpolator(phase) for phase in (phase_x, phase_y))
        psf = (sy @ grid) @ sx.T
        total = psf.sum()
        if not np.isfinite(psf).all() or total <= 1e-10*np.abs(psf).sum():
            raise ValueError("Invalid sampled empirical point response")
        return psf/total

    def kernels(self, x, y):
        """Reuse an exact repeated response; every distinct response is solved separately."""
        psf = self.sample(x, y)
        if self._last_psf is None or not np.array_equal(psf, self._last_psf):
            kernels = solve_empirical_kernels(psf)
            self._last_kernels = kernels
            self._last_psf = psf
        return self._last_kernels


# The central stamp occupies pixels 25 through 88 on the one-based sky-fit grid.
SKY_FIT_SIDE = 112
_STAMP_COORDINATES = np.arange(-32, 32) + SKY_FIT_SIDE // 2 + 1
_PLANE_DESIGN = np.column_stack((np.ones(4096), np.tile(_STAMP_COORDINATES, 64),
                                np.repeat(_STAMP_COORDINATES, 64)))
MASK_THRESHOLD = -99999.0


# ==========================================
# Function: Express iterative local means as weights on original valid pixels
# Method: Record simultaneous repair layers, then transport accumulated kernel
#         weights through those dependencies in reverse layer order.
# ==========================================
def redistribute_masked_weights(kernels, masked, mask_radius=1):
    """Use a 3x3 (radius 1) or 5x5 (radius 2) neighborhood for every mask.

    Earlier repair layers may supply later layers. Reversing these local mean
    relations leaves all weights on original observations, so interpolated
    pixels never become independent noise samples. Only an entirely masked
    stamp lacks a starting observation.
    """
    if mask_radius not in (1, 2):
        raise ValueError("POFK mask radius must be 1 or 2")
    if not np.any(masked):
        return kernels
    if np.all(masked):
        raise ValueError("Photometry stamp has no valid pixels")

    rows, columns = np.nonzero(masked)
    known = np.pad(~masked, mask_radius, mode="constant", constant_values=False)
    offsets = [(dy, dx) for dy in range(-mask_radius, mask_radius+1)
               for dx in range(-mask_radius, mask_radius+1) if dy or dx]
    layers = []
    while rows.size:
        neighbors = [(dy, dx, known[rows+dy+mask_radius, columns+dx+mask_radius])
                     for dy, dx in offsets]
        counts = np.sum([usable for _, _, usable in neighbors], axis=0)
        ready = counts > 0
        layer_rows, layer_columns = rows[ready], columns[ready]
        layers.append((layer_rows, layer_columns, counts[ready],
                       [(dy, dx, usable[ready]) for dy, dx, usable in neighbors]))
        # Publish a whole layer at once. Same-round pixels cannot use one
        # another, so the result does not depend on pixel traversal order.
        known[layer_rows+mask_radius, layer_columns+mask_radius] = True
        rows, columns = rows[~ready], columns[~ready]

    # A nonempty original valid set reaches every pixel on the rectangular
    # grid. Work backwards so inner-mask weights pass through repaired pixels
    # before those pixels send their accumulated weights to earlier layers.
    effective = kernels.copy()
    for rows, columns, counts, neighbors in reversed(layers):
        shares = effective[:, rows, columns] / counts
        effective[:, rows, columns] = 0.
        for dy, dx, usable in neighbors:
            # A fixed offset has distinct destinations. Different offsets
            # accumulate all paths back to the same original observation.
            effective[:, rows[usable]+dy, columns[usable]+dx] += shares[:, usable]
    return effective


# ==========================================
# Function: Compress one already flattened target stamp into six fluxes and C
# Method: Redistribute masked weights, then propagate valid-pixel sky and
#         signed shot noise plus the correlated uncertainty of the fitted plane.
# ==========================================
def measure_stamp(stamp, kernels, sky_rms, gain, plane_cov, scale, mask_radius=1):
    """Gain is electrons/ADU; the catalog scale converts ADU to flux units.

    Stage 3 marks masked pixels with -99999.9 ADU. Detect these before any
    gain or unit conversion, and use the same effective weights for flux,
    pixel covariance and the fitted-plane sensitivity. Iteratively repaired
    pixels contribute only through those original valid pixels.
    """
    stamp, kernels, plane_cov = (np.asarray(v, dtype=float) for v in (stamp, kernels, plane_cov))
    gain = np.broadcast_to(np.asarray(gain, dtype=float), (64, 64))
    if not np.isfinite(stamp).all():
        raise ValueError("Non-finite photometry pixels")
    if (not np.isfinite(plane_cov).all()
            or np.linalg.eigvalsh(plane_cov)[0] < -1.e-12*np.linalg.norm(plane_cov)):
        raise ValueError("Invalid background-plane covariance")
    masked = stamp < MASK_THRESHOLD
    weights = redistribute_masked_weights(kernels.reshape(6, 64, 64), masked,
                                         mask_radius).reshape(6, 4096)
    pixels, pixel_gain, plane_design = stamp.ravel(), gain.ravel(), _PLANE_DESIGN
    if np.any(masked):
        valid = ~masked.ravel()
        weights = weights[:, valid]
        pixels, pixel_gain, plane_design = pixels[valid], pixel_gain[valid], plane_design[valid]
    flux = weights @ pixels
    variance = np.maximum(.01*sky_rms**2, sky_rms**2 + pixels/pixel_gain)
    plane_sensitivity = weights @ plane_design
    covariance = (weights*variance) @ weights.T + (plane_sensitivity @ plane_cov) @ plane_sensitivity.T
    return scale*flux, scale**2*(covariance+covariance.T)/2.
