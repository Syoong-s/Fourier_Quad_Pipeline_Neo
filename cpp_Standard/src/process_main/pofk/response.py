"""Six PSF-dependent real-space kernels on the native 64-pixel grid."""
import numpy as np
from scipy.fft import fft, ifft, irfft, irfft2, rfft, rfft2
from scipy.linalg import cho_factor, cho_solve

DETECTOR = np.arange(-32, 32, dtype=float)
SOURCE = np.arange(-64, 64, dtype=float)
RADIUS = np.hypot(SOURCE[:, None], SOURCE[None, :])
CORE = RADIUS <= 3.5
FLAT_RADII = (3.5, 5.5, 8.0, 11.5, 16.0, 22.0)


# ==========================================
# Function: Apply the empirical finite-image PSF and its transpose
# Method: Embed the detector in the larger intrinsic grid and accelerate the
#         linear, zero-boundary real-space convolution with padded FFTs.
# ==========================================
class EmpiricalOperator:
    """H maps 128² intrinsic samples to 64² detector samples. Origin is (64,64)/(32,32)."""

    def __init__(self, psf):
        self.psf = np.asarray(psf, dtype=float)
        self.window = slice(32, 96)
        padded = np.zeros((128, 128))
        padded[self.window, self.window] = self.psf
        self.transfer = rfft2(np.fft.ifftshift(padded))

    def forward(self, source):
        """Convolve on the intrinsic grid and extract the detector window."""
        blurred = irfft2(rfft2(source)*self.transfer, s=(128, 128))
        return blurred[..., self.window, self.window]

    def adjoint(self, detector):
        """Transpose the crop by zero extension and correlate with the same PSF."""
        padded = np.zeros((*detector.shape[:-2], 128, 128))
        padded[..., self.window, self.window] = detector
        return irfft2(rfft2(padded)*self.transfer.conj(), s=(128, 128))


# ==========================================
# Function: Build intrinsic targets with the frozen core weights
# Method: Evaluate the six radial flat-top responses on the centered source grid.
# ==========================================
def _weighted_targets():
    targets = []
    for radius in FLAT_RADII:
        u = np.clip((RADIUS-radius)/5, 0, 1)
        target = 1-u**3*(10+u*(-15+6*u))
        target[CORE] *= 8
        targets.append(target)
    return np.asarray(targets)


WEIGHTED_TARGETS = _weighted_targets()
RIDGE = .0007


# ==========================================
# Function: Convolve a zero-padded detector batch and retain its native window
# Method: Transform only occupied rows, pad the column transform to 128,
#         and invert only the rows that survive the detector crop.
# ==========================================
def _finite_convolution(values, transfer):
    """Apply the same 128-square non-wrapping convolution to 64-square planes."""
    rows = rfft(values, n=128, axis=-1)
    padded = np.empty((len(values), 128, 65), dtype=rows.dtype)
    padded[:, :64] = rows
    padded[:, 64:] = 0
    spectrum = fft(padded, axis=-2, overwrite_x=True)
    spectrum *= transfer
    cropped = ifft(spectrum, axis=-2, overwrite_x=True)[:, :64]
    return irfft(cropped, n=128, axis=-1, overwrite_x=True)[:, :, :64]


# ==========================================
# Function: Fit native measurement kernels to a noncircular empirical PSF
# Method: Solve the seven normal equations with a periodic preconditioner;
#         verify the six constrained solutions using the actual finite operator.
# ==========================================
def solve_empirical_kernels(psf):
    """Fit six weighted targets under a unit point-source response constraint."""
    operator = EmpiricalOperator(psf)
    psf = operator.psf

    gram_spectrum = np.abs(operator.transfer)**2
    full_precision = 1./(RIDGE + gram_spectrum)
    # Each detector pixel samples only positions inside the intrinsic grid.
    # H H^T is therefore a finite, Toeplitz autocorrelation.
    core_y, core_x = np.where(CORE)
    iy = np.arange(64)[None, :, None] - (core_y-64)[:, None, None]
    ix = np.arange(64)[None, None, :] - (core_x-64)[:, None, None]
    in_bounds = (ix >= 0) & (ix < 64) & (iy >= 0) & (iy < 64)
    core = (psf[np.clip(iy, 0, 63), np.clip(ix, 0, 63)] * in_bounds).reshape(len(core_y), -1)

    def normal(weights):
        """Apply H H^T, the extra central weight, and the ridge penalty."""
        flat = weights.reshape(-1, 4096)
        correction = 7.*((flat @ core.T) @ core).reshape(weights.shape)
        return RIDGE*weights + _finite_convolution(weights, gram_spectrum) + correction

    # Include the core penalty in the preconditioner with the Woodbury identity.
    # The truncated inverse is approximate; the final KKT test uses H and H^T.
    pc_core = _finite_convolution(core.reshape(-1, 64, 64), full_precision).reshape(len(core), -1)
    small_factor = cho_factor(core @ pc_core.T + np.eye(len(core))/7.)

    def precondition(residual):
        """Apply the truncated full-plane inverse corrected for the central weight."""
        coefficients = cho_solve(small_factor, pc_core @ residual.reshape(-1, 4096).T)
        correction = (coefficients.T @ pc_core).reshape(residual.shape)
        return _finite_convolution(residual, full_precision) - correction

    # The first solve gives the equality-constraint direction, the others the
    # unconstrained weights. Each right-hand side has its own CG coefficients.
    rhs = np.concatenate((psf[None, ...], operator.forward(WEIGHTED_TARGETS)))
    solution = np.zeros_like(rhs)
    residual = rhs.copy()
    z = precondition(residual)
    direction = z.copy()
    rho = np.sum(residual*z, axis=(-2, -1))
    norm_rhs = np.linalg.norm(rhs, axis=(-2, -1))
    active = np.arange(len(rhs))
    for _ in range(1500):
        product = normal(direction)
        step = rho/np.sum(direction*product, axis=(-2, -1))
        solution[active] += step[:, None, None]*direction
        residual -= step[:, None, None]*product
        keep = np.linalg.norm(residual, axis=(-2, -1)) > 5e-10*norm_rhs[active]
        if not np.all(keep):
            if not np.any(keep):
                break
            active = active[keep]
            direction, residual, rho = direction[keep], residual[keep], rho[keep]
        z = precondition(residual)
        rho_next = np.sum(residual*z, axis=(-2, -1))
        direction = z + (rho_next/rho)[:, None, None]*direction
        rho = rho_next
    else:
        raise ValueError("Empirical kernel normal equations did not converge")
    constrained_direction = solution[0]
    denom = np.vdot(constrained_direction, psf)
    if not np.isfinite(denom) or denom <= 0:
        raise ValueError("Degenerate empirical PSF response")
    kernels = solution[1:]
    multipliers = (1-np.sum(kernels*psf, axis=(-2, -1)))/denom
    kernels += multipliers[:, None, None]*constrained_direction
    intrinsic = operator.adjoint(kernels)
    intrinsic[:, CORE] *= 8
    kkt = RIDGE*kernels + operator.forward(intrinsic)-rhs[1:]-multipliers[:, None, None]*psf
    if (not np.isfinite(kernels).all()
            or np.any(np.linalg.norm(kkt, axis=(-2, -1)) > 2e-8*norm_rhs[1:])
            or np.any(np.abs(np.sum(kernels*psf, axis=(-2, -1))-1) > 1e-9)):
        raise ValueError("Invalid constrained empirical kernel")
    return kernels
