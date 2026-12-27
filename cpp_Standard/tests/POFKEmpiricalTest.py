"""Run with python -B tests/POFKEmpiricalTest.py from cpp_Standard."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.fft import irfft2, rfft2

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/process_main/pofk"))
from empirical import EmpiricalPSF, measure_stamp, redistribute_masked_weights, UnavailablePSF
from response import EmpiricalOperator, _finite_convolution, solve_empirical_kernels


def iterative_interpolation(masked, radius):
    """Independent forward-mean oracle on a small grid, including its linear map."""
    height, width = masked.shape
    original = np.flatnonzero(~masked.ravel())
    interpolation = np.zeros((masked.size, original.size))
    interpolation[original, np.arange(original.size)] = 1.
    known = ~masked.copy()
    while not known.all():
        layer = []
        for y, x in zip(*np.nonzero(~known)):
            donors = [yy*width+xx
                      for yy in range(max(0, y-radius), min(height, y+radius+1))
                      for xx in range(max(0, x-radius), min(width, x+radius+1))
                      if known[yy, xx]]
            if donors:
                layer.append((y, x, interpolation[donors].mean(axis=0)))
        if not layer:
            raise ValueError("No observed pixels")
        for y, x, row in layer:
            interpolation[y*width+x] = row
            known[y, x] = True
    return interpolation


class POFKEmpiricalTest(unittest.TestCase):
    # ==========================================
    # Function: Validate the separable FFT over varying active sets
    # Method: Compare both normal and inverse spectra to the full 2D padded transform.
    # ==========================================
    def test_finite_convolution(self):
        rng = np.random.default_rng(3301)
        gram = np.abs(rfft2(rng.normal(size=(128, 128))))**2 / 128**2
        for count in (1, 3, 7, 37):
            padded = np.zeros((count, 128, 128))
            padded[:, :64, :64] = rng.normal(size=(count, 64, 64))
            padded[0, 0, 0], padded[0, 63, 63] = 3., -4.
            for spectrum in (gram, 1./(.0007 + gram)):
                expected = irfft2(rfft2(padded)*spectrum, s=(128, 128))
                observed = _finite_convolution(padded[:, :64, :64], spectrum)
                np.testing.assert_allclose(observed, expected[:, :64, :64],
                                           rtol=2e-13, atol=2e-13)

    def test_iterative_mask_weights(self):
        rng = np.random.default_rng(412)
        weights = rng.normal(size=(6, 9, 11))
        original_weights = weights.copy()
        masks = []
        for region in ((slice(2, 7), slice(3, 8)),
                       (slice(0, 5), slice(0, 5))):
            masked = np.zeros((9, 11), dtype=bool)
            masked[region] = True
            masks.append(masked)
        one_observation = np.ones((9, 11), dtype=bool)
        one_observation[-1, -1] = False
        masks.append(one_observation)
        for radius in (1, 2):
            for masked in masks:
                with self.subTest(radius=radius, count=int(masked.sum())):
                    interpolation = iterative_interpolation(masked, radius)
                    expected = weights.reshape(6, -1) @ interpolation
                    effective = redistribute_masked_weights(weights, masked, radius)
                    np.testing.assert_allclose(effective[:, ~masked], expected, atol=8e-14)
                    np.testing.assert_array_equal(effective[:, masked], 0.)
                    np.testing.assert_allclose(effective.sum(axis=(1, 2)),
                                               weights.sum(axis=(1, 2)), atol=8e-14)
                    np.testing.assert_array_equal(weights, original_weights)
            with self.assertRaises(ValueError):
                redistribute_masked_weights(weights, np.ones((9, 11), dtype=bool), radius)

    def test_iterative_mask_covariance(self):
        rng = np.random.default_rng(413)
        local_weights = rng.normal(size=(6, 11, 13))
        local_mask = np.zeros((11, 13), dtype=bool)
        local_mask[3:8, 4:9] = True
        y, x = np.mgrid[:64, :64]
        clean = 5. + .02*x - .03*y + .001*x*y
        stamp = clean.copy()
        stamp[23:28, 22:27] = np.float32(-99999.9)
        weights = np.zeros((6, 64, 64))
        weights[:, 20:31, 18:31] = local_weights
        gain = np.where(x < 25, 2., 3.)
        plane_cov = np.diag([.02, .00003, .00001])
        scale, sky = .8, 4.
        local_pixels = clean[20:31, 18:31][~local_mask]
        local_gain = gain[20:31, 18:31][~local_mask]
        design = np.stack((np.ones((64, 64)), x+25, y+25), axis=-1)
        local_design = design[20:31, 18:31][~local_mask]
        for radius in (1, 2):
            with self.subTest(radius=radius):
                mapping = iterative_interpolation(local_mask, radius)
                effective = local_weights.reshape(6, -1) @ mapping
                expected_flux = scale*(effective @ local_pixels)
                variance = sky**2 + local_pixels/local_gain
                sensitivity = effective @ local_design
                expected_cov = ((effective*variance) @ effective.T
                                + sensitivity @ plane_cov @ sensitivity.T)*scale**2
                flux, cov = measure_stamp(stamp, weights, sky, gain, plane_cov, scale, radius)
                np.testing.assert_allclose(flux, expected_flux, atol=2e-12)
                np.testing.assert_allclose(cov, expected_cov, rtol=2e-13, atol=2e-10)

    # ==========================================
    # Function: Check the sign, origin, boundaries and adjoint of asymmetric H
    # Method: Compare isolated source positions to explicit point responses,
    #         and evaluate the transpose identity on dense signed fields.
    # ==========================================
    def test_real_convolution(self):
        offsets = [(0, 0, .4), (3, -7, .35), (-32, 31, .25)]
        psf = np.zeros((64, 64))
        for dy, dx, mass in offsets:
            psf[32+dy, 32+dx] = mass
        operator = EmpiricalOperator(psf)
        for cy, cx in ((64, 64), (65, 62), (32, 32), (1, 127), (127, 0), (0, 0)):
            intrinsic = np.zeros((128, 128))
            intrinsic[cy, cx] = 1.
            image = np.zeros((64, 64))
            for dy, dx, mass in offsets:
                y, x = cy-32+dy, cx-32+dx
                if 0 <= x < 64 and 0 <= y < 64:
                    image[y, x] = mass
            np.testing.assert_allclose(operator.forward(intrinsic), image, atol=3e-15)
        rng = np.random.default_rng(987)
        intrinsic, data = rng.normal(size=(128, 128)), rng.normal(size=(64, 64))
        self.assertAlmostEqual(np.vdot(data, operator.forward(intrinsic)),
                               np.vdot(operator.adjoint(data), intrinsic), places=11)

    # ==========================================
    # Function: Validate normalized spatial evaluation and fractional offsets
    # Method: Model two empirical point samples with opposite spatial slopes
    #         and assert centroids after one application of the Keys phase shift.
    # ==========================================
    def test_spatial_phase_sampling_and_file(self):
        table = np.zeros((55, 55, 10))
        table[27, 27, 0] = .8
        table[28, 30, 0] = .2
        table[27, 27, 1] = -.1
        table[28, 30, 1] = .1
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"psf.dat"
            support = [f"support_xy {x} {y}" for x in (40,120,200,280,360) for y in (30,90,150,210)]
            prefix = "1 20 512 256\nstatus ok selected 20"
            header = "\n".join([prefix, *support])
            np.savetxt(path, table.reshape(-1, 10), header=header)
            field = EmpiricalPSF.read(path)
            self.assertTrue(field.in_support(40., 30.))
            self.assertTrue(field.in_support(40., 170.))
            self.assertTrue(field.in_support(200., 120.))
            self.assertFalse(field.in_support(40.-1e-4, 120.))
            self.assertFalse(field.in_support(np.nan, 200.))
            sy, sx = np.mgrid[-32:32, -32:32]
            for x, y in ((256.25, 128.4), (128., 64.5), (440.,220.)):
                psf = field.sample(x, y)
                fraction = .2+.1*(2*x/512-1)
                self.assertAlmostEqual(psf.sum(), 1., places=14)
                self.assertAlmostEqual(np.sum(psf*sx), 3*fraction + x-np.floor(x+.5), places=12)
                self.assertAlmostEqual(np.sum(psf*sy), fraction + y-np.floor(y+.5), places=12)

    # ==========================================
    # Function: Report an unavailable Stage 5 calibration
    # Method: Read representative failed fits with several retained star counts.
    # ==========================================
    def test_failed_psf_table(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"psf.dat"
            for reason, nstars, width in (("insufficient_stars", 3, 512),
                                          ("invalid_ccd_geometry", 0, 0),
                                          ("rank_deficient", 20, 512)):
                positions = "".join(f"# support_xy {i+1} 1\n" for i in range(nstars))
                path.write_text(f"# 0 {nstars} {width} {width}\n"
                                f"# status {reason} selected {nstars}\n" + positions)
                with self.subTest(reason=reason), self.assertRaises(UnavailablePSF):
                    EmpiricalPSF.read(path)

    # ==========================================
    # Function: Exercise the constrained kernel solution on a lopsided PSF
    # Method: Compare unit point responses and explicit propagated pixel/plane
    #         covariance, including the two different CCD gain regions.
    # ==========================================
    def test_kernel_and_measurement(self):
        y, x = np.mgrid[-32:32, -32:32]
        psf = np.exp(-.5*((x-.4)**2/3+(y+.12)**2/5))
        psf += .15*np.exp(-.5*((x+3)**2/8+(y-2)**2/3))
        psf /= psf.sum()
        weights = solve_empirical_kernels(psf)
        cov = np.array([[.024, -.0001, -.0001], [-.0001, .00002, .000001],
                        [-.0001, .000001, .000013]])
        gain = np.where(np.arange(64)>=30, 3., 2.)
        scale = .7
        flux, measured = measure_stamp(133*psf, weights, 8., gain, cov, scale)
        np.testing.assert_allclose(flux, scale*133., rtol=1.e-9)
        # Pixel (32, 32) in the zero-based stamp is (57, 57) on the plane-fit grid.
        for i, j in zip(*np.tril_indices(6)):
            w, z = weights[i], weights[j]
            pixel_variance = np.sum((64. + 133.*psf/gain)*w*z)
            left = np.array([w.sum(), ((x+57)*w).sum(), ((y+57)*w).sum()])
            right = np.array([z.sum(), ((x+57)*z).sum(), ((y+57)*z).sum()])
            self.assertAlmostEqual(measured[i,j]/scale**2, pixel_variance+left @ cov @ right,
                                   delta=2e-9)
        np.testing.assert_array_equal(measured, measured.T)
        self.assertGreater(np.linalg.eigvalsh(measured)[0], 0.)


if __name__ == "__main__":
    unittest.main()
