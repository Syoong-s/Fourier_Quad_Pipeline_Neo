"""Run with python -B tests/POFKPixelsTest.py from cpp_Standard."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from astropy.io import fits

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/process_main/pofk"))
import worker
from detector import CalibrationUnavailable, detector_gain


STAGE3_HEADER = "ig xp yp sigma peak imax jmax half_light_flux half_light_area flag"
STAGE6_HEADER = STAGE3_HEADER + " flux2 SNR_F"
SOURCES = [(21, 100, 120, 2), (24, 150, 90, 2), (26, 150, 180, 3)]


# ==========================================
# Function: Check the published three-product CCD measurement path
# Method: Exercise row ordering, calibration and quality flags.
# ==========================================
class POFKPixelsTest(unittest.TestCase):
    # ==========================================
    # Function: Isolate each CCD product set
    # Method: Use a fresh directory for the three inputs and compressed packets.
    # ==========================================
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        self.info = root / "source_info.dat"
        self.stamps = root / "photometry.fits"
        self.psf = root / "PSF_real_cubic.dat"
        self.out = root / "packets.dat"

    # ==========================================
    # Function: Generate a current Stage 3 product set with known point flux
    # Method: Place three point images under a spatially constant ePSF and
    #         mark the middle stamp invalid and one final-stamp pixel masked.
    # ==========================================
    def write_point_sources(self):
        header = fits.Header(dict(PFKZP=22.5, GAIN=2.))
        hdus = [fits.PrimaryHDU(header=header)]
        with self.info.open("w") as table:
            print(STAGE3_HEADER, file=table)
            for index, (ig, x, y, rms) in enumerate(SOURCES):
                print(ig, x, y, rms, 100, 33, 33, 100, 1, 0, file=table)
                valid = index != 1
                head = fits.Header(dict(PFKVALID=int(valid), NFILL=int(index == 2)))
                data = np.zeros((64, 64), dtype="f4")
                if valid:
                    data[32, 32] = 100.
                    if index == 2:
                        data[16, 16] = -99999.9
                    for key in ("BGA", "BGB", "BGC", *worker.PLANE_COV_KEYS):
                        head[key] = 0.
                else:
                    data.fill(np.nan)
                hdus.append(fits.ImageHDU(data, header=head))
        fits.HDUList(hdus).writeto(self.stamps)
        grid = np.zeros((55, 55, 10))
        grid[27, 27, 0] = 1.
        with self.psf.open("w") as table:
            print("# 1 20 256 256", file=table)
            print("# status ok selected 20", file=table)
            for x in (50, 90, 130, 170, 210):
                for y in (60, 100, 140, 200):
                    print(f"# support_xy {x} {y}", file=table)
            np.savetxt(table, grid.reshape(-1, 10), fmt="%g")

    # ==========================================
    # Function: Read the same photometry inputs before and after the galaxy FFT
    # Method: Check positions and local RMS in Stage 3 and Stage 6 rows.
    # ==========================================
    def test_source_rows(self):
        for header, suffix in ((STAGE3_HEADER, ""), (STAGE6_HEADER, " 120 10")):
            with self.subTest(header=header):
                self.info.write_text(header + "\n5 123.4 108.125 3.1 10 33 33 100 1 0" + suffix + "\n")
                self.assertEqual(worker.source_rows(self.info), [(123.4, 108.125, 3.1)])
                self.info.write_text(header + "\n")
                self.assertEqual(worker.source_rows(self.info), [])

    # ==========================================
    # Function: Preserve an empty chip in the output
    # Method: Exercise the primary-only FITS written for a zero-row source table.
    # ==========================================
    def test_empty_chip(self):
        self.info.write_text(STAGE3_HEADER + "\n")
        fits.PrimaryHDU().writeto(self.stamps)
        worker.compress(self.stamps, self.info, self.psf, self.out)
        self.assertIn("# status=empty", self.out.read_text())

    # ==========================================
    # Function: Verify the multi-chip CLI keeps every CCD independent
    # Method: Check full packet text against a standalone run and follow
    #         a calibrated CCD with an empty CCD in the same interpreter.
    # ==========================================
    def test_chip_batch(self):
        self.write_point_sources()
        worker.compress(self.stamps, self.info, self.psf, self.out, 2)
        reference = self.out.read_bytes()
        second = self.out.parent / "empty stamps.fits"
        info = self.out.parent / "empty info.dat"
        result = self.out.parent / "empty output"
        info.write_text(STAGE3_HEADER + "\n")
        fits.PrimaryHDU().writeto(second)
        self.out.unlink()
        args = ["worker", "--stamps", self.stamps, "--source-info", self.info,
                "--psf", self.psf, "--output", self.out, "--mask-radius", 2,
                "--next-chip", second, info, self.psf, result]
        with patch.object(sys, "argv", list(map(str, args))):
            worker.main()
        self.assertEqual(self.out.read_bytes(), reference)
        self.assertIn("# status=empty", result.read_text())

    # ==========================================
    # Function: Verify per-row flux, RMS and quality flags without auxiliary products
    # Method: Propagate a known point source and preserve invalid rows in place.
    # ==========================================
    def test_stamp_contract(self):
        self.write_point_sources()
        worker.compress(self.stamps, self.info, self.psf, self.out)
        packets = np.loadtxt(self.out)
        self.assertEqual(packets.shape, (3, 29))
        np.testing.assert_equal(packets[:, 0], [0, 4, 8])
        np.testing.assert_equal(packets[[0, 2], 1], [2., 3.])
        np.testing.assert_allclose(packets[[0, 2], 2:8], 100.)
        self.assertGreater(packets[2, 8], packets[0, 8])
        self.assertTrue(np.isnan(packets[1, 1:]).all())

        for rms in ("0", "-1", "nan", "inf"):
            with self.subTest(rms=rms):
                self.info.write_text(STAGE6_HEADER + f"\n21 100 120 {rms} 100 33 33 100 1 0 120 10\n"
                                     + " ".join(["-99999"] * 12) + "\n"
                                     + "26 150 180 3 100 33 33 100 1 0 120 10\n")
                worker.compress(self.stamps, self.info, self.psf, self.out)
                updated = np.loadtxt(self.out)
                np.testing.assert_equal(updated[:, 0], [4, 4, 8])
                self.assertTrue(np.isnan(updated[:2, 1:]).all())
                np.testing.assert_allclose(updated[2], packets[2])

    # ==========================================
    # Function: Distinguish an explicitly unavailable PSF from a missing input
    # Method: Check row flags for Stage 5's failure table and reject a missing table.
    # ==========================================
    def test_unavailable_psf(self):
        self.write_point_sources()
        positions = "".join(f"# support_xy {20+i} 100\n" for i in range(7))
        self.psf.write_text("# 0 7 256 256\n"
                            "# status insufficient_stars selected 7\n" + positions)
        worker.compress(self.stamps, self.info, self.psf, self.out)
        packets = np.loadtxt(self.out)
        np.testing.assert_equal(packets[:, 0], [32, 36, 40])
        self.assertTrue(np.isnan(packets[:, 1:]).all())
        self.psf.unlink()
        with self.assertRaises(FileNotFoundError):
            worker.compress(self.stamps, self.info, self.psf, self.out)

    def test_iterative_mask_and_empty_stamp(self):
        self.write_point_sources()
        with fits.open(self.stamps, mode="update") as images:
            # Its centre initially has no usable 3x3 or 5x5 neighbor.
            images[3].data[13:20, 13:20] = np.float32(-99999.9)
            images[3].header["NFILL"] = 49
        for radius in (1, 2):
            with self.subTest(radius=radius):
                worker.compress(self.stamps, self.info, self.psf, self.out, radius)
                packets = np.loadtxt(self.out)
                np.testing.assert_equal(packets[:, 0], [0, 4, 8])
                self.assertTrue(np.isfinite(packets[2, 1:]).all())
                np.testing.assert_allclose(packets[2, 2:8], 100.)
        with fits.open(self.stamps, mode="update") as images:
            images[3].data[:] = np.float32(-99999.9)
            images[3].header["NFILL"] = 4096
        worker.compress(self.stamps, self.info, self.psf, self.out)
        packets = np.loadtxt(self.out)
        self.assertEqual(packets[2, 0], 4 | 8)
        self.assertTrue(np.isnan(packets[2, 1:]).all())

    # ==========================================
    # Function: Verify gain calibration carried by current stamp headers
    # Method: Test common and section-dependent amplifiers in FITS coordinates.
    # ==========================================
    def test_detector_gain(self):
        np.testing.assert_equal(detector_gain({"GAIN": 3.}, 4), [3., 3., 3., 3.])
        for keyword in ("DATASEC", "AMPSEC"):
            header = {"GAINA": 2., "GAINB": 4., keyword+"A": "[4:3,1:4]",
                      keyword+"B": "[1:2,1:4]"}
            np.testing.assert_equal(detector_gain(header, 4), [4., 4., 2., 2.])
        np.testing.assert_allclose(detector_gain({"GAINA": 2., "GAINB": 4.}, 4), 8./3.)
        for header in ({}, {"GAINA": "bad", "GAINB": 4.}, {"GAIN": -1}):
            with self.subTest(header=header), self.assertRaises(CalibrationUnavailable):
                detector_gain(header, 4)


if __name__ == "__main__":
    unittest.main()
