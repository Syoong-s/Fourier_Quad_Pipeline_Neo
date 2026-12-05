"""Read detector gain from the Stage 3 photometry primary header."""
import re

import numpy as np


# ==========================================
# Function: Classify a missing detector calibration
# Method: Retain all target rows with a detector-wide failure flag.
# ==========================================
class CalibrationUnavailable(Exception):
    """A required measurement is unavailable for this detector."""


# ==========================================
# Function: Construct the gain per image column
# Method: Use contiguous amplifier sections or their harmonic mean.
# ==========================================
def detector_gain(header, width):
    common = header.get("GAIN", np.nan)
    try:
        ga, gb = (float(header.get(key, common)) for key in ("GAINA", "GAINB"))
    except (TypeError, ValueError) as exc:
        raise CalibrationUnavailable("Invalid detector gain") from exc
    if not np.isfinite([ga, gb]).all() or min(ga, gb) <= 0:
        raise CalibrationUnavailable("Missing positive detector gain")
    gain = np.full(width, 2./(1./ga+1./gb))
    sections = []
    for amp, val in (("A", ga), ("B", gb)):
        section = str(header.get("DATASEC"+amp, header.get("AMPSEC"+amp, "")))
        match = re.fullmatch(r"\s*\[\s*(\d+)\s*:\s*(\d+)\s*,[^\]]+\]\s*", section)
        if match:
            lo, hi = sorted(map(int, match.groups()))
            if 1 <= lo <= hi <= width:
                sections.append((lo-1, hi, val))
    if len(sections) == 2:
        a, b = sorted(sections)
        if a[0] == 0 and a[1] == b[0] and b[1] == width:
            for lo, hi, val in (a, b):
                gain[lo:hi] = val
    return gain
