"""Exercise list publication and the downstream FD reader with the native CLI."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HEADER = ("RA DEC ZP mag_r EXPO_NUM ccD_NUM poly_chi2 xc yc sigma nstar imax jmax "
          "half_light_flux half_light_area flag psf_FWHM SNR_F ra dec gf1 gf2 g1 g2 "
          "de h1 h2 cos2 sin2 parity Chi2")


# ==========================================
# Function: Supply one compact shear catalog and an unrelated old partition
# Method: Distinct sky positions avoid random duplicate sampling. Include
#         whitespace in the generated file paths and omit the list directory.
# ==========================================
def prepare(root):
    (root / "result").mkdir()
    (root / "parts").mkdir()
    (root / "parts/subcat_999999.cat").write_text("stale\n")
    (root / "parts/other.cat").write_text("unrelated\n")
    (root / "exposures.list").write_text(f'"{root}/chip list" 1\n')
    (root / "chip list").write_text(f"{root}/science/e0/e0_1.fits\n")
    with (root / "result/e0_all.cat").open("w") as table:
        print(HEADER, file=table)
        for i in range(256):
            ra = 25 + i / 1000
            g = 0.005 + (i - 127.5) / 1024
            print(ra, "-2 0.3 23 7 32 0.1 128 512 6 70 14 16 50 48 5 1.2 35",
                  ra, "-2 0.0001 -0.0001", g, -g, "1 0.005 0.05 1 0 1 0.001", file=table)
    return f"""[process]
expo_list = "{root}/exposures.list"
run_process_init = false
run_process_main = false
run_process_rearr = true
run_process_fd = true
rearr_output_directory = "{root}/parts"
rearranged_expo_list_directory = "{root}/new lists"
rearranged_expo_list_filename = current.list
fd_output_directory = "{root}/fd"
[lensing]
ext_cat = 1
[extcat]
output_directory = "{root}"
total_columns = 4
ra_column = 1
dec_column = 2
zp_column = 3
mag_r_column = 4
mag_g_column = 0
mag_i_column = 0
mag_z_column = 0
mag_y_column = 0
"""


# ==========================================
# Function: Force two sends with a non-page-aligned boundary
# Method: Give one worker more than 8 MiB of numeric values. All positions
#         tie so that a missing or reordered row changes its expected key.
# ==========================================
def check_batches(command, root, settings):
    count = (8 << 20) // (8 * len(HEADER.split())) + 11
    with (root / "result/e0_all.cat").open("w") as table:
        print(HEADER, file=table)
        rest = " 0" * (len(HEADER.split()) - 5)
        for row in range(count):
            print(f"25 -2 0.3 23 {row}{rest}", file=table)
    ini = root / "run.ini"
    ini.write_text(settings.replace("run_process_fd = true", "run_process_fd = false"))
    subprocess.run([*command, "--config", str(ini)], check=True, timeout=120)
    with (root / "parts/subcat_000001.cat").open() as table:
        assert next(table).strip() == HEADER
        for row in range(count):
            assert int(next(table).split()[4]) == row
        assert not table.read()


# ==========================================
# Function: Check the published list and the missing-file failure path
# Method: Run both phases together, then remove one required input for an
#         FD-only rerun. Both singleton and MPI launch commands are accepted.
# ==========================================
def run(command):
    with TemporaryDirectory(prefix="fq catalog ") as temp:
        root = Path(temp).resolve()
        config = root / "run.ini"
        settings = prepare(root)
        config.write_text(settings)
        args = [*command, "--config", str(config)]
        subprocess.run(args, check=True, timeout=120)
        part = root / "parts/subcat_000001.cat"
        assert (root / "new lists/current.list").read_text() == f'"{part}"\n'
        assert (root / "parts/subcat_999999.cat").read_text() == "stale\n"
        assert (root / "parts/other.cat").read_text() == "unrelated\n"
        assert len(part.read_text().splitlines()) == 257
        result = root / "fd/FD_test_comb.dat"
        records = [row.split() for row in result.read_text().splitlines()[1:]]
        for column in (0, 4):
            assert sum(float(row[column]) for row in records) == 256
        result.unlink()
        part.unlink()
        config.write_text(settings.replace("run_process_rearr = true", "run_process_rearr = false"))
        missing = subprocess.run(args, timeout=120, capture_output=True, text=True)
        assert missing.returncode != 0 and str(part) in missing.stderr and not result.exists()
        check_batches(command, root, settings)
        print("Rearrangement and FD publication tests passed")


if __name__ == "__main__":
    run(sys.argv[1:])
