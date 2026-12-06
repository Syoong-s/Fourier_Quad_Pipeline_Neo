#!/usr/bin/env bash
# Run the native Stage 8 writer on signed, failed and non-finite measurements.
set -eu
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
printf '%s\n' "$dir/chips.list 1" > "$dir/exposures.list"
printf '%s\n' "$dir/science/example/example_10.fits" > "$dir/chips.list"
cat > "$dir/main.ini" <<EOF
[process]
expo_list = $dir/exposures.list
run_process_init = false
run_process_main = true
run_process_rearr = false
run_process_fd = false
[lensing]
process_stage = 19
ext_cat = 0
EOF

mkdir -p "$dir/stamps/cat_photometry/example"
export FQ_POFK_PYTHON=bash FQ_POFK_WORKER="$dir/worker.sh"
cat > "$FQ_POFK_WORKER" <<'WORKER'
test ! -e "${FQ_POFK_WORKER%/*}/stamps/dat_ExpoInfo/example_expo_info.dat" || exit 1
mask_radius=
previous=
for argument in "$@"; do
    if [ "$previous" = "--mask-radius" ]; then mask_radius=$argument; fi
    previous=$argument
done
test "$mask_radius" = "${FQ_EXPECT_MASK_RADIUS:-1}" || exit 1
cov='1 0 1 0 0 1 0 0 0 1 0 0 0 0 1 0 0 0 0 0 1'
{
    echo "0 1 100 100 100 100 100 100 $cov"
    echo "24 1 -100 -100 -100 -100 -100 -100 $cov"
    printf '36 nan'
    printf ' nan +inf -inf%.0s' {1..9}
    printf '\n'
    echo "8 1 1 2 +inf 4 5 6 $cov"
    echo "0 1 0 0 0 0 0 0 $cov"
} > "${!#}"
WORKER
./Fourier_Quad_Pipe --config "$dir/main.ini"
awk '
    /^#/ {next}
    {
        row++
        if (NF != 33 || tolower($0) ~ /nan|inf/) bad=1
        if (row==1 && ($1!=0 || $29<=0 || $33==-99999.9)) bad=1
        if (row==2 && ($1!=24 || $29>=0 || $29==-99999.9 || $33 !~ /^-99999\.9$/)) bad=1
        if (row==3) {
            if ($1!=36) bad=1
            for (i=2; i<=33; ++i) if ($i !~ /^-99999\.9$/) bad=1
        }
        if (row==4) {
            if ($1!=72 || $2!=1 || $4 !~ /^-99999\.9$/ || $8!=1) bad=1
            for (i=29; i<=33; ++i) if ($i !~ /^-99999\.9$/) bad=1
        }
        if (row==5 && ($1!=0 || $29!=0 || $30<=0 || $33 !~ /^-99999\.9$/)) bad=1
    }
    END {if (bad || row!=5) {print "Unexpected POFK catalogue"; exit 1}}
' "$dir/stamps/cat_photometry/example/example_10_photometry.cat"

# Run Stages 8 and 9 together and check that exposure diagnostics follow photometry.
mkdir -p "$dir/stamps/dat_StarInfo" "$dir/stamps/dat_ExpoInfo"
printf 'ccdnum nstar FWHM e1 e2 chi_d\n10 0 0 0 0 0\n' > "$dir/stamps/dat_StarInfo/example_star_info_expo.dat"
sed -e 's/^process_stage = 19$/process_stage = 437/' \
    -e '/^ext_cat = 0$/a pofk_mask_radius = 2' "$dir/main.ini" > "$dir/photometry-and-info.ini"
FQ_EXPECT_MASK_RADIUS=2 ./Fourier_Quad_Pipe --config "$dir/photometry-and-info.ini"
test -s "$dir/stamps/dat_ExpoInfo/example_expo_info.dat"
