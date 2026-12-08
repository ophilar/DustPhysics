#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if (( $# != 1 )); then
    echo 'Usage: scripts/verify_adda.sh <new-evidence-directory>' >&2
    exit 2
fi
output=$1
mkdir "$output"
scripts/refresh_upstream.sh vendor/adda | tee "$output/source.txt"
git -C vendor/adda rev-parse HEAD > "$output/adda-commit.txt"
make -C vendor/adda/src seq 2>&1 | tee "$output/build.log"
python -m benchmarks.sphere --adda "$PWD/vendor/adda/src/seq/adda" \
    --radius-m 1e-7 --wavelength-m 5.5e-7 --n 1.5 --k 0.01 \
    --grids 16 24 32 --residual-exponent 8 --timeout-seconds 120 \
    --atol 0.002 --rtol 0.03 --output "$output/sphere"

python -m benchmarks.dda_geometry --adda "$PWD/vendor/adda/src/seq/adda" --output "$output/geometry"

python -m benchmarks.dda_geometry --adda "$PWD/vendor/adda/src/seq/adda" --output "$output/mineral-morphology" \
    --mineral-material reference/data/di-biagio-2019-table4.json --measured-dust reference/data/desert-dust-polarization-488.json

python -m benchmarks.dda_geometry --adda "$PWD/vendor/adda/src/seq/adda" --output "$output/averaged-mineral-morphology" --diameter-um 1.0 \
    --mineral-material reference/data/di-biagio-2019-table4.json --measured-dust reference/data/desert-dust-polarization-488.json \
    --orientation-coarse benchmarks/adda-orientation-coarse.dat --orientation-fine benchmarks/adda-orientation-fine.dat

python -m benchmarks.cluster_reference --output "$output/cluster-reference.json"

python -m benchmarks.dda_cluster --adda "$PWD/vendor/adda/src/seq/adda" --source "$output/cluster-reference.json" --output "$output/coupled-cluster" --angular-input "$PWD/vendor/adda/input/alldir_params.dat"

python -m benchmarks.dda_ensemble --adda "$PWD/vendor/adda/src/seq/adda" --source "$output/cluster-reference.json" --output "$output/coupled-ensemble" --angular-input "$PWD/vendor/adda/input/alldir_params.dat"

python -m benchmarks.dda_mixed --adda "$PWD/vendor/adda/src/seq/adda" --source "$output/cluster-reference.json" --output "$output/mixed-cluster" --angular-input "$PWD/vendor/adda/input/alldir_params.dat" --spectrum benchmarks/mixed_spectrum.json

scripts/refresh_upstream.sh vendor/refractiveindex.info-database | tee "$output/material-source.txt"
python -m benchmarks.material_data --database vendor/refractiveindex.info-database --output "$output/material-evidence" --wavelengths-from benchmarks/mixed_spectrum.json
python -m benchmarks.dda_mixed --adda "$PWD/vendor/adda/src/seq/adda" --source "$output/cluster-reference.json" --output "$output/published-material-cluster" --angular-input "$PWD/vendor/adda/input/alldir_params.dat" --spectrum "$output/material-evidence/spectrum.json" --material-provenance "$output/material-evidence/provenance.json"
