#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if (( $# != 1 )); then
    echo 'Usage: scripts/verify_ddscat.sh <new-evidence-directory>' >&2
    exit 2
fi
output=$1
mkdir "$output"
python -m scripts.fetch_ddscat "$output/ddscat"
mapfile -t sources < <(find "$output/ddscat/source" -name Makefile -type f -path '*/src/Makefile')
[[ ${#sources[@]} -eq 1 ]] || { echo 'Expected exactly one upstream src/Makefile' >&2; exit 1; }
src=$(dirname "${sources[0]}")
make -C "$src" ddscat 2>&1 | tee "$output/ddscat-build.log"
[[ -x "$src/ddscat" ]]
scripts/refresh_upstream.sh vendor/adda | tee "$output/adda-source.txt"
make -C vendor/adda/src seq 2>&1 | tee "$output/adda-build.log"
python -m benchmarks.dda_crosscheck --adda "$PWD/vendor/adda/src/seq/adda" \
    --ddscat "$(realpath "$src/ddscat")" --output "$output/crosscheck" \
    --grid 32 --ddscat-tol 1e-6 --atol 0.002 --rtol 0.05 --timeout 180
