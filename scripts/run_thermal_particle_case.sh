#!/usr/bin/env bash
# Use the same native OpenFOAM runtime and upstream tutorial, not a new solver.
set -eo pipefail
cd "$(dirname "$0")/.."
[[ $# == 2 && ( "$2" == source || "$2" == packaged ) ]] || {
    echo 'Usage: bash scripts/run_thermal_particle_case.sh <new-case-directory> <source|packaged>' >&2
    exit 2
}
root=$PWD
if [[ "$2" == source ]]; then
    source scripts/openfoam_environment.sh
    load_openfoam
else
    test -f /opt/openfoam-dev/etc/bashrc
    set +e
    source /opt/openfoam-dev/etc/bashrc
    set -e
    test "$WM_PROJECT_DIR" = /opt/openfoam-dev
fi
for binary in foamDictionary blockMesh foamRun foamToVTK; do
    [[ -x "$FOAM_APPBIN/$binary" && "$(command -v "$binary")" == "$FOAM_APPBIN/$binary" ]]
done
mkdir "$1"
case_dir=$(realpath "$1")
cp -a "$WM_PROJECT_DIR/tutorials/multicomponentFluid/parcelInBox/." "$case_dir/"
if [[ "$2" == source ]]; then
    git -C "$WM_PROJECT_DIR" rev-parse HEAD > "$case_dir/openfoam-commit.txt"
else
    dpkg-query -W openfoam-dev > "$case_dir/openfoam-package.txt"
fi
python -m benchmarks.thermal_particle_case configure --case "$case_dir" \
    --dictionary "$FOAM_APPBIN/foamDictionary" 2>&1 | tee "$case_dir/log.thermalConfig"
cd "$case_dir"
blockMesh 2>&1 | tee log.blockMesh
foamRun 2>&1 | tee log.foamRun
foamToVTK -time '0.01,0.02,0.03,0.04,0.05' -ascii -noInternal \
    -fields '(d nParticle U rho active T Cp)' 2>&1 | tee log.foamToVTK
cd "$root"
python -m benchmarks.thermal_particle_case audit --case "$case_dir" \
    --output "$case_dir/thermal-audit.json"
