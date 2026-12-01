#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/.."
if (( $# < 1 || $# > 2 )) || [[ "${2:-upstream}" != upstream && "${2:-upstream}" != mineral-pulse ]]; then
    echo 'Usage: scripts/run_openfoam_case.sh <new-case-directory> [upstream|mineral-pulse]' >&2
    exit 2
fi
root=$PWD
mode=${2:-upstream}
# Use precisely the same environment as the source build.
source scripts/openfoam_environment.sh
load_openfoam
check_openfoam_binaries
mkdir "$1"
case_dir=$(realpath "$1")
cp -a "$WM_PROJECT_DIR/tutorials/incompressibleDenseParticleFluid/injectionChannel/." "$case_dir/"
git -C "$WM_PROJECT_DIR" rev-parse HEAD > "$case_dir/openfoam-commit.txt"
git -C "$root/vendor/ThirdParty-dev" rev-parse HEAD > "$case_dir/thirdparty-commit.txt"
cd "$case_dir"
if [[ "$mode" == mineral-pulse ]]; then
    bash "$root/scripts/configure_mineral_pulse.sh" 2>&1 | tee log.mineralConfig
fi
# Reuse the complete upstream case and native solver sequence.
blockMesh 2>&1 | tee log.blockMesh
createZones 2>&1 | tee log.createZones
foamRun 2>&1 | tee log.foamRun
if [[ "$mode" == mineral-pulse ]]; then
    foamToVTK -time '0.01,0.02,0.05,0.1' -ascii -noInternal -fields '(d nParticle U)' 2>&1 | tee log.foamToVTK
else
    foamToVTK -latestTime -ascii -noInternal -fields '(d nParticle U)' 2>&1 | tee log.foamToVTK
fi
find VTK/lagrangian -type f -name '*.vtk' -print
[[ -n "$(find VTK/lagrangian -type f -name '*.vtk' -print -quit)" ]]
