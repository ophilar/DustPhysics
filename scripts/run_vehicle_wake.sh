#!/usr/bin/env bash
# Prepare or run the existing native DrivAer vehicle wake case.
# This is the clean-air carrier-flow prerequisite, not a dust source model.
set -eo pipefail
cd "$(dirname "$0")/.."
if (( $# < 4 || $# > 6 )) || [[ "$2" != prepare && "$2" != run ]] || [[ ! "$3" =~ ^[1-9][0-9]*$ ]] || (( $3 < 2 )); then
    echo 'Usage: bash scripts/run_vehicle_wake.sh <new-case-directory> <prepare|run> <cores>=2 or greater <source|packaged> [prescribed-dust-source.json [parcel-rate-factor]]' >&2
    exit 2
fi
destination=$1
mode=$2
cores=$3
backend=$4
root=$PWD
source_config=
parcel_rate_factor=1
if (( $# >= 5 )); then
    [[ "$mode" == run ]]
    source_config=$(realpath -e "$5")
    if (( $# == 6 )); then
        [[ "$6" =~ ^[1-9][0-9]*$ ]]
        parcel_rate_factor=$6
    fi
fi
case "$backend" in
    source)
        source scripts/openfoam_environment.sh
        load_openfoam
        ;;
    packaged)
        # Official Foundation dev package, not an unrelated OpenCFD fork.
        test -f /opt/openfoam-dev/etc/bashrc
        set +e
        source /opt/openfoam-dev/etc/bashrc
        set -e
        test "$WM_PROJECT_DIR" = /opt/openfoam-dev
        test -n "$FOAM_APPBIN"
        ;;
    *) echo "Unknown explicit backend: $backend" >&2; exit 2 ;;
esac
for binary in foamDictionary blockMesh decomposePar snappyHexMesh checkMesh foamRun reconstructPar foamListTimes foamToVTK; do
    [[ -x "$FOAM_APPBIN/$binary" && "$(command -v "$binary")" == "$FOAM_APPBIN/$binary" ]] || { echo "Missing or shadowed native binary: $binary" >&2; exit 1; }
done
mkdir "$destination"
case_dir=$(realpath "$destination")
cp -a "$WM_PROJECT_DIR/tutorials/incompressibleFluid/drivaerFastback/." "$case_dir/"
if [[ "$backend" == source ]]; then
    git -C "$WM_PROJECT_DIR" rev-parse HEAD > "$case_dir/openfoam-commit.txt"
    git -C "$root/vendor/ThirdParty-dev" rev-parse HEAD > "$case_dir/thirdparty-commit.txt"
else
    dpkg-query -W openfoam-dev > "$case_dir/openfoam-package.txt"
fi
printf '%s\n' "$backend" > "$case_dir/backend.txt"
cd "$case_dir"
# Upstream stores these three dictionaries as .orig.
for name in controlDict decomposeParDict snappyHexMeshDict; do
    cp "system/$name.orig" "system/$name"
done
# Vehicle-fixed native x axis follows the wake downstream. Extend the
# original [-10,30] m domain to [-10,70] m at the original 1 m base spacing.
# Extend the existing downstream refinement box without inventing a new mesh.
# 70 m gives downstream margin beyond a 50 m rear-target standoff.
foamDictionary -entry xMax -set 70 system/blockMeshDict
foamDictionary -entry xCells -set 80 system/blockMeshDict
foamDictionary -entry geometry/downstream/max -set '(65 1.5 1.8)' system/snappyHexMeshDict
foamDictionary -entry numberOfSubdomains -set "$cores" system/decomposeParDict
# Retain the native moving-ground/rotating-wheel boundary and 16 m/s inlet.
# Mesh size S is an initial screening level, not a convergence claim.
if [[ "$mode" == prepare ]]; then
    exit 0
fi
./Allrun -m S -c "$cores" 2>&1 | tee log.vehicleWake
reconstructPar -latestTime 2>&1 | tee log.reconstructPar

# Preserve the exact reconstructed native carrier time, not a guessed step.
carrier_time=$(foamListTimes -latestTime)
[[ "$carrier_time" =~ ^[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$ && -d "$carrier_time" ]]
printf '%s\n' "$carrier_time" > carrier-time.txt
if [[ -n "$source_config" ]]; then
    # Separate disposable replay from the original clean carrier case.
    # Reuse the reconstructed mesh and exact field time without processors.
    dust_case="${case_dir}-dust"
    mkdir "$dust_case"
    cp -a constant system 0 "$carrier_time" "$dust_case/"
    if [[ "$backend" == source ]]; then
        cp openfoam-commit.txt thirdparty-commit.txt "$dust_case/"
    else
        cp openfoam-package.txt "$dust_case/"
    fi
    cp carrier-time.txt backend.txt "$dust_case/"
    replay_end=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["end_time_s"])' "$source_config")
    python3 -c 'import math,sys; a,b=map(float,sys.argv[1:]); sys.exit(0 if math.isfinite(a) and math.isfinite(b) and a<b else "Carrier time overlaps replay interval or is nonfinite")' "$replay_end" "$carrier_time"
    cd "$root"
    python3 -m benchmarks.vehicle_dust --case "$dust_case" --source "$source_config" --carrier-time "$carrier_time" --parcel-rate-factor "$parcel_rate_factor" 2>&1 | tee "$dust_case/log.dustConfig"
    cd "$dust_case"
    foamRun 2>&1 | tee log.foamRun
    cd "$root"
    python3 -m benchmarks.foam_mass_history --source "$dust_case/log.foamRun" --vehicle-source "$dust_case/dust-source.json" --output "$dust_case/mass-audit.json" --absolute-kg 5e-12 --relative 1e-5
    cd "$dust_case"
    # Explicit replay time range excludes the frozen carrier's iteration label.
    foamToVTK -time "0:$replay_end" -ascii -noInternal -fields '(d nParticle U rho active)' 2>&1 | tee log.foamToVTK
    [[ -n "$(find VTK/lagrangian -type f -name '*.vtk' -print -quit)" ]]
fi
