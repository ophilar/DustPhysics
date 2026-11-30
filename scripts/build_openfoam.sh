#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/.."
if (( $# != 1 )) || [[ ! "$1" =~ ^[1-9][0-9]*$ ]]; then
    echo 'Usage: scripts/build_openfoam.sh <parallel-jobs>' >&2
    exit 2
fi
jobs=$1
scripts/refresh_upstream.sh vendor/OpenFOAM-dev vendor/ThirdParty-dev
source scripts/openfoam_environment.sh
load_openfoam
cd "$WM_PROJECT_DIR"
./Allwmake -j "$jobs"
check_openfoam_binaries
