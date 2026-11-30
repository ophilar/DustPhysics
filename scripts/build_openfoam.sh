#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/.."
if (( $# != 1 )) || [[ ! "$1" =~ ^[1-9][0-9]*$ ]]; then
    echo 'Usage: scripts/build_openfoam.sh <parallel-jobs>' >&2
    exit 2
fi
scripts/refresh_upstream.sh vendor/OpenFOAM-dev vendor/ThirdParty-dev
root=$PWD
source vendor/OpenFOAM-dev/etc/bashrc
[[ "$(realpath "$WM_PROJECT_DIR")" == "$root/vendor/OpenFOAM-dev" ]]
[[ "$(realpath "$WM_THIRD_PARTY_DIR")" == "$root/vendor/ThirdParty-dev" ]]
cd "$WM_PROJECT_DIR"
./Allwmake -j "$1"
