#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if (( $# == 0 )); then
    echo 'Usage: scripts/refresh_upstream.sh vendor/<engine> [...]' >&2
    exit 2
fi
for path in "$@"; do
    case "$path" in
        vendor/adda) url=https://github.com/adda-team/adda.git ;;
        vendor/OpenFOAM-dev) url=https://github.com/OpenFOAM/OpenFOAM-dev.git ;;
        vendor/ThirdParty-dev) url=https://github.com/OpenFOAM/ThirdParty-dev.git ;;
        vendor/refractiveindex.info-database) url=https://github.com/polyanskiy/refractiveindex.info-database.git ;;
        *) echo "Unknown upstream: $path" >&2; exit 2 ;;
    esac
    [[ "$(git config -f .gitmodules --get "submodule.$path.path")" == "$path" ]]
    [[ "$(git config -f .gitmodules --get "submodule.$path.url")" == "$url" ]]
    git diff --cached --quiet HEAD -- "$path"
    if [[ -e "$path/.git" ]] && [[ -n "$(git -C "$path" status --porcelain)" ]]; then
        echo "Refusing to update a modified upstream checkout: $path" >&2
        exit 1
    fi
done
git submodule sync -- "$@"
git -c protocol.file.allow=never -c protocol.ext.allow=never submodule update --init --checkout -- "$@"
for path in "$@"; do
    expected=$(git rev-parse "HEAD:$path")
    actual=$(git -C "$path" rev-parse HEAD)
    [[ "$actual" == "$expected" ]] || { echo "Unexpected submodule revision: $path" >&2; exit 1; }
done
git submodule status -- "$@"
