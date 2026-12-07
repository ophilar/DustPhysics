#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if (( $# == 0 )); then
    echo 'Usage: scripts/refresh_upstream.sh vendor/<engine> [...]' >&2
    exit 2
fi
# The committed .gitmodules file is the sole upstream URL/path authority.
git diff --quiet HEAD -- .gitmodules || { echo 'Unreviewed .gitmodules changes' >&2; exit 1; }
for path in "$@"; do
    [[ "$path" =~ ^vendor/[A-Za-z0-9._-]+$ && "$path" != vendor/. && "$path" != vendor/.. ]]
    [[ "$(git config --blob HEAD:.gitmodules --get "submodule.$path.path")" == "$path" ]]
    url=$(git config --blob HEAD:.gitmodules --get "submodule.$path.url")
    [[ "$url" =~ ^https://github\.com/[A-Za-z0-9._-]+/[A-Za-z0-9._-]+\.git$ ]] || {
        echo "Unapproved upstream endpoint: $url" >&2
        exit 1
    }
    git diff --cached --quiet HEAD -- "$path"
    if [[ -e "$path/.git" ]] && [[ -n "$(git -C "$path" status --porcelain)" ]]; then
        echo "Refusing to update a modified upstream checkout: $path" >&2
        exit 1
    fi
done
git submodule sync -- "$@"
git -c protocol.allow=never -c protocol.https.allow=always submodule update --init --checkout -- "$@"
for path in "$@"; do
    expected=$(git rev-parse "HEAD:$path")
    actual=$(git -C "$path" rev-parse HEAD)
    [[ "$actual" == "$expected" ]] || { echo "Unexpected submodule revision: $path" >&2; exit 1; }
done
git submodule status -- "$@"
