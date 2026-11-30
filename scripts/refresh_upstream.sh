#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
# Callers select engines explicitly; avoid downloading unrelated large solvers.
if (( $# == 0 )); then
    echo 'Usage: scripts/refresh_upstream.sh vendor/<engine> [...]' >&2
    exit 2
fi
for path in "$@"; do
    git config -f .gitmodules --get "submodule.$path.path" >/dev/null
    if [[ -e "$path/.git" ]] && [[ -n "$(git -C "$path" status --porcelain)" ]]; then
        echo "Refusing to update a modified upstream checkout: $path" >&2
        exit 1
    fi
done
git submodule sync -- "$@"
git submodule update --init --remote --checkout -- "$@"
git submodule status -- "$@"
