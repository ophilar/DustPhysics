#!/usr/bin/env bash
# Experimental native kernel build in a fresh hash-locked Linux environment.
set -euo pipefail
if [[ $# != 3 || ! "$3" =~ ^[1-9][0-9]*$ ]]; then
    echo "Usage: $0 <reviewed-source-checkout> <new-wheel-output-directory> <parallel-jobs>" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
src=$(realpath -e "$1")
out=$(realpath -m "$2")
jobs=$3
read -r revision < "$root/locks/eradiate-source.txt"
[[ "$revision" =~ ^[0-9a-f]{40}$ ]]
[[ "$(git -C "$src" rev-parse HEAD)" == "$revision" ]]
[[ -z "$(git -C "$src" status --porcelain --untracked-files=all --ignored)" ]]
git -C "$src" submodule foreach --recursive 'test -z "$(git status --porcelain --untracked-files=all --ignored)"'
[[ ! -e "$src/build" ]]
# The operator initializes the reviewed recursive gitlinks first.
status=$(git -C "$src" submodule status --recursive)
[[ -n "$status" ]]
if grep -qE '^[-+U]' <<< "$status"; then
    echo "Initialize exact recursive submodule revisions first" >&2
    exit 1
fi
python -c 'import sys,platform; sys.exit(0 if sys.version_info[:2]==(3,12) and platform.system()=="Linux" and platform.machine()=="x86_64" else "Require Linux x86_64 and Python 3.12")'
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -m venv "$tmp/build-env"
export PATH="$tmp/build-env/bin:$PATH"
python -m pip install --require-hashes --only-binary=:all: -r "$root/locks/eradiate-build.txt"
python -m pip check
mkdir "$out"
# Reviewed compatibility patch: preserve CPU analytical rectangle, reject its unsupported CUDA use.
patch="$root/patches/eradiate-arectangle-cuda.patch"
git -C "$src" apply --check "$patch"
git -C "$src" apply "$patch"
sha256sum "$patch" > "$out/source-patch-sha256.txt"
patch="$root/patches/eradiate-thermal-emission.patch"
git -C "$src" apply --check "$patch"
git -C "$src" apply "$patch"
sha256sum "$patch" >> "$out/source-patch-sha256.txt"
# Opt-in sparse plugin candidate; the default thermal build remains unchanged.
case "${DUSTPHYSICS_BUILD_DYADIC_VOLUME:-0}" in
    0) ;;
    1)
        patch="$root/patches/eradiate-dyadic-volume.patch"
        git -C "$src" apply --check "$patch"
        git -C "$src" apply "$patch"
        sha256sum "$patch" >> "$out/source-patch-sha256.txt"
        ;;
    *) echo "Invalid DUSTPHYSICS_BUILD_DYADIC_VOLUME" >&2; exit 2 ;;
esac
git -C "$src" diff --check
printf '%s\n' "$revision" > "$out/source-commit.txt"
printf '%s\n' "$status" > "$out/submodules.txt"
sha256sum "$root/locks/eradiate-build.txt" > "$out/build-lock-sha256.txt"
python -m pip freeze --all > "$out/build-packages.txt"
cmake --version > "$out/cmake-version.txt"
ninja --version > "$out/ninja-version.txt"
"${CC:-cc}" --version > "$out/compiler-version.txt"
# Non-AD CUDA JIT loops still reference drjit-extra (ad_call, ad_var_*).
# Eradiate links that library only when MI_ENABLE_AUTODIFF is enabled.
# Keep the existing non-AD renderer variant and strict undefined-symbol checks.
# No build isolation, dependency download, or automatic compiler fallback.
CMAKE_BUILD_PARALLEL_LEVEL="$jobs" python -m pip wheel --no-deps --no-build-isolation \
    --no-index --config-settings=cmake.define.FETCHCONTENT_FULLY_DISCONNECTED=ON \
    --config-settings=cmake.define.MI_ENABLE_AUTODIFF=ON \
    --config-settings=cmake.define.MI_DEFAULT_VARIANTS=scalar_rgb,scalar_mono_polarized,cuda_mono_polarized \
    --wheel-dir "$out" "$src" 2>&1 | tee "$out/build.log"
(cd "$out" && sha256sum ./*.whl > wheel-sha256.txt)
