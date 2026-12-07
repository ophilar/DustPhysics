#!/usr/bin/env bash
# Experimental native kernel build; use an isolated, audited Python 3.12
# build environment with reviewed scikit-build-core, nanobind 2.14.0,
# drjit 1.5.0, typing_extensions and setuptools-scm, CMake/Ninja/compiler.
set -euo pipefail
if [[ $# != 3 || ! "$3" =~ ^[1-9][0-9]*$ ]]; then
    echo "Usage: $0 <reviewed-source-checkout> <new-wheel-output-directory> <parallel-jobs>" >&2
    exit 2
fi
src=$(realpath -e "$1")
out=$(realpath -m "$2")
jobs=$3
revision=a45f3a6b486f01b7f802ff3c9b55590b960bf6aa
[[ "$(git -C "$src" rev-parse HEAD)" == "$revision" ]]
[[ -z "$(git -C "$src" status --porcelain --untracked-files=all)" ]]
[[ ! -e "$src/build" ]]
# The operator initializes the reviewed recursive gitlinks first.
status=$(git -C "$src" submodule status --recursive)
[[ -n "$status" ]]
if grep -qE '^[-+U]' <<< "$status"; then
    echo "Initialize exact recursive submodule revisions first" >&2
    exit 1
fi
python -c 'import sys,importlib.metadata as m; sys.exit(0 if sys.version_info[:2]==(3,12) and m.version("drjit")=="1.5.0" and m.version("nanobind")=="2.14.0" else "Require Python 3.12 and reviewed Dr.Jit/nanobind versions")'
mkdir "$out"
printf '%s\n' "$revision" > "$out/source-commit.txt"
printf '%s\n' "$status" > "$out/submodules.txt"
# No build isolation, dependency download, or automatic compiler fallback.
CMAKE_BUILD_PARALLEL_LEVEL="$jobs" python -m pip wheel --no-deps --no-build-isolation \
    --no-index --config-settings=cmake.define.MI_DEFAULT_VARIANTS=scalar_rgb,scalar_mono_polarized,cuda_mono_polarized \
    --wheel-dir "$out" "$src" 2>&1 | tee "$out/build.log"
(cd "$out" && sha256sum ./*.whl > wheel-sha256.txt)
