#!/usr/bin/env bash
# Run the same native physics acceptance suite on CPU and CUDA.
# Invoke inside the isolated environment containing the reviewed source-built
# Eradiate wheel and platform-audited dependencies. No automatic installation.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 <new-evidence-directory> <reviewed-built-wheel> <reviewed-sha256>" >&2
    exit 2
fi
out=$(realpath -m "$1")
wheel=$(realpath -e "$2")
expected_sha="$3"
# Explicit qualification scope: standard or sparse + standard.
export DUSTPHYSICS_TEST_DYADIC_VOLUME="${DUSTPHYSICS_TEST_DYADIC_VOLUME:-0}"
case "$DUSTPHYSICS_TEST_DYADIC_VOLUME" in
    0|1) ;;
    *) echo "Invalid DUSTPHYSICS_TEST_DYADIC_VOLUME (require 0 or 1)" >&2; exit 2 ;;
esac
mkdir "$out"
printf '%s\n' "$DUSTPHYSICS_TEST_DYADIC_VOLUME" > "$out/dyadic-volume-requested.txt"
cd "$(dirname "$0")/.."
nvidia-smi --query-gpu=name,uuid,driver_version,memory.total --format=csv > "$out/gpu.csv"
python -m scripts.verify_native_wheel "$wheel" "$expected_sha" > "$out/wheel-verification.json"
python - <<'PY' > "$out/native-environment.json"
import json
import sys
from importlib.metadata import version
import mitsuba as mi
import drjit as dr
from dustphysics.imaging import CPU_VARIANT, CUDA_VARIANT
if version("eradiate-mitsuba")!="0.6.0" or version("drjit")!="1.5.0":
    raise RuntimeError("Require the reviewed Eradiate 0.6.0 and Dr.Jit 1.5.0")
if not {CPU_VARIANT,CUDA_VARIANT} <= set(mi.variants()):
    raise RuntimeError("The native CUDA candidate and CPU reference must both be built")
if not dr.has_backend(dr.JitBackend.CUDA):
    raise RuntimeError("No Dr.Jit CUDA backend available")
print(json.dumps({"python":sys.version,"kernel":version("eradiate-mitsuba"),
                  "drjit":version("drjit"),"variants":mi.variants()},indent=2))
PY
git rev-parse HEAD > "$out/dustphysics-commit.txt"
for variant in scalar_mono_polarized cuda_mono_polarized; do
    DUSTPHYSICS_TEST_THERMAL_EMISSION=1 DUSTPHYSICS_TEST_VARIANT="$variant" python - <<'PY' 2>&1 | tee "$out/$variant.log"
import os
import unittest

suite = unittest.defaultTestLoader.discover("integration/eradiate")
result = unittest.TextTestRunner(verbosity=2).run(suite)
if not result.wasSuccessful():
    raise SystemExit(1)
if os.environ["DUSTPHYSICS_TEST_DYADIC_VOLUME"] == "1":
    sparse_modules = ("test_dyadic_volume.", "test_sparse_scene.")
    skipped = [test.id() for test, _ in result.skipped
               if test.id().startswith(sparse_modules)]
    if skipped:
        raise RuntimeError(f"Requested sparse tests were skipped: {skipped}")
PY
done
if [[ "$DUSTPHYSICS_TEST_DYADIC_VOLUME" == 1 ]]; then
    printf '%s\n' 'CPU and CUDA standard + sparse native acceptance tests passed.' > "$out/PASS"
else
    printf '%s\n' 'CPU and CUDA standard native acceptance tests passed; sparse tests not requested.' > "$out/PASS"
fi
printf '%s\n' 'Archived-scene equivalence and performance are separate gates.' >> "$out/PASS"
