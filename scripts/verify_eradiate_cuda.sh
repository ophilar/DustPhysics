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
mkdir "$out"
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
    DUSTPHYSICS_TEST_THERMAL_EMISSION=1 DUSTPHYSICS_TEST_VARIANT="$variant" python -m unittest discover -s integration/eradiate -v \
        2>&1 | tee "$out/$variant.log"
done
printf '%s\n' 'Both native physics test suites passed; archived-scene equivalence and performance are separate gates.' > "$out/PASS"
