#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p evidence
rm -f evidence/PASS
command -v lake >/dev/null || { echo 'Install elan first; see README.' >&2; exit 1; }
lake --version | tee evidence/lake-version.txt
if [[ ! -f lake-manifest.json ]]; then lake update; fi
lake env lean --version | tee evidence/lean-version.txt
lake exe cache get
cp lake-manifest.json evidence/lake-manifest.json
git -C .lake/packages/mathlib rev-parse HEAD | tee evidence/mathlib-commit.txt
sha256sum DustProofObligations.lean lean-toolchain lakefile.toml lake-manifest.json audit.py verify.sh > evidence/input-sha256.txt
lake env lean DustProofObligations.lean 2>&1 | tee evidence/kernel.log
python3 audit.py evidence/kernel.log | tee evidence/axioms.txt
printf 'Kernel invocation succeeded and all six axiom reports passed policy.\n' > evidence/PASS
