#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p evidence
rm -f evidence/PASS
command -v elan >/dev/null || { echo 'Install elan first; see README.' >&2; exit 1; }
# Use the reviewed Mathlib revision declared in lakefile.toml.
revision=$(python3 -c 'import tomllib; print(next(r["rev"] for r in tomllib.load(open("lakefile.toml", "rb"))["require"] if r["name"] == "mathlib"))')
[[ "$revision" =~ ^[0-9a-f]{40}$ ]]
curl --fail --silent --show-error --location "https://raw.githubusercontent.com/leanprover-community/mathlib4/$revision/lean-toolchain" -o lean-toolchain
elan toolchain install "$(cat lean-toolchain)"
lake --version | tee evidence/lake-version.txt
# Resolve the declared immutable revision and check the resulting checkout.
lake update
actual=$(git -C .lake/packages/mathlib rev-parse HEAD)
[[ "$actual" == "$revision" ]] || { echo 'Mathlib checkout differs from the declared revision.' >&2; exit 1; }
cmp lean-toolchain .lake/packages/mathlib/lean-toolchain
lake env lean --version | tee evidence/lean-version.txt
lake exe cache get
cp lake-manifest.json lean-toolchain evidence/
printf '%s\n' "$actual" > evidence/mathlib-commit.txt
sha256sum DustProofObligations.lean lean-toolchain lakefile.toml lake-manifest.json audit.py verify.sh > evidence/input-sha256.txt
lake env lean DustProofObligations.lean 2>&1 | tee evidence/kernel.log
python3 audit.py evidence/kernel.log | tee evidence/axioms.txt
printf 'Kernel invocation succeeded and all required axiom reports passed policy.\n' > evidence/PASS
