"""Fail closed when an expected Lean axiom report is missing or unexpected."""
import re
import sys
from pathlib import Path

EXPECTED = {"DustProofObligations." + n for n in (
    "pivot_weights_nonnegative", "pivot_count", "pivot_mass",
    "pivot_quadratic_bias", "coalescence_mass", "coalescence_rayleigh",
    "pivot_quadratic_bias_bound", "aggregate_count", "aggregate_mass",
    "positive_population_step", "coherent_pair_bound", "blend_normalization", "blend_moment", "blend_error_bound", "aggregate_optical_balance",
    "mass_fraction_reconstruction", "cloud_mass_reconstruction", "cloud_solid_fraction", "population_volume_scaling", "population_optics_scaling", "optical_depth_nonnegative", "direct_transmission_bounds", "direct_transmission_composition", "direct_transmission_monotone")}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

def audit(log):
    seen = {}
    pattern = re.compile(r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)")
    for name, ax in pattern.findall(log):
        if name not in EXPECTED:
            continue
        if name in seen:
            raise ValueError(f"Duplicate axiom report: {name}")
        seen[name] = {a.strip() for a in ax.split(',') if a.strip()}
    if set(seen) != EXPECTED:
        raise ValueError(f"Missing axiom reports: {sorted(EXPECTED - set(seen))}")
    for name, axioms in sorted(seen.items()):
        if axioms - ALLOWED:
            raise ValueError(f"{name}: disallowed axioms {sorted(axioms - ALLOWED)}")
        print(f"{name}: {sorted(axioms)}")
    print(f"PASS: {len(EXPECTED)} expected transitive axiom reports; standard axioms only")

if __name__ == '__main__':
    audit(Path(sys.argv[1]).read_text())
