"""Cross-solver benchmark for homogeneous spheres in a lossless host.

Mie theory supplies a reference for discrete-dipole calculations. A passing
comparison is evidence for this sphere only, not a general DDA error bound.
"""
from dataclasses import dataclass
from importlib.metadata import version
from math import fsum, isfinite, pi, ulp
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

@dataclass(frozen=True)
class SphereCase:
    radius_m: float
    wavelength_m: float  # wavelength in the host
    n: float             # relative refractive index
    k: float             # nonnegative relative absorption index

    def __post_init__(self):
        if not all(isfinite(v) and v > 0 for v in (self.radius_m, self.wavelength_m, self.n)):
            raise ValueError("Radius, wavelength and real index must be positive and finite")
        if not isfinite(self.k) or self.k < 0:
            raise ValueError("Absorption index must be finite and nonnegative")

@dataclass(frozen=True)
class Efficiencies:
    extinction: float
    absorption: float
    scattering: float

    def __post_init__(self):
        if not all(isfinite(v) for v in (self.extinction, self.absorption, self.scattering)):
            raise ValueError("Nonfinite solver output")
        if min(self.extinction, self.absorption, self.scattering) < 0:
            raise ValueError("Negative passive solver efficiency")

def mie_observables(case):
    """Efficiencies, mean scattering-angle cosine and optical backscatter efficiency."""
    import miepython
    qext, qsca, qback, g = miepython.efficiencies_mx(complex(case.n, -case.k),
                                               2*pi*case.radius_m/case.wavelength_m)
    qext,qsca=float(qext),float(qsca)
    if not all(isfinite(v) and v>=0 for v in (qext,qsca)):
        raise ValueError("Invalid native Mie efficiencies")
    # Absorption is a subtraction of two upstream binary64 results.
    # At zero/near-zero loss, allow only a bounded representational
    # correction; reject larger passive-energy violations.
    if qext<qsca:
        if qsca-qext>8*ulp(max(qext,qsca)):
            raise ArithmeticError("Native Mie extinction smaller than scattering beyond roundoff")
        qext=qsca
    return Efficiencies(qext,qext-qsca,qsca),float(g),float(qback)

def mie_properties(case):
    eff, g, _ = mie_observables(case)
    return eff, g

def mie_cross_sections(case, *, solve=None):
    """Extinction, absorption, scattering (m²), and asymmetry from one Mie call."""
    eff,g = (mie_properties if solve is None else solve)(case)
    return sphere_cross_sections(case,eff),g


def sphere_cross_sections(case,eff):
    """One geometric-area conversion for upstream sphere efficiencies."""
    area=pi*case.radius_m**2
    cross=(area*eff.extinction,area*eff.absorption,area*eff.scattering)
    if not all(isfinite(v) and v>=0 for v in cross):
        raise ValueError("Invalid sphere cross sections")
    return cross


def population_cross_sections(counts,cross_sections):
    """Compensated sums of number-weighted sphere cross sections (m²)."""
    totals=tuple(fsum(number*cross_sections[size][i] for size,number in counts.items() if number)
                 for i in range(3))
    if not all(isfinite(v) and v>=0 for v in totals):
        raise ValueError("Invalid population cross sections")
    return totals

def mie_sphere(case):
    return mie_properties(case)[0]


class MiePreparation:
    """Bounded exact sphere cache scoped to one acquisition session."""
    def __init__(self, max_entries=256, *, max_phase_bytes=32*1024**2):
        from functools import lru_cache
        from collections import OrderedDict
        if type(max_entries) is not int or max_entries<1:
            raise ValueError("Require positive Mie cache capacity")
        self.properties=lru_cache(maxsize=max_entries)(mie_properties)
        if type(max_phase_bytes) is not int or max_phase_bytes<0:
            raise ValueError("Require nonnegative phase cache byte budget")
        self.max_phase_bytes=max_phase_bytes
        self.phase_bytes=0
        self.phase_hits=0
        self.phase_misses=0
        self.phase_tables=OrderedDict()

    @classmethod
    def for_spectrum(cls, diameter_count, sample_count, *, max_entries=4096):
        """Exact cache capacity for a finite population, with explicit upper bound."""
        if any(type(v) is not int or v<0 for v in (diameter_count,sample_count)) or not sample_count:
            raise ValueError("Require nonnegative diameter count and positive sample count")
        if type(max_entries) is not int or max_entries<1:
            raise ValueError("Require positive cache bound")
        return cls(max_entries=max(1,min(max_entries,diameter_count*sample_count)))

    def sphere(self,case):
        return self.properties(case)[0]

    def cross_sections(self,case):
        return mie_cross_sections(case,solve=self.properties)

    def phase_config(self,case,g,initial_intervals,max_intervals,tolerance,*,time_convention,angular_grid):
        """Cache only immutable host-side table text, never native plugin objects."""
        from .phase import phase_from_weights
        from .polarization import refined_mueller_config, adaptive_mueller_config
        import sys
        key=(case,g,initial_intervals,max_intervals,tolerance,time_convention,angular_grid)
        if key in self.phase_tables:
            self.phase_hits+=1
            self.phase_tables.move_to_end(key)
            return dict(self.phase_tables[key][0])
        self.phase_misses+=1
        weighted=[(case,1.,g)]
        if time_convention is None:
            config=phase_from_weights(case.wavelength_m,weighted,initial_intervals,max_intervals,tolerance).mitsuba_config()
        else:
            build=adaptive_mueller_config if angular_grid=="adaptive" else refined_mueller_config
            config=build(case.wavelength_m,weighted,initial_intervals,max_intervals,tolerance,time_convention=time_convention)
        items=tuple(config.items())
        size=sys.getsizeof(key)+sys.getsizeof(items)+sum(sys.getsizeof(pair)+sum(sys.getsizeof(v) for v in pair) for pair in items)
        if size<=self.max_phase_bytes and self.max_phase_bytes:
            while self.phase_bytes+size>self.max_phase_bytes:
                _,(_,removed)=self.phase_tables.popitem(last=False)
                self.phase_bytes-=removed
            self.phase_tables[key]=(items,size)
            self.phase_bytes+=size
        return config

    def diagnostics(self):
        return {"mie":self.properties.cache_info()._asdict(),"phase_hits":self.phase_hits,
                "phase_misses":self.phase_misses,"phase_payload_bytes":self.phase_bytes,
                "phase_payload_budget":self.max_phase_bytes}

def _read_adda_quantities(path, keys):
    values = {}
    for line in path.read_text().splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip() in keys:
            key = key.strip()
            if key in values:
                raise ValueError(f"Duplicate ADDA result {key}")
            values[key] = float(value)
    if set(values)!=set(keys) or not all(isfinite(v) for v in values.values()):
        raise ValueError("Missing or nonfinite ADDA cross-section quantity")
    return values

def read_adda_efficiencies(path):
    values = _read_adda_quantities(path, {"Qext","Qabs"})
    ext, absorption = values["Qext"], values["Qabs"]
    if ext < 0:
        raise ValueError("Negative ADDA extinction efficiency")
    # ADDA reports Qabs and Qext separately. Permit only the same bounded
    # roundoff allowance used for the subtraction in the Mie reference.
    rounding = 8 * ulp(max(ext, abs(absorption)))
    if absorption < -rounding or absorption - ext > rounding:
        raise ValueError("ADDA absorption is outside the passive range [0, Qext]")
    absorption = min(ext, max(0.0, absorption))
    return Efficiencies(ext, absorption, ext-absorption)

def read_adda_cross_sections(path, *, absorption_roundoff_fraction=0.0):
    """Native ADDA Cext/Cabs/Csca are in µm²; return SI cross sections."""
    values = _read_adda_quantities(path, {"Cext","Cabs","Csca"})
    ext, absorption, scattering = (values[key] for key in ("Cext","Cabs","Csca"))
    if not isfinite(absorption_roundoff_fraction) or not 0 <= absorption_roundoff_fraction < 1:
        raise ValueError("Invalid absorption roundoff budget")
    if ext < 0 or scattering < 0 or absorption < -absorption_roundoff_fraction*ext or absorption - ext > 8*ulp(max(ext, absorption)):
        raise ValueError("Nonphysical ADDA cross sections")
    # Preserve the independently integrated Csca for the caller's energy-budget audit.
    return tuple(v*1e-12 for v in (ext, absorption, scattering))

def run_adda(case, grid, residual_exponent, executable, directory, timeout_seconds, *, shape, options=(), dipole_spacing_m=None, materials=None):
    """Run a native ADDA shape with explicit geometry and retain the complete output."""
    if isinstance(timeout_seconds,bool) or not isfinite(timeout_seconds) or timeout_seconds <= 0:
        raise ValueError("Supply finite positive solver timeout")
    if not isfinite(residual_exponent) or residual_exponent <= 0:
        raise ValueError("Supply positive solver residual exponent")
    if dipole_spacing_m is None:
        if type(grid) is not int or grid < 2 or grid % 2:
            raise ValueError("Supply even grid size")
        sizing = ["-grid",str(grid),"-eq_rad",str(case.radius_m*1e6)]
    else:
        if grid is not None or shape[0]!="read" or not isfinite(dipole_spacing_m) or dipole_spacing_m<=0:
            raise ValueError("Explicit spacing requires file geometry and no additional grid sizing")
        sizing = ["-dpl",str(case.wavelength_m/dipole_spacing_m)]
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    binary = shutil.which(executable)
    if binary is None:
        raise FileNotFoundError(executable)
    binary = str(Path(binary).resolve())
    materials = ((case.n,case.k),) if materials is None else tuple(materials)
    if not materials or any(not isfinite(n) or n<=0 or not isfinite(k) or k<0 for n,k in materials):
        raise ValueError("Require finite passive material indices")
    if len(materials)>1 and shape[0]!="read":
        raise ValueError("Multiple material domains require explicit file geometry")
    material_args = [str(v) for pair in materials for v in pair]
    command = [binary, "-shape", *shape, *sizing, "-lambda", str(case.wavelength_m*1e6),
               "-m", *material_args, "-eps", str(residual_exponent),
               *options, "-dir", "result"]
    (directory/"invocation.json").write_text(json.dumps({
        "command": command, "executable_sha256": hashlib.sha256(Path(binary).read_bytes()).hexdigest()
    }, indent=2))
    with (directory/"stdout.log").open("w") as log:
        subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       check=True, timeout=timeout_seconds)
    return directory/"result"

def adda_sphere(case, grid, residual_exponent, executable, directory, timeout_seconds):
    result = run_adda(case,grid,residual_exponent,executable,directory,timeout_seconds,shape=("sphere",))
    return read_adda_efficiencies(result/"CrossSec-Y")

def discrepancy(actual, reference, atol, rtol):
    """Componentwise absolute + relative error budget; no division by zero."""
    if not all(isfinite(v) and v >= 0 for v in (atol, rtol)) or atol+rtol == 0:
        raise ValueError("Specify a finite nonzero error budget")
    errors = {key: abs(getattr(actual,key)-getattr(reference,key))
              for key in ("extinction","absorption","scattering")}
    passed = all(error <= atol+rtol*abs(getattr(reference,key)) for key,error in errors.items())
    return errors, passed

def benchmark(case, grids, residual_exponent, executable, directory, timeout_seconds, atol, rtol):
    """Refine until two successive grids agree with Mie within the supplied budget.

    Report every attempt. Agreement is empirical, not a convergence proof.
    """
    from dataclasses import asdict
    grids = tuple(grids)
    if len(grids) < 2 or any(g < 2 or g % 2 for g in grids) or any(a >= b for a,b in zip(grids, grids[1:])):
        raise ValueError("Supply at least two strictly increasing even grid sizes")
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    ref = mie_sphere(case)
    discrepancy(ref, ref, atol, rtol)
    report = {"case": asdict(case), "miepython": version("miepython"), "mie": asdict(ref),
              "atol": atol, "rtol": rtol, "attempts": [], "accepted": False}
    prior = False
    for grid in grids:
        result = adda_sphere(case, grid, residual_exponent, executable, directory/f"grid-{grid}", timeout_seconds)
        errors, passed = discrepancy(result, ref, atol, rtol)
        report["attempts"].append({"grid": grid, "efficiencies": asdict(result),
                                   "absolute_errors": errors, "passed": passed})
        report["accepted"] = prior and passed
        (directory/"comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False))
        if report["accepted"]:
            break
        prior = passed
    return report
