"""Native ExoPlaSim two-shortwave-band aerosol input (Cohen et al. 2024).

Single-radius homogeneous spheres; explicit native stellar spectral pair.
Band definitions and backscatter conversion follow Cohen et al. (2024), arXiv:2307.10931
and https://exoplasim.readthedocs.io/en/latest/aeromod.html.
"""
from math import isfinite, pi
from pathlib import Path
import json

from .material_data import TabulatedMaterial
from .scattering import SphereCase, mie_observables
from .socrates import fingerprint

BANDS_UM = ((0.3, 0.75), (0.75, 14.0))


def export_exoplasim(material_path, star, radius_m, density_kg_m3, output):
    import numpy as np
    if not all(isfinite(v) and v > 0 for v in (radius_m, density_kg_m3)):
        raise ValueError("Require physical radius and density")
    star = Path(star)
    if star.suffix != ".dat":
        raise ValueError("Require native ExoPlaSim .dat spectrum")
    hr = star.with_name(star.stem + "_hr.dat")
    star_hash = fingerprint(star)
    hr_hash = fingerprint(hr)
    raw = np.loadtxt(hr, skiprows=1)
    if (raw.ndim != 2 or raw.shape[1] != 2 or not np.isfinite(raw).all()
            or np.any(np.diff(raw[:, 0]) <= 0) or np.any(raw[:, 1] < 0)
            or raw[0, 0] > BANDS_UM[0][0] or raw[-1, 0] < BANDS_UM[-1][1]):
        raise ValueError("Require ordered nonnegative stellar spectrum covering both bands")
    material = TabulatedMaterial.from_yaml(material_path)
    constants = []
    # Use native high-resolution wavelengths and material knots, including exact band edges.
    knots = np.array([r[0] * 1e6 for r in material.rows])
    for lo, hi in BANDS_UM:
        grid = np.unique(np.r_[lo, raw[(raw[:,0]>lo)&(raw[:,0]<hi),0],
                               knots[(knots>lo)&(knots<hi)], hi])
        flux = np.interp(grid, raw[:,0], raw[:,1])
        rows = []
        for wavelength in grid:
            sample = material.sample(float(wavelength)*1e-6)
            eff, g, back = mie_observables(SphereCase(radius_m, sample.wavelength_m, sample.n, sample.k))
            if not isfinite(back) or back < 0 or not isfinite(g) or not -1 <= g <= 1:
                raise ValueError("Invalid native scattering moments")
            rows.append((eff.extinction, eff.scattering, back/(4*pi), eff.scattering*g))
        weight = np.trapezoid(flux, grid)
        if weight <= 0:
            raise ValueError("No positive stellar energy in a band")
        ext, sca, back, moment = np.trapezoid(np.asarray(rows)*flux[:,None], grid, axis=0)/weight
        # Native radmod divides by scattering and by (1-SSA). Reject singular regimes.
        if not 0 < sca < ext or not 0 <= back <= sca:
            raise ValueError("ExoPlaSim requires absorbing, scattering nonsingular aerosol optics")
        constants.extend(map(float, (ext, sca, back, moment/sca)))
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    data = out / "dustphysics.dat"
    data.write_text("Constants\n" + "\n".join(format(v, ".17g") for v in constants) + "\n", encoding="ascii")
    report = {"schema": "dustphysics.exoplasim-aerosol.v1", "radius_m": radius_m,
              "density_kg_m3": density_kg_m3, "material_sha256": material.source_sha256,
              "material_reference": material.reference, "star_sha256": star_hash,
              "star_hr_sha256": hr_hash, "constants_sha256": fingerprint(data),
              "bands_um": BANDS_UM, "backscatter_convention": "Mie Qback/(4*pi)",
              "constants": constants}
    (out / "manifest.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


def main():
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("material", "star", "output"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--radius-m", type=float, required=True)
    p.add_argument("--density-kg-m3", type=float, required=True)
    a = p.parse_args()
    export_exoplasim(a.material, a.star, a.radius_m, a.density_kg_m3, a.output)


if __name__ == "__main__":
    main()
