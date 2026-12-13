"""Optional SOCRATES native spectral averaging of DustPhysics aerosol optics.

Use a selected scatter_average_90 executable. Native band averaging, not a
new radiation solver. The single-scattering file uses the documented dry
aerosol type 6 format; the reference volume fraction is a normalization only.
"""
from math import isfinite
from pathlib import Path
from scripts.source_acquisition import sha256_file as fingerprint, read_bounded_file
import json
import re
import shutil
import subprocess

from .aerosol import SCHEMA, SpectralOptics

REFERENCE_VOLUME_FRACTION = 1e-9
# SOCRATES make_block_11 divides type-2 coefficients by volume fraction * 1000.
# This is a conventional normalization, not the physical material density.
AGNI_DUST_REFERENCE_DENSITY = 1000.0
BAND_SCHEMA = "dustphysics.socrates-bands.v1"


def spectral_bands(path):
    text = read_bounded_file(path,max_bytes=64*1024**2).decode("ascii")
    match = re.search(r"(?m)^\*BLOCK:\s*TYPE\s*=\s*1\s*:.*?\n([\s\S]*?)^\*END", text)
    if not match:
        raise ValueError("Missing SOCRATES wavelength band block")
    rows = []
    for line in match[1].splitlines():
        fields = line.split()
        if len(fields) == 3 and fields[0].isdigit():
            index, low, high = int(fields[0]), float(fields[1]), float(fields[2])
            if index != len(rows) + 1 or not (isfinite(low) and isfinite(high) and 0 < low < high):
                raise ValueError("Invalid SOCRATES wavelength band")
            rows.append((low, high))
    if not rows:
        raise ValueError("No SOCRATES wavelength bands")
    return rows


def read_optics(path):
    report = json.loads(read_bounded_file(path,max_bytes=16*1024**2).decode("utf-8"))
    if report["schema"] != SCHEMA or report["closure"] != "independent-homogeneous-spheres-unit-index-host":
        raise ValueError("Unsupported aerosol optics contract")
    rows = tuple(SpectralOptics(**row) for row in report["spectral"])
    if len(rows) < 2 or any(a.wavelength_m >= b.wavelength_m for a, b in zip(rows, rows[1:])):
        raise ValueError("Invalid spectral grid")
    return report, rows


def write_mon(path, report, rows, *, reference_density=None):
    rho = float(report["material"]["density_kg_m3"])
    volume = float(report["mean_particle_volume_m3"])
    radius = float(report["effective_radius_m"])
    if not all(isfinite(x) and x > 0 for x in (rho, volume, radius)):
        raise ValueError("Invalid particle normalization")
    fraction = REFERENCE_VOLUME_FRACTION
    density = fraction * (rho if reference_density is None else reference_density)
    number = fraction / volume
    if not all(isfinite(x) and x > 0 for x in (density, number)):
        raise ValueError("Invalid reference number/mass density")
    header = ("\n*FILE TYPE =     6\n\n"
              "                Single scattering parameters.\n\n\n"
              "Scattering algorithm =     1   (Full Mie scattering calculation         )\n"
              "Scattering type      =     1   (Aerosol             )\n"
              "Component            =     2   (Dust-like           )\n\n"
              f"Number density   = {number:12.5E} m-3\n"
              f"Effective radius = {radius:12.5E} m\n"
              f"Volume fraction  = {fraction:12.5E}\n\n"
              "    Wavelength (m)      Absorption (m-1)    Scattering (m-1)     Moments of pf\n")
    with Path(path).open("x", encoding="ascii") as stream:
        stream.write(header)
        for row in rows:
            values = (row.wavelength_m, density * row.absorption_m2_kg,
                      density * row.scattering_m2_kg, row.asymmetry)
            if not all(isfinite(x) for x in values):
                raise ValueError("Nonrepresentable monochromatic coefficient")
            stream.write("".join(f"    {v:16.9E}" for v in values) + "\n")
        # One blank record ends the block; the next read must encounter EOF.
        stream.write("\n")
    return density


def read_averages(path, bands, mass_density):
    result = []
    for line in read_bounded_file(path,max_bytes=64*1024**2).decode("ascii").splitlines():
        fields = line.split()
        if len(fields) != 4 or not fields[0].isdigit():
            continue
        index = int(fields[0])
        if index != len(result) + 1 or index > len(bands):
            raise ValueError("Unexpected SOCRATES band index")
        a, s, g = map(float, fields[1:])
        if not all(isfinite(v) for v in (a, s, g)) or min(a, s) < 0 or not -1 <= g <= 1:
            raise ValueError("Invalid native band coefficients")
        low, high = bands[index - 1]
        result.append({"band": index, "wavelength_min_m": low, "wavelength_max_m": high,
                       "absorption_m2_kg": a / mass_density, "scattering_m2_kg": s / mass_density,
                       "asymmetry": g if s else 0.0})
    if len(result) != len(bands):
        raise ValueError("Incomplete SOCRATES band output")
    return result


def average(optics, spectrum, executable, output, *, weighting, temperature_k=None,
            solar_spectrum=None, timeout_seconds):
    if not isfinite(timeout_seconds) or timeout_seconds <= 0:
        raise ValueError("Require positive native timeout")
    report, rows = read_optics(optics)
    bands = spectral_bands(spectrum)
    if rows[0].wavelength_m > min(b[0] for b in bands) or rows[-1].wavelength_m < max(b[1] for b in bands):
        raise ValueError("Aerosol wavelengths do not cover all native bands")
    weight = {"planck": "1", "dplanck": "2", "solar": "3", "uniform": "4"}[weighting]
    if weighting in ("planck", "dplanck"):
        if temperature_k is None or not isfinite(temperature_k) or temperature_k <= 0 or solar_spectrum is not None:
            raise ValueError("Require explicit Planck weighting temperature")
        extra = [str(temperature_k)]
    elif weighting == "solar":
        if solar_spectrum is None or temperature_k is not None:
            raise ValueError("Require explicit solar weighting spectrum")
        extra = ["solar.dat"]
    else:
        if temperature_k is not None or solar_spectrum is not None:
            raise ValueError("Uniform weighting takes no additional inputs")
        extra = []
    binary = Path(executable).resolve(strict=True)
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    try:
        shutil.copyfile(spectrum, output / "spectrum.sf")
        companion = Path(str(spectrum) + "_k")
        if companion.is_file():
            shutil.copyfile(companion, output / "spectrum.sf_k")
        if solar_spectrum is not None:
            shutil.copyfile(solar_spectrum, output / "solar.dat")
        density = write_mon(output / "aerosol.mon", report, rows)
        write_mon(output / "dust.mon", report, rows, reference_density=AGNI_DUST_REFERENCE_DENSITY)
        # Native interactive protocol, thin weighting, no filter, one phase moment,
        # no fitting. Avoid upstream shell wrapper's predictable /tmp files.
        command_input = "\n".join(["spectrum.sf", "aerosol.mon", weight, *extra,
                                   "1", "n", "y", "averaged.dat", "1", "n", ""])
        with (output / "native.log").open("w") as log:
            process = subprocess.run([str(binary)], input=command_input, text=True, cwd=output,
                                     stdout=log, stderr=subprocess.STDOUT, check=False, timeout=timeout_seconds)
        if process.returncode or not (output / "averaged.dat").is_file() or not (output / "averaged.dat").stat().st_size:
            diagnostic = (output / "native.log").read_text(errors="replace")[-4000:]
            raise RuntimeError(f"SOCRATES failed (exit {process.returncode}); native diagnostic:\n{diagnostic}")
        result = {"schema": BAND_SCHEMA, "optics_sha256": fingerprint(optics),
                  "spectrum_sha256": fingerprint(output / "spectrum.sf"),
                  "spectrum_k_sha256": fingerprint(output / "spectrum.sf_k") if companion.is_file() else None,
                  "executable_sha256": fingerprint(binary), "weighting": weighting,
                  "agni_mon_sha256": fingerprint(output / "dust.mon"),
                  "agni_reference_density_kg_m3": AGNI_DUST_REFERENCE_DENSITY,
                  "wavelength_coverage_m": [rows[0].wavelength_m, rows[-1].wavelength_m],
                  "temperature_k": temperature_k,
                  "solar_sha256": fingerprint(output / "solar.dat") if solar_spectrum else None,
                  "bands": read_averages(output / "averaged.dat", bands, density)}
        with (output / "bands.json").open("x") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
    except BaseException:
        shutil.rmtree(output)
        raise
    return result


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("optics", "spectrum", "executable", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--weighting", choices=["uniform", "solar", "planck", "dplanck"], required=True)
    parser.add_argument("--temperature-k", type=float)
    parser.add_argument("--solar-spectrum", type=Path)
    parser.add_argument("--timeout-seconds", type=float, required=True)
    args = parser.parse_args()
    average(args.optics, args.spectrum, args.executable, args.output, weighting=args.weighting,
            temperature_k=args.temperature_k, solar_spectrum=args.solar_spectrum,
            timeout_seconds=args.timeout_seconds)


if __name__ == "__main__":
    main()
