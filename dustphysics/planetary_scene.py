"""Native spherical atmosphere adapter using the shared polarized renderer.

A radial atmosphere with a fixed aerosol size distribution and material.
Explicit spectral gas absorption and Rayleigh scattering, particle mass
density, surface reflectance and stellar irradiance. No synthetic defaults,
no atmospheric equilibrium solver, no custom ray marcher.
"""
from math import isfinite, isclose, ulp
from pathlib import Path
import json

from .aerosol import SCHEMA, MAX_POPULATION_BINS, MAX_SPECTRAL_NODES, MAX_OPTICS_INPUT_BYTES, mass_optics, SpectralOptics
from .coupling import MaterialSample
from .imaging import native_polarized_scene, render_stokes, admit_polarized_renderer, CPU_VARIANT, CUDA_VARIANT
from .phase import scattering_components_from_counts
from .scattering import MiePreparation, mie_cross_sections
from .polarization import adaptive_mueller_config
from scripts.source_acquisition import sha256_file, read_bounded_file
from hashlib import sha256
from .stokes_archive import StokesArchive
from .transport import native_float32, native_fraction

MAX_PLANET_SAMPLES=2_000_000_000
MAX_PLANET_STOKES_BYTES=64*1024**3


def _radial_volume(values, radius, top):
    import mitsuba as mi
    stored=native_float32(values,quantity="Radial volume coefficients")
    return mi.load_dict({
        "type": "sphericalcoordsvolume", "rmin": radius/top, "rmax": 1.,
        "to_world": mi.ScalarTransform4f.scale([top]*3),
        "fillmin": 0., "fillmax": 0.,
        "volume": {"type": "gridvolume", "grid": mi.VolumeGrid(stored.reshape(1,1,-1,1)),
                   "filter_type": "nearest", "raw": True},
    })


def _spectral_row(snapshot, optics, index, *, solve=mie_cross_sections):
    import numpy as np
    if snapshot["schema"] != "dustphysics.spherical-scene.v1" or optics["schema"] != SCHEMA:
        raise ValueError("Unsupported physical scene or particle optics contract")
    if optics["closure"] != "independent-homogeneous-spheres-unit-index-host":
        raise ValueError("Require independent homogeneous sphere optics")
    radius, top = snapshot["radius_m"], snapshot["outer_radius_m"]
    if not all(isfinite(v) for v in (radius,top)) or not 0 < radius < top:
        raise ValueError("Invalid planetary radii")
    rho = np.asarray(snapshot["particle_density_kg_m3"], dtype=float)
    row = snapshot["spectral"][index]
    props = optics["spectral"][index]
    sample = MaterialSample(**optics["refractive_index_samples"][index])
    wave = row["wavelength_m"]
    if wave != props["wavelength_m"] or wave != sample.wavelength_m:
        raise ValueError("Require exact particle/atmosphere spectral node alignment")
    gas_a, gas_s = (np.asarray(row[k], dtype=float) for k in ("gas_absorption_m_inv","rayleigh_scattering_m_inv"))
    if (rho.ndim!=1 or not rho.size or rho.size>65536 or gas_a.shape!=rho.shape or gas_s.shape!=rho.shape
            or not all(np.isfinite(v).all() and np.all(v>=0) for v in (rho,gas_a,gas_s))):
        raise ValueError("Require finite nonnegative aligned radial fields")
    a,s = props["absorption_m2_kg"],props["scattering_m2_kg"]
    if np.any(rho>0):
        # Extinction and angular weights must describe the very same size
        # distribution and material, not unrelated externally supplied rows.
        population=optics["population"]
        if not 1<=len(population)<=MAX_POPULATION_BINS:
            raise ValueError("Require bounded explicit particle population")
        counts={item["diameter_m"]:item["number_weight"] for item in population}
        if len(counts)!=len(population):
            raise ValueError("Duplicate planetary particle diameters")
        declared=SpectralOptics(**props)
        (expected,),_,_=mass_optics(counts,optics["material"]["density_kg_m3"],[sample],solve=solve)
        for name in ("absorption_m2_kg","scattering_m2_kg","asymmetry"):
            actual,value=getattr(declared,name),getattr(expected,name)
            if not isclose(actual,value,rel_tol=64*ulp(1.),abs_tol=0.):
                raise ValueError(f"Particle optics disagrees with Mie population: {name}")
    albedo,irradiance = row["surface_reflectance"],row["stellar_irradiance_w_m2_m"]
    if not all(isfinite(v) for v in (a,s,albedo,irradiance)) or min(a,s,irradiance)<0 or not 0<=albedo<=1:
        raise ValueError("Nonphysical spectral coefficients or boundary conditions")
    particle_s = rho*s
    scatter = gas_s+particle_s
    extinction = gas_a+rho*a+scatter
    if not np.isfinite(extinction).all():
        raise ValueError("Nonrepresentable extinction")
    ssa = np.divide(scatter,extinction,out=np.zeros_like(scatter),where=extinction>0)
    particle_weight = np.divide(particle_s,scatter,out=np.zeros_like(scatter),where=scatter>0)
    return row,sample,extinction,native_fraction(ssa,quantity="Radial albedo"),native_fraction(particle_weight,quantity="Radial phase weight")


def spherical_scene(snapshot, optics, index):
    """Construct native spherical geometry and scattering, at one exact wavelength."""
    import mitsuba as mi
    import numpy as np
    # One wavelength's exact-size population fits the existing bounded
    # preparation cache; validation and phase weights share its Mie solves.
    preparation=MiePreparation(max_entries=MAX_POPULATION_BINS,max_phase_bytes=0)
    row,sample,extinction,ssa,weight = _spectral_row(snapshot,optics,index,solve=preparation.cross_sections)
    radius,top = snapshot["radius_m"],snapshot["outer_radius_m"]
    phase = {"type":"rayleigh_polarized"}
    if np.any(weight>0):
        population = optics["population"]
        if not population or len(population)>MAX_POPULATION_BINS:
            raise ValueError("Require bounded explicit particle population")
        counts={b["diameter_m"]:b["number_weight"] for b in population}
        settings=snapshot["angular"]
        if settings["max_intervals"]>65536 or len(counts)*(settings["max_intervals"]+1)*16>4_000_000:
            raise ValueError("Particle phase table budget exceeded")
        mie = adaptive_mueller_config(sample.wavelength_m,scattering_components_from_counts(counts,sample,solve=preparation.cross_sections),
                    settings["initial_intervals"],settings["max_intervals"],settings["tolerance"],
                    time_convention="+")
        phase = {"type":"blendphase","phase_0":phase,"phase_1":mie,
                 "weight":_radial_volume(weight,radius,top)}
    medium = {"type":"eoheterogeneous","sigma_t":_radial_volume(extinction,radius,top),
              "albedo":_radial_volume(ssa,radius,top),"phase":phase}
    camera = snapshot["camera"]
    origin,target,up,direction = (np.asarray(v,dtype=float) for v in
              (camera["origin_m"],camera["target_m"],camera["up"],snapshot["stellar_direction"]))
    if (any(v.shape!=(3,) or not np.isfinite(v).all() for v in (origin,target,up,direction))
            or np.linalg.norm(origin)<=top or np.linalg.norm(np.cross(target-origin,up))==0
            or not np.isclose(np.linalg.norm(direction),1.,rtol=1e-7,atol=0)):
        raise ValueError("Require external camera, nondegenerate view and unit photon direction")
    width,height,spp = (camera[k] for k in ("width","height","spp"))
    if (any(type(v) is not int or v<1 for v in (width,height,spp))
            or width*height>16_777_216 or not 0<camera["fov_deg"]<180):
        raise ValueError("Invalid camera or film budget")
    # Native defaults clip at 10 km, which removes an orbital planet entirely.
    # Enclose the complete atmosphere in the camera depth interval in SI units.
    distance = float(np.linalg.norm(origin))
    near_clip = min(0.01, (distance-top)/2)
    far_clip = 2*(distance+top)
    if not 0 < near_clip < far_clip <= np.finfo(np.float32).max:
        raise ValueError("Camera clipping interval outside native range")
    sensor = {"type":"perspective","near_clip":near_clip,"far_clip":far_clip,"to_world":mi.ScalarTransform4f.look_at(origin=origin.tolist(),
               target=target.tolist(),up=up.tolist()),"fov":camera["fov_deg"],"fov_axis":"x",
               "film":{"type":"hdrfilm","width":width,"height":height,"rfilter":{"type":"box"}},
               "sampler":{"type":"independent","sample_count":spp}}
    objects = {
        "atmosphere_medium":medium,
        "atmosphere":{"type":"sphere","radius":top,"bsdf":{"type":"null"},
                      "interior":{"type":"ref","id":"atmosphere_medium"}},
        "planet":{"type":"sphere","radius":radius,
                  "bsdf":{"type":"diffuse","reflectance":row["surface_reflectance"]},
                  "exterior":{"type":"ref","id":"atmosphere_medium"}},
        "star":{"type":"directional","direction":direction.tolist(),
                "irradiance":row["stellar_irradiance_w_m2_m"]},
    }
    return native_polarized_scene(sensor=sensor,objects=objects,max_depth=-1)


def render_budget(snapshot,wavelength_count,*,max_samples,max_stokes_bytes):
    from math import prod
    camera=snapshot["camera"]
    dimensions=(camera["width"],camera["height"],camera["spp"],wavelength_count)
    if any(type(v) is not int or v<1 for v in (*dimensions,max_samples,max_stokes_bytes)):
        raise ValueError("Require positive integer render budgets and dimensions")
    pixels=dimensions[0]*dimensions[1]
    samples=prod(dimensions)
    stokes_bytes=pixels*wavelength_count*4*8
    if pixels>16_777_216 or samples>max_samples or stokes_bytes>max_stokes_bytes:
        raise ValueError("Aggregate planetary rendering budget exceeded")
    return {"primary_samples":samples,"raw_stokes_bytes":stokes_bytes,
            "max_samples":max_samples,"max_stokes_bytes":max_stokes_bytes}


def render_snapshot(scene_path,optics_path,output,*,variant,seed,wheel=None,wheel_sha256=None,
                    max_samples=MAX_PLANET_SAMPLES,max_stokes_bytes=MAX_PLANET_STOKES_BYTES):
    """Render each physical wavelength into the existing disk-backed Stokes archive."""
    from importlib.metadata import version
    import numpy as np
    if type(seed) is not int or not 0<=seed<2**32:
        raise ValueError("Require explicit unsigned 32-bit seed")
    native_wheel=admit_polarized_renderer(variant,wheel=wheel,wheel_sha256=wheel_sha256)
    scene_raw=read_bounded_file(scene_path,max_bytes=64*1024**2)
    optics_raw=read_bounded_file(optics_path,max_bytes=MAX_OPTICS_INPUT_BYTES)
    scene_digest,optics_digest=(sha256(raw).hexdigest() for raw in (scene_raw,optics_raw))
    snapshot,optics=json.loads(scene_raw),json.loads(optics_raw)
    del scene_raw,optics_raw
    if snapshot.get("optics_sha256") is not None and snapshot["optics_sha256"] != optics_digest:
        raise ValueError("Particle optics differs from the scene fingerprint")
    waves = [r["wavelength_m"] for r in snapshot["spectral"]]
    if (len(waves)<2 or len(waves)>MAX_SPECTRAL_NODES or len(waves)!=len(optics["spectral"])
            or not all(isfinite(w) and w>0 for w in waves)
            or any(a>=b for a,b in zip(waves,waves[1:]))):
        raise ValueError("Require matched increasing spectral grids")
    if len(optics["refractive_index_samples"]) != len(waves):
        raise ValueError("Particle material spectrum differs from the scene grid")
    budget=render_budget(snapshot,len(waves),max_samples=max_samples,max_stokes_bytes=max_stokes_bytes)
    # Validate the entire spectral contract before any native rendering.
    for i in range(len(waves)):
        _spectral_row(snapshot,optics,i)
    output = Path(output)
    output.mkdir(parents=True,exist_ok=False)
    archive = StokesArchive(output)
    for i in range(len(waves)):
        scene = spherical_scene(snapshot,optics,i)
        image = render_stokes(scene,seed=seed,spp=snapshot["camera"]["spp"])
        if not np.isfinite(image).all():
            raise ArithmeticError("Nonfinite native image")
        archive[f"wavelength_{i:04d}"] = image
        del image,scene
    archive.finish()
    report = {"schema":"dustphysics.spherical-render.v1","complete":True,
              "scene_sha256":scene_digest,"optics_sha256":optics_digest,
              "native_variant":variant,"kernel":version("eradiate-mitsuba"),
              "native_wheel":native_wheel,"resource_budget":budget,
              "wavelengths_m":waves,"seed":seed,"spp":snapshot["camera"]["spp"],
              "radiance_units":"W m^-2 sr^-1 m^-1",
              "stokes_sha256":sha256_file(output/"stokes.npz"),
              "scope":"Radial independent scattering, explicit gas and stellar spectra, diffuse sphere; no thermal emission, terrain or clouds"}
    with (output/"report.json").open("x",encoding="utf-8") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    return report


def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("scene","optics","output"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--variant",choices=(CPU_VARIANT,CUDA_VARIANT),required=True)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--max-samples",type=int,default=MAX_PLANET_SAMPLES)
    p.add_argument("--max-stokes-bytes",type=int,default=MAX_PLANET_STOKES_BYTES)
    p.add_argument("--imaging-wheel",type=Path)
    p.add_argument("--imaging-wheel-sha256")
    a=p.parse_args()
    render_snapshot(a.scene,a.optics,a.output,variant=a.variant,seed=a.seed,
                    wheel=a.imaging_wheel,wheel_sha256=a.imaging_wheel_sha256,
                    max_samples=a.max_samples,max_stokes_bytes=a.max_stokes_bytes)


if __name__=="__main__":
    main()
