"""Native monochromatic full-Stokes imaging using the Eradiate kernel.

Scene geometry, illumination, camera and sampling controls are explicit
inputs. The shared spatial-phase model owns extinction, albedo and Mueller
weights; Eradiate owns ray tracing, multiple scattering and sensor bases.
Thermal volume emission requires an explicit source-built native extension.
No calibrated sensor response is implied.
"""
import numpy as np

from .transport import mitsuba_volumes

CPU_VARIANT = "scalar_mono_polarized"
CUDA_VARIANT = "cuda_mono_polarized"


def select_polarized_variant(variant=CPU_VARIANT):
    """Select the exact requested native kernel variant; never fall back."""
    import mitsuba as mi
    if variant not in (CPU_VARIANT, CUDA_VARIANT):
        raise ValueError("Unsupported native polarized renderer variant")
    if variant not in mi.variants():
        raise RuntimeError(f"Requested native variant {variant} is not built")
    mi.set_variant(variant)
    if mi.variant()!=variant:
        raise RuntimeError("Native variant selection disagrees with request")
    return variant


def admit_polarized_renderer(variant, *, wheel=None, wheel_sha256=None):
    """Verify an experimental native installation before choosing its backend."""
    native_wheel=None
    if variant!=CPU_VARIANT or wheel is not None or wheel_sha256 is not None:
        if wheel is None or wheel_sha256 is None:
            raise ValueError("Require reviewed native wheel and SHA-256 for experimental rendering")
        from scripts.verify_native_wheel import verify_wheel
        native_wheel=verify_wheel(wheel,wheel_sha256)
    select_polarized_variant(variant)
    return native_wheel


def native_polarized_scene(*, sensor, objects, max_depth, hide_emitters=False,
                           thermal_emission=False):
    """Shared native scene composition for any supported world geometry."""
    import mitsuba as mi
    if mi.variant() not in (CPU_VARIANT, CUDA_VARIANT):
        raise RuntimeError("Select an explicit Eradiate polarized variant")
    if type(max_depth) is not int or (max_depth != -1 and max_depth < 1):
        raise ValueError("Require explicit positive path depth or -1")
    if {"type", "integrator", "sensor"} & objects.keys():
        raise ValueError("Object names collide with scene components")
    if thermal_emission and hide_emitters:
        raise ValueError("Thermal transport requires visible emitters")
    nested={"type":"eovolpath","max_depth":max_depth,"hide_emitters":hide_emitters}
    if thermal_emission:
        nested["thermal_emission"]=True
    return mi.load_dict({
        "type": "scene",
        "integrator": {"type": "stokes", "meridian_align": False,
                       "nested": nested},
        "sensor": sensor,
        **objects,
    })


def polarized_scene(model, *, sensor, objects, max_depth, hide_emitters=False,
                    tracking=None, thermal_cells=None, thermal_emissivity=None,
                    max_sparse_transfer_bytes=None, sparse_majorant=None):
    """Build a native scene with one finite grid-aligned dust medium.

    Supply native sensor and object dictionaries. Sensor reference is the
    native Stokes sensor transverse basis (meridian alignment disabled).
    The explicit integrator depth -1 enables unrestricted scattering order
    with native Russian roulette; positive depths are diagnostic truncations.
    For a camera inside the dust domain, attach the same medium by reference.
    """
    import mitsuba as mi
    if mi.variant() not in (CPU_VARIANT, CUDA_VARIANT):
        raise RuntimeError("Select an explicit Eradiate polarized variant")
    grid = model.volume.grid
    extent = [n*h for n,h in zip(grid.shape,grid.spacing_m)]
    center = [a+e/2 for a,e in zip(grid.origin_m,extent)]
    transform = mi.ScalarTransform4f
    if {"type","integrator","sensor","dust","dust_medium"} & objects.keys():
        raise ValueError("Object names collide with scene components")
    from .transport import PackedOpticalVolume, make_packed_volume, native_sparse_volume
    packed=isinstance(model.volume,PackedOpticalVolume)
    if sparse_majorant is not None:
        if not packed or max_sparse_transfer_bytes is None:
            raise ValueError("Precomputed sparse majorants require explicit sparse admission")
        if set(sparse_majorant)!={"resolution","max_bytes","max_overlaps"}:
            raise ValueError("Require explicit sparse majorant resolution and budgets")
        if tracking is not None and tuple(tracking["extremum_resolution"])!=(1,1,1):
            raise ValueError("Cannot combine precomputed and ordinary local extrema")
    if (thermal_cells is None)!=(thermal_emissivity is None):
        raise ValueError("Require matched thermal cells and emissivity")
    thermal=thermal_cells is not None
    if packed and max_sparse_transfer_bytes is not None:
        required=max(1,len(model.volume.index.keys))*24
        if type(max_sparse_transfer_bytes) is not int or (3 if thermal else 2)*required>max_sparse_transfer_bytes:
            raise ValueError("Sparse scene transfer budget exceeded")
    volumes=mitsuba_volumes(model.volume,max_sparse_transfer_bytes=max_sparse_transfer_bytes)
    medium={"type":"eoheterogeneous",**volumes,"phase":model.phase}
    if thermal:
        from .transport import make_volume
        from .thermal import native_collision_source_volume
        wavelength=model.volume.wavelength_m
        if packed:
            from .thermal import collision_source_radiances
            # Check both topology and optical arrays; equal values in a
            # different leaf order are not evidence of matched emissivity.
            reference=make_packed_volume(grid,wavelength,thermal_cells,
                                         max_volume_bytes=model.volume.nbytes)
            if any(not np.array_equal(getattr(reference.index,name),getattr(model.volume.index,name))
                   for name in ("levels","offsets","keys")):
                raise ValueError("Thermal leaf topology disagrees with native model")
        else:
            reference=make_volume(grid,wavelength,thermal_cells)
        if (not np.array_equal(reference.extinction,model.volume.extinction) or
                not np.array_equal(reference.albedo,model.volume.albedo)):
            raise ValueError("Thermal optical coefficients disagree with native model")
        medium["has_spectral_extinction"]=False
        if packed:
            sources=collision_source_radiances(thermal_cells,thermal_emissivity,wavelength)
            values=[sources[key] for key in model.volume.index.ordered_leaves()]
            medium["collision_source"]=native_sparse_volume(grid,model.volume.index,values,
                                                            max_transfer_bytes=required)
        else:
            medium["collision_source"]=native_collision_source_volume(
                grid,thermal_cells,thermal_emissivity,wavelength)
    if tracking is not None:
        resolution=tracking["extremum_resolution"]
        if len(resolution)!=3 or any(type(n) is not int or n<1 for n in resolution):
            raise ValueError("Require positive XYZ extremum resolution")
        if packed and tuple(resolution)!=(1,1,1):
            raise ValueError("Sparse local extrema are not qualified")
        medium["use_rrt"]=tracking["use_rrt"]
        if tuple(resolution)!=(1,1,1):
            medium["extremum"]={"type":"extremum_grid",
                "volume":volumes["sigma_t"],"resolution":resolution,
                "to_world":transform.translate(grid.origin_m) @ transform.scale(extent)}
    if sparse_majorant is not None:
        from .transport import native_packed_extremum
        medium["extremum"]=native_packed_extremum(model.volume,volumes["sigma_t"],
            sparse_majorant["resolution"],max_bytes=sparse_majorant["max_bytes"],
            max_overlaps=sparse_majorant["max_overlaps"])
    return native_polarized_scene(sensor=sensor, max_depth=max_depth,
        hide_emitters=hide_emitters, thermal_emission=thermal, objects={
            "dust_medium": medium,
            "dust": {"type": "cube",
                     "to_world": transform.translate(center) @ transform.scale([e/2 for e in extent]),
                     "bsdf": {"type": "null"},
                     "interior": {"type": "ref", "id": "dust_medium"}},
            **objects,
        })



def render_stokes(scene, *, seed, spp):
    """Render and decode the native monochromatic sensor Stokes AOVs (...,4)."""
    import mitsuba as mi
    channels = scene.integrator().aov_names()
    if channels != [f"S{i}.{c}" for i in range(4) for c in "RGB"]:
        raise ValueError("Require native monochromatic Stokes AOV layout")
    result = np.asarray(mi.render(scene,seed=seed,spp=spp))
    stokes = result[..., -len(channels):].reshape(*result.shape[:-1],4,3)
    if not np.all(np.isfinite(stokes)):
        raise ArithmeticError("Nonfinite native Stokes image")
    if not np.allclose(stokes,stokes[..., :1],rtol=1e-5,atol=1e-7):
        raise ArithmeticError("Native monochromatic channels disagree")
    return stokes[...,0].astype(np.float64)


def diffuse_environment(upper_radiance, lower_radiance, *, latitude_pixels):
    """Native continuous environment with upper/lower hemisphere radiance.

    Equal hemispheres use the exact constant emitter. For unequal
    hemispheres the native lat-long map interpolates across the horizon;
    the even latitude resolution is explicit and subject to refinement.
    Mitsuba's map has local +Y at the north pole; rotate it onto world +Z.
    """
    import mitsuba as mi
    if any(not np.isfinite(v) or v < 0 for v in (upper_radiance, lower_radiance)):
        raise ValueError("Require finite nonnegative hemisphere radiances")
    if upper_radiance == lower_radiance:
        return {"type":"constant","radiance":upper_radiance}
    if type(latitude_pixels) is not int or latitude_pixels < 4 or latitude_pixels % 2:
        raise ValueError("Require an even environment-map latitude resolution")
    values = np.empty((latitude_pixels, 2*latitude_pixels, 3), dtype=np.float32)
    values[:latitude_pixels//2] = upper_radiance
    values[latitude_pixels//2:] = lower_radiance
    return {"type":"envmap", "bitmap":mi.Bitmap(values),
            "to_world":mi.ScalarTransform4f.rotate([1,0,0],90)}
