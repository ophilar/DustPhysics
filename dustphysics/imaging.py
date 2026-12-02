"""Native monochromatic full-Stokes imaging using the Eradiate kernel.

Scene geometry, illumination, camera and sampling controls are explicit
inputs. The shared spatial-phase model owns extinction, albedo and Mueller
weights; Eradiate owns ray tracing, multiple scattering and sensor bases.
No thermal volume emission or calibrated sensor response is implied.
"""
import numpy as np

from .transport import mitsuba_volumes


def polarized_scene(model, *, sensor, objects, max_depth):
    """Build a native scene with one finite grid-aligned dust medium.

    Supply native sensor and object dictionaries. Sensor reference is the
    native Stokes sensor transverse basis (meridian alignment disabled).
    The explicit integrator depth -1 enables unrestricted scattering order
    with native Russian roulette; positive depths are diagnostic truncations.
    For a camera inside the dust domain, attach the same medium by reference.
    """
    import mitsuba as mi
    if mi.variant() != "scalar_mono_polarized":
        raise RuntimeError("Select the Eradiate scalar_mono_polarized variant")
    grid = model.volume.grid
    extent = [n*h for n,h in zip(grid.shape,grid.spacing_m)]
    center = [a+e/2 for a,e in zip(grid.origin_m,extent)]
    transform = mi.ScalarTransform4f
    if {"type","integrator","sensor","dust","dust_medium"} & objects.keys():
        raise ValueError("Object names collide with scene components")
    return mi.load_dict({
        "type":"scene",
        "integrator":{"type":"stokes","meridian_align":False,
                      "nested":{"type":"eovolpath","max_depth":max_depth}},
        "dust_medium":{"type":"eoheterogeneous",
                       **mitsuba_volumes(model.volume),"phase":model.phase},
        "dust":{"type":"cube",
                "to_world":transform.translate(center) @ transform.scale([e/2 for e in extent]),
                "bsdf":{"type":"null"},
                "interior":{"type":"ref","id":"dust_medium"}},
        "sensor":sensor,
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


def diffuse_directional_emitters(upper_radiance, lower_radiance, *, zenith_nodes, azimuth_nodes):
    """Discretize unpolarized hemispheric radiance into native delta sources.

    Gauss-Legendre integration in absolute zenith cosine and uniform
    azimuth give each source its radiance times solid-angle weight.
    Directions are propagation vectors (negative z for the upper sky).
    Directional emitters isolate scattered light from direct background.
    Angular convergence is an experiment requirement.
    """
    from math import pi
    if any(not np.isfinite(v) or v < 0 for v in (upper_radiance, lower_radiance)):
        raise ValueError("Require finite nonnegative hemisphere radiances")
    if type(zenith_nodes) is not int or zenith_nodes < 1 or type(azimuth_nodes) is not int or azimuth_nodes < 4:
        raise ValueError("Require positive zenith and at least four azimuth nodes")
    nodes, weights = np.polynomial.legendre.leggauss(zenith_nodes)
    mu, weights = (nodes + 1) / 2, weights / 2
    phi = 2 * pi * np.arange(azimuth_nodes) / azimuth_nodes
    sources = {}
    for label, sign, radiance in (("sky", -1, upper_radiance), ("ground", 1, lower_radiance)):
        if radiance == 0:
            continue
        for i, (z, w) in enumerate(zip(mu, weights)):
            radial = np.sqrt(1 - z*z)
            for j, angle in enumerate(phi):
                sources[f"{label}_{i}_{j}"] = {
                    "type": "directional",
                    "direction": [float(radial*np.cos(angle)), float(radial*np.sin(angle)), float(sign*z)],
                    "irradiance": float(radiance*w*2*pi/azimuth_nodes),
                }
    return sources
