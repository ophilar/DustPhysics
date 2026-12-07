"""Native observer and actual EXR/PNG conversion with synthetic radiance."""
import json
import tempfile
import unittest
from pathlib import Path
from importlib.metadata import version
import numpy as np
from dustphysics.cinematic_color import observer_weights,render_color
from dustphysics.imaging import select_polarized_variant,CPU_VARIANT
from dustphysics.socrates import fingerprint


class CinematicColorTests(unittest.TestCase):
    def test_native_color_conversion(self):
        select_polarized_variant(CPU_VARIANT)
        waves=np.arange(360.,831.,5.)*1e-9
        weights=observer_weights(waves)
        # Independent exact integral of the native piecewise-linear CIE table.
        # The kernel normalization constant is approximate, not this integral.
        import mitsuba as mi
        ybar=np.asarray([float(mi.cie1931_y(float(w*1e9))) for w in waves])
        expected=683*np.trapezoid(ybar,waves)
        self.assertAlmostEqual(weights[:,1].sum(),expected,delta=1e-10)
        with self.assertRaises(ValueError):
            observer_weights(waves[::2])
        with self.assertRaises(ValueError):
            observer_weights(waves[1:])
        with self.assertRaises(ValueError):
            observer_weights(waves,max_gap_nm=4.)
        import mitsuba as mi
        d65=np.asarray([float(mi.cie_d65(float(w*1e9))) for w in waves])
        xyz=d65@weights
        rgb=np.asarray(mi.xyz_to_srgb(mi.Color3f(*xyz)),dtype=float).reshape(3)
        np.testing.assert_allclose(rgb/rgb[1],np.ones(3),rtol=.01)
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            frame=np.zeros((2,2,4))
            frame[...,0]=1e6
            np.savez(root/"stokes.npz",**{f"wavelength_{i:04d}":frame for i in range(len(waves))})
            (root/"report.json").write_text(json.dumps({
                "schema":"dustphysics.spherical-render.v1","complete":True,
                "radiance_units":"W m^-2 sr^-1 m^-1","kernel":version("eradiate-mitsuba"),
                "stokes_sha256":fingerprint(root/"stokes.npz"),"wavelengths_m":waves.tolist()}))
            out=root/"color"
            render_color(root,out,exposure=.01,max_frame_bytes=4096)
            xyz=np.load(out/"xyz.npy",allow_pickle=False)
            self.assertAlmostEqual(float(xyz[0,0,1]),expected*1e6,delta=.02)
            self.assertTrue((out/"linear_rgb.exr").is_file())
            self.assertTrue((out/"preview.png").read_bytes().startswith(b"\x89PNG"))


    def test_end_to_end_native_planet_color(self):
        """An actual native orbit image at planetary scale, synthetic admission only."""
        from dustphysics.aerosol import export_optics
        from dustphysics.coupling import MaterialSample
        from dustphysics.planetary_scene import render_snapshot
        waves=np.arange(360.,831.,5.)*1e-9
        radius=6_371_000.
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            optics=root/"optics.json"
            export_optics(optics,counts={1e-7:1.},density_kg_m3=2500.,
                          spectrum=tuple(MaterialSample(float(w),1.5,.01) for w in waves),
                          material_sha256="a"*64,material_reference="Synthetic admission only")
            scene=root/"scene.json"
            scene.write_text(json.dumps({
                "schema":"dustphysics.spherical-scene.v1",
                "radius_m":radius,"outer_radius_m":radius+100_000.,
                "optics_sha256":fingerprint(optics),"particle_density_kg_m3":[0.,0.],
                "spectral":[{"wavelength_m":float(w),"gas_absorption_m_inv":[0.,0.],
                    "rayleigh_scattering_m_inv":[0.,0.],"surface_reflectance":.3,
                    "stellar_irradiance_w_m2_m":1e6} for w in waves],
                "camera":{"origin_m":[0.,0.,3*radius],"target_m":[0.,0.,0.],
                          "up":[0.,1.,0.],"width":1,"height":1,"spp":128,"fov_deg":.1},
                "stellar_direction":[0.,0.,-1.]}))
            run=root/"render"
            render_snapshot(scene,optics,run,variant=CPU_VARIANT,seed=42)
            out=root/"display"
            render_color(run,out,exposure=.01,max_frame_bytes=4096)
            xyz=np.load(out/"xyz.npy",allow_pickle=False)
            import mitsuba as mi
            ybar=np.asarray([float(mi.cie1931_y(float(w*1e9))) for w in waves])
            expected=.3/np.pi*683*1e6*np.trapezoid(ybar,waves)
            self.assertAlmostEqual(float(xyz[0,0,1]),expected,delta=.2)
            self.assertTrue((out/"preview.png").is_file())
