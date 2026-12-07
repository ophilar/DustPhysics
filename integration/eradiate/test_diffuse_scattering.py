"""Independent optically thin controls for native source-separated Stokes transport."""
import unittest
from math import exp, pi, sqrt
from types import SimpleNamespace

import mitsuba as mi
import numpy as np
from dustphysics.coupling import BulkOptics, UniformGrid, MaterialSample, Parcel
from dustphysics.imaging import (polarized_scene, render_stokes, diffuse_environment,
                                 select_polarized_variant, CPU_VARIANT)
from dustphysics.polarization import mueller_mixture
from dustphysics.transport import make_volume


class DiffuseScatteringTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from os import environ
        select_polarized_variant(environ.get("DUSTPHYSICS_TEST_VARIANT",CPU_VARIANT))

    def test_scattering_only_controls_and_thin_limit(self):
        # A unit cube, narrow horizontal viewing beam, one collision maximum.
        # The maximum combined incident+outgoing path is <= 2 sqrt(3) m.
        # At tau=.02, attenuation changes the leading thin-limit reference
        # by at most 6.7%, independently of the renderer.
        tau=.02
        wavelength=550e-9
        grid=UniformGrid((0,0,0),(.5,.5,.5),(2,2,2))
        def model(extinction,scattering,phase):
            cells={(x,y,z):[BulkOptics(wavelength,extinction,extinction-scattering,scattering)]
                   for x in range(2) for y in range(2) for z in range(2)}
            return SimpleNamespace(volume=make_volume(grid,wavelength,cells),phase=phase)
        tr=mi.ScalarTransform4f
        sensor={"type":"orthographic",
                "to_world":tr.look_at(origin=[.5,-1,.5],target=[.5,0,.5],up=[0,0,1])
                           @ tr.scale([.005,.005,1]),
                "film":{"type":"hdrfilm","width":1,"height":1,"rfilter":{"type":"box"}},
                "sampler":{"type":"independent","sample_count":262144}}
        isotropic={"environment":diffuse_environment(1.,1.,latitude_pixels=256)}
        hemispheric={"environment":diffuse_environment(1.,.2,latitude_pixels=256)}
        sun={"sun":{"type":"directional","direction":[1,0,0],"irradiance":1.}}
        def render(m,objects,*,seed=73,hide=True,depth=2,spp=262144):
            scene=polarized_scene(m,sensor=sensor,objects=objects,max_depth=depth,hide_emitters=hide)
            return render_stokes(scene,seed=seed,spp=spp)[0,0]
        rayleigh={"type":"rayleigh_polarized"}
        empty=model(0.,0.,rayleigh)
        absorbing=model(tau,0.,rayleigh)
        for control in (empty,absorbing):
            for light in (isotropic,hemispheric,{**hemispheric,**sun}):
                # Direct background must not leak into a scattered-only image,
                # even with an intervening null boundary or absorbing volume.
                np.testing.assert_allclose(render(control,light,depth=-1,spp=4096),0.,atol=1e-8)
        np.testing.assert_allclose(render(empty,isotropic,hide=False,spp=1024),[1,0,0,0],atol=2e-5)
        # Directional Rayleigh at 90 degrees: pure linear polarization.
        dusty=model(tau,tau,rayleigh)
        direction=render(dusty,sun)
        expected=tau*3/(16*pi)
        self.assertLess(abs(direction[0]/expected-1),.12)
        self.assertGreater(np.hypot(*direction[1:3])/direction[0],.98)
        # Unpolarized isotropic illumination produces I=tau*L and Q=U=V=0
        # in the optically thin limit. Two constant hemispheres also have
        # zero quadrupole, hence no first-order net linear Rayleigh polarization
        # for a horizontal camera; mean incident radiance is (1+.2)/2.
        mixture=mueller_mixture([Parcel((0,0,0),(0,0,0),1e-7,100),
                                 Parcel((0,0,0),(0,0,0),3e-7,5)],
                                MaterialSample(wavelength,1.5,.01),
                                np.linspace(-1,1,2049),time_convention="+")
        for name,phase in (("rayleigh",rayleigh),("mie",mixture.eradiate_config())):
            with self.subTest(phase=name):
                m=model(tau,tau,phase)
                for label,light,expected_i in (("isotropic",isotropic,tau),
                                               ("hemispheric",hemispheric,.6*tau)):
                    result=render(m,light)
                    # .12 relative intensity and .06 DoLP are explicitly
                    # exploratory screening budgets covering finite attenuation
                    # and finite Monte Carlo sampling, not exact error bounds.
                    self.assertLess(abs(result[0]/expected_i-1),.12)
                    self.assertLess(np.hypot(*result[1:3])/result[0],.06)
                    self.assertLess(abs(result[3]/result[0]),.03)
                    print(name,label,"native Stokes",result.tolist(),"thin I",expected_i)
        diffuse=render(dusty,hemispheric)
        combined=render(dusty,{**hemispheric,**sun},seed=74)
        # Independently sampled combined scene must equal the linear sum
        # within Monte Carlo screening margins. Compare signed Stokes.
        np.testing.assert_allclose(combined,diffuse+direction,rtol=.10,atol=.0003)
        print("directional / diffuse / combined Rayleigh",direction.tolist(),
              diffuse.tolist(),combined.tolist())
