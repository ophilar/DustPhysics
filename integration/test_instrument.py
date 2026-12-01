import unittest
from math import pi, cos, sin, sqrt
import numpy as np
import mitsuba as mi
from dustphysics.instrument import transmitted_intensity


def jones_oracle(stokes, parallel, perpendicular, angle):
    # Independent coherency-matrix intensity calculation; never calls Mueller.
    i,q,u,v=stokes
    c=.5*np.array([[i+q,u-1j*v],[u+1j*v,i-q]])
    rotation=np.array([[cos(angle),-sin(angle)],[sin(angle),cos(angle)]])
    j=rotation @ np.diag([sqrt(parallel),sqrt(perpendicular)]) @ rotation.T
    return float(np.trace(j @ c @ j.conj().T).real)


class InstrumentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mi.set_variant("scalar_spectral_polarized")

    def test_native_analyzer_matches_independent_jones_calculation(self):
        rng=np.random.default_rng(42)
        states=[np.array([0.,0.,0.,0.]),np.array([1.,0.,0.,0.])]
        for direction in rng.normal(size=(20,3)):
            direction/=np.linalg.norm(direction)
            states.extend(np.r_[2.,2*degree*direction] for degree in (0.4,1.))
        states=np.array(states)
        for t0,t1 in ((1.,0.),(.8,.03),(.2,.7),(1.,1.),(0.,0.)):
            for angle in (-pi/3,0.,pi/4,pi/2,2*pi+pi/7):
                actual=transmitted_intensity(states,parallel=t0,perpendicular=t1,angle_rad=angle)
                expected=[jones_oracle(s,t0,t1,angle) for s in states]
                np.testing.assert_allclose(actual,expected,rtol=2e-6,atol=3e-7)

    def test_orthogonal_ideal_channels_recover_total_intensity(self):
        from dustphysics.coupling import Parcel, MaterialSample
        from dustphysics.polarization import mueller_mixture
        parcels=[Parcel((0.,0.,0.),(0.,0.,0.),1e-6,30.),
                 Parcel((0.,0.,0.),(0.,0.,0.),5e-6,20.)]
        for sample in (MaterialSample(520e-9,1.5,.01),MaterialSample(10e-6,1.7,.1)):
            # Unpolarized incident beam, single scattering, local plane is
            # explicitly treated as the analyzer reference for this fixture.
            m=mueller_mixture(parcels,sample,[-.5,0.,.5],time_convention="+")
            states=m.phase_matrix_sr_inv[:,0,:].T
            a=transmitted_intensity(states,parallel=1.,perpendicular=0.,angle_rad=0.)
            b=transmitted_intensity(states,parallel=1.,perpendicular=0.,angle_rad=pi/2)
            np.testing.assert_allclose(a+b,states[:,0],rtol=2e-6,atol=1e-12)
            np.testing.assert_allclose(a,.5*(states[:,0]+states[:,1]),rtol=2e-6,atol=1e-12)

    def test_reject_invalid_inputs(self):
        for state in ([1.,2.,0.,0.],[-1.,0.,0.,0.],[1.,0.,float("nan"),0.],[1.,0.]):
            with self.assertRaises(ValueError):
                transmitted_intensity(state,parallel=1.,perpendicular=0.,angle_rad=0.)
        with self.assertRaises(ValueError):
            transmitted_intensity([1.,0.,0.,0.],parallel=1.1,perpendicular=0.,angle_rad=0.)
