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

    def test_ideal_dual_channel_detectability(self):
        from dustphysics.instrument import ideal_dual_channel_detectability
        result=ideal_dual_channel_detectability([100.,80.,0.,0.],
                                              [110.,80.,0.,0.],angle_rad=0.)
        np.testing.assert_allclose(result["background_channels"],[90.,10.],rtol=2e-6)
        np.testing.assert_allclose(result["target_present_channels"],[95.,15.],rtol=2e-6)
        self.assertAlmostEqual(result["intensity_separation_squared"],100/105)
        self.assertAlmostEqual(result["polarized_separation_squared"],25/92.5+25/12.5,places=5)
        diagonal=ideal_dual_channel_detectability([100.,80.,0.,0.],
                                                [110.,80.,0.,0.],angle_rad=pi/4)
        self.assertAlmostEqual(diagonal["polarized_separation_squared"],100/105,places=5)
        different=ideal_dual_channel_detectability([100.,0.,0.,0.],
                                                  [100.,40.,0.,0.],angle_rad=0.)
        self.assertEqual(different["intensity_separation_squared"],0.)
        self.assertGreater(different["polarized_separation_squared"],0.)
        zero=ideal_dual_channel_detectability([0.,0.,0.,0.],[0.,0.,0.,0.],angle_rad=0.)
        self.assertEqual(zero["polarized_separation_squared"],0.)

    def test_single_scattered_dust_acquisition_screen(self):
        from dustphysics.instrument import ideal_dual_channel_detectability
        from dustphysics.coupling import Parcel, MaterialSample
        from dustphysics.polarization import mueller_mixture
        # Synthetic population. Normalize each angle to 100 background photons,
        # add 10 unpolarized target photons; isolate polarization from intensity.
        parcels=[Parcel((0.,0.,0.),(0.,0.,0.),1e-6,30.),
                 Parcel((0.,0.,0.),(0.,0.,0.),5e-6,20.)]
        mu=np.linspace(-1.,1.,181)
        for sample in (MaterialSample(520e-9,1.5,.01),MaterialSample(10e-6,1.7,.1)):
            m=mueller_mixture(parcels,sample,mu,time_convention="+")
            states=m.phase_matrix_sr_inv[:,0,:].T
            off=100*states/states[:,0,None]
            on=off+np.array([10.,0.,0.,0.])
            result=ideal_dual_channel_detectability(off,on,angle_rad=0.)
            gain=np.sqrt(result["polarized_separation_squared"]/
                         result["intensity_separation_squared"])
            self.assertTrue(np.all(np.isfinite(gain)))
            self.assertTrue(np.all(gain>=1-2e-6))
            peak=int(np.argmax(gain))
            print(f"Illustrative single-scatter acquisition: wavelength_m={sample.wavelength_m:g}, "
                  f"peak_gain={gain[peak]:.8f}, angle_deg={np.degrees(np.arccos(mu[peak])):.4f}, "
                  f"linear_polarization={abs(off[peak,1])/off[peak,0]:.8f}",flush=True)

    def test_linear_rejection_fixed_orientation_and_ideal_envelope(self):
        from dustphysics.instrument import linear_rejection
        # Unpolarized, linearly polarized in opposing axes, circularly
        # polarized, and zero radiance: one fixed analyzer orientation.
        s=np.array([[10.,0.,0.,0.],[10.,8.,0.,0.],[10.,-8.,0.,0.],
                    [10.,0.,0.,10.],[0.,0.,0.,0.]])
        r=linear_rejection(s,parallel=1.,perpendicular=0.,angle_rad=0.)
        np.testing.assert_allclose(r["rejected_fraction"][:4],[.5,.1,.9,.5],atol=2e-7)
        np.testing.assert_allclose(r["ideal_max_rejected_fraction"][:4],[.5,.9,.9,.5])
        np.testing.assert_array_equal(r["valid"],[True,True,True,True,False])
        self.assertTrue(np.isnan(r["rejected_fraction"][-1]))
        np.testing.assert_allclose(r["transmitted_radiance"]+r["rejected_radiance"],s[:,0])
        # Components with equal but opposing linear polarization cancel
        # before acquisition, even if each separately could be suppressed.
        mixed=linear_rejection(s[1]+s[2],parallel=1.,perpendicular=0.,angle_rad=0.)
        self.assertAlmostEqual(mixed["rejected_fraction"],.5)
        self.assertAlmostEqual(mixed["ideal_max_rejected_fraction"],.5)
        # Nonideal analyzer follows its measured intensity transmissions.
        nonideal=linear_rejection(s[0],parallel=.8,perpendicular=.1,angle_rad=0.)
        self.assertAlmostEqual(nonideal["rejected_fraction"],.55,places=6)
