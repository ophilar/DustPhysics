import unittest
from math import exp
import numpy as np
from benchmarks.mcx_gpu_admission import slab_configuration
from dustphysics.scattering import SphereCase,mie_cross_sections


class MCXAdmissionTests(unittest.TestCase):
    def setUp(self):
        self.args=dict(wavelength_m=520e-9,radius_m=100e-9,n=1.5,k=0.,
                       thickness_m=.1,tau=1.,shape=(8,8,8),photons=100000,
                       seed=43,gpu_id=1,gate_s=1e-6)

    def test_native_input_conversion_preserves_scattering_optical_depth(self):
        cfg,reference=slab_configuration(**self.args)
        cross,_=mie_cross_sections(SphereCase(100e-9,520e-9,1.5,0.))
        self.assertAlmostEqual(cfg["unitinmm"]*8,100.)
        self.assertEqual(cfg["vol"].shape,(8,8,8))
        self.assertEqual(cfg["vol"].dtype,np.uint8)
        self.assertAlmostEqual(cfg["polprop"][0,1],.1)
        self.assertAlmostEqual(cfg["polprop"][0,2]*1e18*cross[2]*.1,1.)
        self.assertAlmostEqual(reference["ballistic_transmission"],exp(-1))
        self.assertEqual(cfg["gpuid"],1)

    def test_rejects_unrepresentable_complex_index_and_excessive_memory(self):
        with self.assertRaisesRegex(ValueError,"lossless"):
            slab_configuration(**(self.args|{"k":.001}))
        with self.assertRaisesRegex(ValueError,"budget"):
            slab_configuration(**(self.args|{"photons":2_000_001}))
