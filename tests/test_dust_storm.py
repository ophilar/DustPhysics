import unittest
from math import exp, fsum
from benchmarks.dust_storm import column_density, snapshots


class StormTests(unittest.TestCase):
    def test_mass_and_layer_average(self):
        for layers in (1,4,64,1024):
            rho=column_density(.025,1000.,200.,layers)
            self.assertAlmostEqual(fsum(rho)*1000/layers,.025,places=15)
            if layers>1:
                self.assertAlmostEqual(rho[1]/rho[0],exp(-1000/layers/200))
            self.assertEqual(column_density(0.,1000.,200.,layers),[0.]*layers)
        for args in ((-1.,1000.,200.,4),(1.,1000.,0.,4),(1.,1000.,200.,4097)):
            with self.assertRaises(ValueError):
                column_density(*args)

    def test_storm_phases_use_matched_mass_and_spectral_fields(self):
        case=dict(radius_m=10000.,height_m=1000.,scale_height_m=200.,layers=8,
            surface_reflectance=.3,gas_vertical_tau=[.1,.2],rayleigh_vertical_tau=[.2,.1],
            stellar_irradiance_w_m2_m=[1.,1.],angular={},camera={},stellar_direction=[0,0,-1],
            phases=[dict(time_s=0.,column_mass_kg_m2=0.),dict(time_s=10.,column_mass_kg_m2=.05),
                    dict(time_s=20.,column_mass_kg_m2=.01)])
        optics={'spectral':[dict(wavelength_m=w,absorption_m2_kg=2.,scattering_m2_kg=3.)
                            for w in (470e-9,660e-9)]}
        results=list(snapshots(case,optics,'a'*64))
        self.assertEqual(len(results),3)
        for scene,receipt in results:
            self.assertEqual(scene['optics_sha256'],'a'*64)
            self.assertAlmostEqual(fsum(scene['particle_density_kg_m3'])*125,receipt['column_mass_kg_m2'])
            for row,gas,rayleigh in zip(scene['spectral'],[.1,.2],[.2,.1]):
                self.assertAlmostEqual(fsum(row['gas_absorption_m_inv'])*125,gas)
                self.assertAlmostEqual(fsum(row['rayleigh_scattering_m_inv'])*125,rayleigh)
            self.assertAlmostEqual(receipt['vertical_optics'][0]['direct_vertical_transmittance'],
                                   exp(-(.3+5*receipt['column_mass_kg_m2'])))
        self.assertLess(results[1][1]['vertical_optics'][0]['direct_vertical_transmittance'],
                        results[2][1]['vertical_optics'][0]['direct_vertical_transmittance'])
        with self.assertRaises(ValueError):
            list(snapshots(case|{'phases':case['phases'][::-1]},optics,'a'*64))
