import math
import unittest

from dustphysics.coupling import UniformGrid, BulkOptics
from dustphysics.transport import sightline_segments, direct_spectral_sightline


class SightlineTests(unittest.TestCase):
    def setUp(self):
        self.grid=UniformGrid((0.,0.,0.),(10.,1.,1.),(6,2,2))
        self.w=(520e-9,10e-6)
        def rows(a,b):
            return [BulkOptics(w,e,e,0.) for w,e in zip(self.w,(a,b))]
        self.cells={(0,0,0):rows(.1,.01),(2,0,0):rows(.2,.02),
                    (4,0,0):rows(.3,.03),(0,1,0):rows(.4,.04)}

    def test_30_50_metres_same_spatial_cloud(self):
        for x,depth,occupied in ((30.,3.,20.),(50.,6.,30.)):
            r=direct_spectral_sightline(self.grid,self.cells,self.w,(0.,.5,.5),(x,.5,.5))
            self.assertAlmostEqual(r["distance_m"],x)
            self.assertAlmostEqual(r["occupied_path_m"],occupied)
            for s,tau in zip(r["spectrum"],(depth,depth/10)):
                self.assertAlmostEqual(s["optical_depth"],tau)
                self.assertAlmostEqual(s["direct_transmittance"],math.exp(-tau))

    def test_parallel_cell_boundary_counts_once(self):
        r=direct_spectral_sightline(self.grid,self.cells,self.w,(0.,1.,.5),(50.,1.,.5))
        self.assertAlmostEqual(r["occupied_path_m"],10.)
        self.assertAlmostEqual(r["spectrum"][0]["optical_depth"],4.)

    def test_oblique_partial_and_reversed_segments(self):
        p,q=(5.,.5,.5),(15.,1.5,.5)
        for a,b in ((p,q),(q,p)):
            segments=sightline_segments(self.grid,self.cells,a,b)
            self.assertEqual(len(segments),1)
            self.assertAlmostEqual(segments[0][3],math.sqrt(101)/2)
        inside=direct_spectral_sightline(self.grid,self.cells,self.w,(1.,.5,.5),(2.,.5,.5))
        self.assertAlmostEqual(inside["spectrum"][0]["optical_depth"],.1)

    def test_empty_and_outside(self):
        r=direct_spectral_sightline(self.grid,{},self.w,(0.,.5,.5),(50.,.5,.5))
        self.assertEqual([s["direct_transmittance"] for s in r["spectrum"]],[1.,1.])
        with self.assertRaises(ValueError):
            direct_spectral_sightline(self.grid,self.cells,self.w,(0.,.5,.5),(70.,.5,.5))


    def test_nonbinary_boundary_agrees_with_parcel_assignment(self):
        grid=UniformGrid((0.,.1,0.),(1.,.1,1.),(1,8,1))
        # Rounded 0.1+5*0.1 is below the exact represented-input boundary.
        y=.1+5*.1
        cell=grid.cell((.5,y,.5))
        segments=sightline_segments(grid,[(0,j,0) for j in range(8)],(0.,y,.5),(1.,y,.5))
        self.assertEqual(len(segments),1)
        self.assertEqual(segments[0][2],cell)
        self.assertAlmostEqual(segments[0][3],1.)


    def test_shared_optical_validation(self):
        from dustphysics.transport import make_volume
        for row in (BulkOptics(self.w[0],1.,.25,.25),BulkOptics(self.w[0],1.,-1.,2.)):
            cells={(0,0,0):[row]}
            with self.assertRaises(ValueError):
                make_volume(self.grid,self.w[0],cells)
            with self.assertRaises(ValueError):
                direct_spectral_sightline(self.grid,cells,[self.w[0]],(0.,.5,.5),(1.,.5,.5))

    def test_nonuniform_thermal_layers_and_reversal(self):
        from dustphysics.thermal import planck_wavelength
        w=10e-6
        grid=UniformGrid((0.,0.,0.),(1.,1.,1.),(2,1,1))
        cells={(0,0,0):[BulkOptics(w,.4,.4,0.)],
               (1,0,0):[BulkOptics(w,1.2,1.2,0.)]}
        temps={(0,0,0):270.,(1,0,0):340.}
        p,q=(0.,.5,.5),(2.,.5,.5)
        a,b=math.exp(-.4),math.exp(-1.2)
        cold,hot=(planck_wavelength(w,t) for t in (270.,340.))
        for start,end,expected in ((p,q,(1-a)*cold+a*(1-b)*hot),
                                   (q,p,(1-b)*hot+b*(1-a)*cold)):
            row=direct_spectral_sightline(grid,cells,[w],start,end,temperatures_k=temps)["spectrum"][0]
            self.assertAlmostEqual(row["direct_transmittance"],a*b)
            self.assertAlmostEqual(row["uncollided_dust_emission_w_m3_sr"]/expected,1.,places=13)
        uniform={index:300. for index in cells}
        row=direct_spectral_sightline(grid,cells,[w],p,q,temperatures_k=uniform)["spectrum"][0]
        B=planck_wavelength(w,300.)
        self.assertAlmostEqual((row["uncollided_dust_emission_w_m3_sr"]+a*b*B)/B,1.,places=13)

    def test_thermal_mixed_and_lossless_limits(self):
        from dustphysics.thermal import planck_wavelength
        w=10e-6
        grid=UniformGrid((0.,0.,0.),(1.,1.,1.),(1,1,1))
        p,q=(0.,.5,.5),(1.,.5,.5)
        temps={(0,0,0):300.}
        B=planck_wavelength(w,300.)
        for tau,absorption_fraction in ((0.,0.),(1e-12,1.),(10.,.4),(10.,0.)):
            cells={(0,0,0):[BulkOptics(w,tau,tau*absorption_fraction,tau*(1-absorption_fraction))]}
            row=direct_spectral_sightline(grid,cells,[w],p,q,temperatures_k=temps)["spectrum"][0]
            expected=absorption_fraction*(-math.expm1(-tau))
            self.assertAlmostEqual(row["uncollided_dust_emission_w_m3_sr"]/B,expected,delta=max(expected*1e-13,1e-30))
            self.assertAlmostEqual(row["direct_transmittance"],math.exp(-tau))
        with self.assertRaisesRegex(ValueError,"match"):
            direct_spectral_sightline(grid,cells,[w],p,q,temperatures_k={})
        with self.assertRaisesRegex(ValueError,"temperature"):
            direct_spectral_sightline(grid,cells,[w],p,q,temperatures_k={(0,0,0):float("nan")})
        self.assertNotIn("uncollided_dust_emission_w_m3_sr",direct_spectral_sightline(grid,cells,[w],p,q)["spectrum"][0])

    def test_coupled_population_emissivity_and_direct_transport(self):
        from dustphysics.thermal import combine_thermal_populations,planck_wavelength
        w=10e-6
        grid=UniformGrid((0.,0.,0.),(1.,1.,1.),(1,1,1))
        index=(0,0,0)
        cold={index:[BulkOptics(w,.5,.2,.3)]}
        hot={index:[BulkOptics(w,1.5,1.,.5)]}
        p,q=(0.,.5,.5),(1.,.5,.5)
        for cold_k,hot_k in ((260.,340.),(300.,300.)):
            cells,j=combine_thermal_populations(grid,[(cold,{index:cold_k}),
                                                        (hot,{index:hot_k})])
            self.assertEqual(cells[index],[BulkOptics(w,2.,1.2,.8)])
            expected_j=.2*planck_wavelength(w,cold_k)+planck_wavelength(w,hot_k)
            self.assertAlmostEqual(j[index][w]/expected_j,1.,places=13)
            row=direct_spectral_sightline(grid,cells,[w],p,q,thermal_emissivity=j)["spectrum"][0]
            self.assertAlmostEqual(row["direct_transmittance"],math.exp(-2))
            self.assertAlmostEqual(row["uncollided_dust_emission_w_m3_sr"]/
                                   (expected_j*(1-math.exp(-2))/2),1.,places=13)
            if cold_k==hot_k:
                uniform=direct_spectral_sightline(grid,cells,[w],p,q,temperatures_k={index:cold_k})["spectrum"][0]
                self.assertAlmostEqual(row["uncollided_dust_emission_w_m3_sr"]/
                                       uniform["uncollided_dust_emission_w_m3_sr"],1.,places=13)
        with self.assertRaisesRegex(ValueError,"matching spectral"):
            combine_thermal_populations(grid,[(cold,{index:300.}),
                ({index:[BulkOptics(8e-6,1.,1.,0.)]},{index:300.})])
        with self.assertRaisesRegex(ValueError,"not both"):
            direct_spectral_sightline(grid,cells,[w],p,q,thermal_emissivity=j,temperatures_k={index:300.})
        with self.assertRaisesRegex(ValueError,"Nonabsorbing"):
            direct_spectral_sightline(grid,{index:[BulkOptics(w,1.,0.,1.)]},
                                      [w],p,q,thermal_emissivity=j)

    def test_first_flight_probabilities_and_order(self):
        w=10e-6
        grid=UniformGrid((0.,0.,0.),(1.,1.,1.),(2,1,1))
        p,q=(0.,.5,.5),(2.,.5,.5)
        cells={(0,0,0):[BulkOptics(w,.4,.4,0.)],
               (1,0,0):[BulkOptics(w,1.2,0.,1.2)]}
        t1,t2=math.exp(-.4),math.exp(-1.2)
        for start,end,a,s in ((p,q,1-t1,t1*(1-t2)),
                               (q,p,t2*(1-t1),1-t2)):
            row=direct_spectral_sightline(grid,cells,[w],start,end,
                                           first_interaction=True)["spectrum"][0]
            self.assertAlmostEqual(row["first_absorption_probability"],a)
            self.assertAlmostEqual(row["first_scattering_probability"],s)
            self.assertAlmostEqual(row["interaction_probability"],1-t1*t2)
            self.assertAlmostEqual(a+s+row["direct_transmittance"],1.)
        legacy=direct_spectral_sightline(grid,cells,[w],p,q)["spectrum"][0]
        self.assertNotIn("interaction_probability",legacy)

    def test_first_flight_limits_and_thermal_consistency(self):
        from dustphysics.thermal import planck_wavelength
        w=10e-6
        grid=UniformGrid((0.,0.,0.),(1.,1.,1.),(1,1,1))
        p,q=(0.,.5,.5),(1.,.5,.5)
        index=(0,0,0)
        for tau in (0.,1e-18,.1,10.,1000.):
            cells={index:[BulkOptics(w,tau,.25*tau,.75*tau)]}
            row=direct_spectral_sightline(grid,cells,[w],p,q,
                       temperatures_k={index:300.},first_interaction=True)["spectrum"][0]
            event=-math.expm1(-tau)
            self.assertAlmostEqual(row["interaction_probability"],event,delta=max(event*1e-14,1e-30))
            self.assertAlmostEqual(row["first_absorption_probability"],.25*event,delta=max(event*1e-14,1e-30))
            self.assertAlmostEqual(row["first_scattering_probability"],.75*event,delta=max(event*1e-14,1e-30))
            self.assertAlmostEqual(row["uncollided_dust_emission_w_m3_sr"]/planck_wavelength(w,300.),
                                   .25*event,delta=max(event*1e-14,1e-30))
        empty=direct_spectral_sightline(grid,{},[w],p,q,first_interaction=True)["spectrum"][0]
        self.assertEqual(empty["direct_transmittance"],1.)
        self.assertEqual(empty["interaction_probability"],0.)
