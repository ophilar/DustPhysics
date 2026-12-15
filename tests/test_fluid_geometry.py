import unittest
from types import SimpleNamespace
from itertools import product
from math import fsum

from dustphysics.fluid_geometry import FluidMeshAdmission
from dustphysics.reconstruction import direct_hierarchy


def cavity_mesh():
    """4 m box with an independently known missing [1,2]^3 native voxel."""
    import vtk
    image=vtk.vtkImageData()
    image.SetDimensions(5,5,5)
    image.SetSpacing(1.,1.,1.)
    ids=vtk.vtkIdList()
    for i in range(image.GetNumberOfCells()):
        if i != 21:
            ids.InsertNextId(i)
    extract=vtk.vtkExtractCells()
    extract.SetInputData(image)
    extract.SetCellList(ids)
    extract.Update()
    mesh=vtk.vtkUnstructuredGrid()
    mesh.DeepCopy(extract.GetOutput())
    return mesh


def grid():
    return SimpleNamespace(origin_m=(0.,)*3,spacing_m=(.25,)*3,shape=(16,)*3)


def admission(mesh, **changes):
    opts=dict(clearance_m=1e-8,max_cells=64,max_points=125,
              max_boundary_faces=102,max_queries=20000)
    return FluidMeshAdmission(mesh,grid(),**(opts|changes))


class FluidGeometryTests(unittest.TestCase):
    def test_closed_box_admission_matches_independent_cavity_reference(self):
        gate=admission(cavity_mesh())
        # Crossing internal native cell interfaces is allowed. Only outer
        # boundaries and the known internal solid cavity must be avoided.
        for center in product((.25,.75,1.,1.5,2.,2.25,2.75,3.,3.75),repeat=3):
            p=SimpleNamespace(position_m=center)
            for h in (.125,.25):
                outside=any(x-h<=0 or x+h>=4 for x in center)
                hits_cavity=all(x-h<=2 and x+h>=1 for x in center)
                self.assertEqual(gate.admit_support(p,(h,)*3),not(outside or hits_cavity),
                                 (center,h))
        self.assertTrue(gate.admit_support(SimpleNamespace(position_m=(3.,3.,3.)),(.2,)*3))

    def test_dyadic_cells_match_independent_cavity_reference(self):
        gate=admission(cavity_mesh())
        for level in range(4):
            width=.25*2**level
            for cell in product(range(16//2**level),repeat=3):
                bounds=[(i*width,(i+1)*width) for i in cell]
                outside=any(lo<=0 or hi>=4 for lo,hi in bounds)
                hits_cavity=all(lo<=2 and hi>=1 for lo,hi in bounds)
                self.assertEqual(gate.admit_cell(level,cell),not(outside or hits_cavity),
                                 (level,cell))

    def test_hierarchy_refines_around_native_boundary_and_conserves(self):
        gate=admission(cavity_mesh())
        p=SimpleNamespace(position_m=(2.625,1.375,1.375),diameter_m=1e-6,multiplicity=5.)
        leaves,bound,_=direct_hierarchy([p],grid(),bandwidth=lambda p:(.125,)*3,
            admit_support=gate.admit_support,admit_cell=gate.admit_cell,max_level=3,
            relative_volume_l1=2.,max_parcels=1,max_contributions=1000)
        self.assertTrue(all(gate.admit_cell(level,cell) for level,cell in leaves))
        self.assertTrue(all(level<3 for level,cell in leaves))
        self.assertAlmostEqual(fsum(row[1e-6] for row in leaves.values()),5.)
        self.assertLessEqual(bound,2.)
        p.position_m=(2.05,1.5,1.5)
        with self.assertRaisesRegex(ValueError,'Kernel support'):
            direct_hierarchy([p],grid(),bandwidth=lambda p:(.125,)*3,
                admit_support=gate.admit_support,admit_cell=gate.admit_cell,max_level=3,
                relative_volume_l1=2.,max_parcels=1,max_contributions=1000)

    def test_budget_and_mesh_mutation(self):
        mesh=cavity_mesh()
        for key,value in (('max_cells',62),('max_points',124),('max_boundary_faces',101)):
            with self.assertRaisesRegex(ValueError,'budget'):
                admission(mesh,**{key:value})
        gate=admission(mesh,max_queries=1)
        self.assertTrue(gate.admit_cell(0,(10,10,10)))
        with self.assertRaisesRegex(ValueError,'query budget'):
            gate.admit_cell(0,(11,11,11))
        gate=admission(mesh)
        mesh.GetPoints().Modified()
        with self.assertRaisesRegex(RuntimeError,'mesh changed'):
            gate.admit_cell(0,(10,10,10))

    def test_mesh_data_changes_invalidate_admission(self):
        import vtk
        mesh=cavity_mesh()
        gate=admission(mesh)
        ghosts=vtk.vtkUnsignedCharArray()
        ghosts.SetName(vtk.vtkDataSetAttributes.GhostArrayName())
        ghosts.SetNumberOfTuples(mesh.GetNumberOfCells())
        ghosts.Fill(1)
        mesh.GetCellData().AddArray(ghosts)
        with self.assertRaisesRegex(RuntimeError,'mesh changed'):
            gate.admit_cell(0,(10,10,10))

    def test_invalid_native_mesh_rejected(self):
        import vtk
        mesh=cavity_mesh()
        ghosts=vtk.vtkUnsignedCharArray()
        ghosts.SetName(vtk.vtkDataSetAttributes.GhostArrayName())
        ghosts.SetNumberOfTuples(mesh.GetNumberOfCells())
        ghosts.Fill(0)
        ghosts.SetValue(0,1)
        mesh.GetCellData().AddArray(ghosts)
        with self.assertRaisesRegex(ValueError,'ghost'):
            admission(mesh)
        with self.assertRaisesRegex(ValueError,'mesh empty'):
            admission(vtk.vtkUnstructuredGrid())

    def test_box_requires_center_inside_bounds_and_current_surface(self):
        gate=admission(cavity_mesh())
        for bounds,center in (((1.25,1.75)*3,(3.,)*3),
                              ((2.5,3.5)*3,(float('nan'),3.,3.)),
                              ((3.5,2.5)*3,(3.,)*3),
                              ((2.5,3.5)*2,(3.,)*3),
                              ((2.5,3.5)*3,(3.,)*2)):
            with self.assertRaisesRegex(ValueError,'bounds containing the center'):
                gate.admit_box(bounds,center)
        self.assertEqual(gate.queries,0)
        self.assertFalse(gate.admit_box((1.25,1.75)*3,(1.5,)*3))
        self.assertTrue(gate.admit_box((2.5,3.5)*3,(3.,)*3))
        gate.surface.GetPoints().Modified()
        with self.assertRaisesRegex(RuntimeError,'mesh changed'):
            gate.admit_cell(0,(10,10,10))
