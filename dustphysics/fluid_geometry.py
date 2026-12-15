"""Conservative geometry admission using VTK's native fluid mesh.

Requires an independently audited conforming, non-overlapping, linear-cell
fluid mesh. This adapter is not a mesh validity proof or a wall kernel model.
Boundary faces are extracted once. An expanded axis-aligned box is admitted
only when its center belongs to a fluid cell and no boundary-face bounding box
intersects it. Bounding boxes may reject valid support; never clip a kernel.
"""
from math import inf, isfinite, nextafter


class FluidMeshAdmission:
    """Single-threaded, read-only native mesh admission for one optical grid."""

    def __init__(self, mesh, grid, *, clearance_m, max_cells, max_points,
                 max_boundary_faces, max_queries):
        import numpy as np
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy

        if not isinstance(mesh, vtk.vtkUnstructuredGrid):
            raise TypeError("Require native unstructured fluid mesh")
        if not isfinite(clearance_m) or clearance_m <= 0:
            raise ValueError("Require explicit positive boundary clearance")
        if any(type(n) is not int or n < 1 for n in
               (max_cells, max_points, max_boundary_faces, max_queries)):
            raise ValueError("Require positive geometry resource budgets")
        if not 0 < mesh.GetNumberOfCells() <= max_cells:
            raise ValueError("Native mesh cell budget exceeded or mesh empty")
        if not 0 < mesh.GetNumberOfPoints() <= max_points:
            raise ValueError("Native mesh point budget exceeded or mesh empty")
        if not np.isfinite(vtk_to_numpy(mesh.GetPoints().GetData())).all():
            raise ValueError("Nonfinite native mesh coordinates")
        for attributes in (mesh.GetCellData(), mesh.GetPointData()):
            ghosts = attributes.GetArray(vtk.vtkDataSetAttributes.GhostArrayName())
            if ghosts is not None and np.any(vtk_to_numpy(ghosts)):
                raise ValueError("Require reconstructed native mesh without ghost cells or points")
        for cell_type in vtk_to_numpy(mesh.GetDistinctCellTypesArray()):
            if (vtk.vtkCellTypeUtilities.GetDimension(int(cell_type)) != 3
                    or not vtk.vtkCellTypeUtilities.IsLinear(int(cell_type))):
                raise ValueError("Require only linear native volume cells")
        if any(n > 2**53 for n in grid.shape):
            raise ValueError("Grid indices exceed exact float64 integer precision")
        boundary = vtk.vtkGeometryFilter()
        boundary.SetInputData(mesh)
        boundary.Update()
        surface = boundary.GetOutput()
        if not 0 < surface.GetNumberOfCells() <= max_boundary_faces:
            raise ValueError("Native boundary face budget exceeded or boundary empty")
        if not vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(surface):
            raise ValueError("Require a closed manifold native fluid boundary")
        self.fluid_locator = vtk.vtkStaticCellLocator()
        self.fluid_locator.SetDataSet(mesh)
        self.fluid_locator.BuildLocator()
        self.surface_locator = vtk.vtkStaticCellLocator()
        self.surface_locator.SetDataSet(surface)
        self.surface_locator.BuildLocator()
        self.query_ids = vtk.vtkIdList()
        self.mesh, self.surface = mesh, surface
        self.mesh_geometry_mtime = mesh.GetMeshMTime()
        self.mesh_mtime = mesh.GetMTime()
        self.surface_mtime = surface.GetMTime()
        self.mesh_bounds = mesh.GetBounds()
        self.grid, self.clearance_m = grid, clearance_m
        self.max_queries, self.queries = max_queries, 0

    def admit_box(self, bounds, center):
        if (self.mesh.GetMeshMTime() != self.mesh_geometry_mtime
                or self.mesh.GetMTime() != self.mesh_mtime
                or self.surface.GetMTime() != self.surface_mtime):
            raise RuntimeError("Native fluid mesh changed; rebuild geometry admission")
        bounds, center = tuple(bounds), tuple(center)
        if (len(bounds) != 6 or len(center) != 3
                or not all(isfinite(v) for v in (*bounds, *center))
                or any(not bounds[2*i] < x < bounds[2*i+1]
                       for i,x in enumerate(center))):
            raise ValueError("Require finite ordered box bounds containing the center")
        if self.queries >= self.max_queries:
            raise ValueError("Geometry query budget exceeded")
        self.queries += 1
        box = tuple(nextafter(x + (-self.clearance_m if i%2==0 else self.clearance_m),
                              -inf if i%2==0 else inf) for i,x in enumerate(bounds))
        if not all(isfinite(x) for x in box):
            raise ValueError("Unrepresentable expanded support bounds")
        if any(box[i] <= self.mesh_bounds[i] if i%2==0 else box[i] >= self.mesh_bounds[i]
               for i in range(6)):
            return False
        if self.fluid_locator.FindCell(center) < 0:
            return False
        # The native locator returns broad-phase candidates, including faces
        # in overlapping buckets. Retain the closed AABB rejection predicate
        # so that internal fluid boxes need not avoid entire locator buckets.
        self.query_ids.Reset()
        self.surface_locator.FindCellsWithinBounds(box, self.query_ids)
        face = [0.]*6
        for i in range(self.query_ids.GetNumberOfIds()):
            self.surface.GetCellBounds(self.query_ids.GetId(i), face)
            if all(face[j] <= box[j+1] and face[j+1] >= box[j]
                   for j in (0,2,4)):
                return False
        return True

    def admit_support(self, parcel, bandwidth_m):
        """Callback for the existing tent reconstruction primitives."""
        center = tuple(parcel.position_m)
        widths = tuple(bandwidth_m)
        if len(center) != 3 or len(widths) != 3 or any(
                not isfinite(x) or not isfinite(h) or h <= 0 or not x-h < x < x+h
                for x,h in zip(center,widths)):
            raise ValueError("Require representable positive three-dimensional support")
        bounds = tuple(v for x,h in zip(center,widths)
                       for v in (nextafter(x-h,-inf),nextafter(x+h,inf)))
        return self.admit_box(bounds, center)

    def admit_cell(self, level, cell):
        """Callback for existing adaptive and direct hierarchy construction."""
        grid = self.grid
        if type(level) is not int or not 0 <= level < min(grid.shape).bit_length():
            raise ValueError("Invalid dyadic cell level")
        scale = 2**level
        if len(cell) != 3 or any(n%scale or type(i) is not int or not 0 <= i < n//scale
                                 for i,n in zip(cell,grid.shape)):
            raise ValueError("Invalid dyadic cell index")
        bounds, center = [], []
        for a,h,i in zip(grid.origin_m,grid.spacing_m,cell):
            lo = nextafter(a+nextafter((i*scale)*h,-inf),-inf)
            hi = nextafter(a+nextafter(((i+1)*scale)*h,inf),inf)
            mid = a+(i*scale+scale/2)*h
            if not all(isfinite(x) for x in (lo,mid,hi)) or not lo < mid < hi:
                raise ValueError("Unrepresentable dyadic cell geometry")
            bounds.extend((lo,hi))
            center.append(mid)
        return self.admit_box(bounds, center)
