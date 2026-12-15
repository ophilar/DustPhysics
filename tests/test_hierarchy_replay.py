import unittest
from dataclasses import dataclass
from math import fsum,pi
from types import SimpleNamespace
from benchmarks.hierarchy_replay import prepare_field,population_fields


@dataclass
class Grid:
    origin_m:tuple=(0.,)*3
    spacing_m:tuple=(.25,)*3
    shape:tuple=(16,)*3
    cell_volume_m3:float=.25**3


class Geometry:
    queries=0
    def admit_support(self,p,h):
        self.queries+=1
        return True
    def admit_cell(self,level,cell):
        self.queries+=1
        return True


class HierarchyReplayTests(unittest.TestCase):
    def test_field_reuses_exact_thermal_population_for_optics_and_display(self):
        parcels=[SimpleNamespace(position_m=(2.,)*3,diameter_m=1e-6,multiplicity=n,temperature_k=t)
                 for n,t in ((3.,280.),(5.,330.))]
        spec=dict(bandwidth={'fixed_half_width_m':[.375]*3},method='auto',max_level=2,
                  relative_volume_l1=.5,max_parcels=2,max_contributions=10000,
                  max_leaves=1000,max_population_entries=2000)
        leaves,counts,volumes,receipt=prepare_field(parcels,Grid(),geometry=Geometry(),spec=spec,thermal=True)
        self.assertEqual(set(leaves),set(counts))
        self.assertEqual(set(leaves),set(volumes))
        self.assertAlmostEqual(fsum(row[1e-6] for row in counts.values()),8.)
        self.assertAlmostEqual(fsum(volumes.values())/(pi/6*1e-18),8.)
        self.assertTrue(receipt['thermal'])
        self.assertEqual(len(receipt['trials']),2)
        self.assertAlmostEqual(fsum(row.get((1e-6,330.),0.) for row in leaves.values()),5.)

    def test_invalid_solid_fraction_and_temperature_rejected(self):
        with self.assertRaisesRegex(ValueError,'solid fraction'):
            population_fields(Grid(),{(0,(1,1,1)):{1.:1.}},False)
        with self.assertRaisesRegex(ValueError,'temperature'):
            population_fields(Grid(),{(0,(1,1,1)):{(1e-6,0.):1.}},True)

    def test_archive_round_trip_and_digest_guard(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from dataclasses import asdict
        from benchmarks.hierarchy_replay import persist_field,read_field
        grid=Grid()
        inventory={"snapshot_sha256":"a"*64}
        audit="b"*64
        leaves={(0,(1,1,1)):{(1e-6,300.):2.}}
        counts,volumes=population_fields(grid,leaves,True)
        payload=dict(schema="dustphysics-hierarchy-v1",grid=asdict(grid),inventory=inventory,
                     mass_audit_sha256=audit,mesh_sha256="c"*64,native_log_sha256="d"*64,
                     thermal=True,selection={"solid_volume_m3":fsum(volumes.values())},
                     leaves=[dict(level=0,cell=(1,1,1),populations=[[(1e-6,300.),2.]])])
        with TemporaryDirectory() as tmp:
            field=persist_field(dict(payload=payload),tmp)
            path=Path(tmp)/("a"*64+".json")
            digest=field["receipt"]["field_sha256"]
            loaded=read_field(path,grid,inventory,audit,max_bytes=10000,expected_sha256=digest)
            self.assertEqual(loaded["leaves"],leaves)
            self.assertEqual(loaded["counts"],counts)
            self.assertEqual(loaded["volumes"],volumes)
            with self.assertRaisesRegex(ValueError,"digest mismatch"):
                read_field(path,grid,inventory,audit,max_bytes=10000,expected_sha256="0"*64)
            with self.assertRaises(FileExistsError):
                persist_field(dict(payload=payload),tmp)
            self.assertFalse(path.with_suffix(".partial").exists())

    def test_transfer_cap_accounts_for_all_phase_and_thermal_fields(self):
        from benchmarks.hierarchy_replay import hierarchy_transfer_limit
        parcels=[SimpleNamespace(diameter_m=d,multiplicity=1.) for d in (1e-6,2e-6,3e-6)]
        self.assertEqual(hierarchy_transfer_limit(parcels,1000,False),(10,96))
        self.assertEqual(hierarchy_transfer_limit(parcels,1000,True),(8,120))
        with self.assertRaisesRegex(ValueError,"one conservative leaf"):
            hierarchy_transfer_limit(parcels,119,True)

    def test_audited_mesh_count_budget_precedes_vtk_allocation(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from unittest.mock import patch
        from benchmarks.hierarchy_replay import prepare_audited_field
        spec=dict(max_mesh_file_bytes=1000,mesh_sha256='a'*64,native_log_sha256='b'*64,
                  geometry={'max_cells':1,'max_points':8})
        with TemporaryDirectory() as tmp, patch('vtk.vtkXMLUnstructuredGridReader') as reader:
            mesh=Path(tmp)/'mesh.vtu'
            for counts in ({'cells':2,'points':8},{'cells':1,'points':9},{'cells':True,'points':8}):
                with patch('benchmarks.export_fluid_mesh.verify_exported_mesh',
                           return_value=(mesh,{'counts':counts},'c'*64)):
                    with self.assertRaisesRegex(ValueError,'count budget'):
                        prepare_audited_field(None,None,spec,tmp,inventory={},
                            mass_audit_sha256='d'*64,native_log_sha256='b'*64,thermal=False)
            reader.assert_not_called()

    def test_archive_write_and_close_failures_clean_staging(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from unittest.mock import patch
        from benchmarks.hierarchy_replay import persist_field
        payload=dict(schema='dustphysics-hierarchy-v1',inventory={'snapshot_sha256':'a'*64},
                     mesh_sha256='b'*64,native_log_sha256='c'*64,thermal=False,selection={})
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            with patch('os.fsync',side_effect=OSError('flush failed')):
                with self.assertRaisesRegex(OSError,'flush failed'):
                    persist_field(dict(payload=payload),root)
            self.assertEqual(list(root.iterdir()),[])
            original_open=Path.open
            class CloseFailure:
                def __init__(self,stream):
                    self.stream=stream
                def __enter__(self):
                    return self.stream
                def __exit__(self,*args):
                    self.stream.close()
                    raise OSError('close failed')
            def fail_close(path,*args,**kwargs):
                return CloseFailure(original_open(path,*args,**kwargs))
            with patch.object(Path,'open',fail_close):
                with self.assertRaisesRegex(OSError,'close failed'):
                    persist_field(dict(payload=payload),root)
            self.assertEqual(list(root.iterdir()),[])
            field=persist_field(dict(payload=payload),root)
            self.assertEqual(len(list(root.iterdir())),1)
            self.assertEqual(len(field['receipt']['field_sha256']),64)
