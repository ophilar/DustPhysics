import json
from dataclasses import dataclass, asdict
from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from benchmarks.hierarchy_replay import read_audited_field


@dataclass
class Grid:
    origin_m:tuple=(0.,)*3
    spacing_m:tuple=(.25,)*3
    shape:tuple=(16,)*3
    cell_volume_m3:float=.25**3


class AuditedFieldReuseTests(unittest.TestCase):
    def test_exact_source_identity_and_population_required(self):
        grid=Grid()
        inventory={'snapshot_sha256':'a'*64}
        audit='b'*64
        log='c'*64
        parcel=SimpleNamespace(diameter_m=1e-6,multiplicity=2.,temperature_k=300.)
        payload=dict(schema='dustphysics-hierarchy-v1',grid=asdict(grid),inventory=inventory,
            mass_audit_sha256=audit,native_log_sha256=log,mesh_sha256='d'*64,thermal=True,
            selection={'solid_volume_m3':pi/6*2e-18},
            leaves=[dict(level=0,cell=(1,1,1),populations=[[(1e-6,300.),2.]])])
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/'field.json'
            path.write_text(json.dumps(payload))
            opts=dict(parcels=[parcel],native_log_sha256=log,max_bytes=10000)
            field=read_audited_field(path,grid,inventory,audit,**opts)
            self.assertEqual(field['leaves'],{(0,(1,1,1)):{(1e-6,300.):2.}})
            for changed in ({'thermal':False},{'native_log_sha256':'e'*64}):
                with self.assertRaisesRegex(ValueError,'native replay identity'):
                    read_audited_field(path,grid,inventory,audit,**(opts|changed))
            for altered in (SimpleNamespace(diameter_m=1e-6,multiplicity=3.,temperature_k=300.),
                            SimpleNamespace(diameter_m=1e-6,multiplicity=2.,temperature_k=310.)):
                with self.assertRaisesRegex(ArithmeticError,'population conservation'):
                    read_audited_field(path,grid,inventory,audit,**(opts|{'parcels':[altered]}))
            with self.assertRaisesRegex(ValueError,'parcel temperature'):
                read_audited_field(path,grid,inventory,audit,**(opts|{'parcels':[
                    SimpleNamespace(diameter_m=1e-6,multiplicity=2.)]}))
            # A self-consistent volume receipt still cannot replace the audited population.
            payload['leaves'][0]['populations'][0][1]=4.
            payload['selection']['solid_volume_m3']=pi/6*4e-18
            path.write_text(json.dumps(payload))
            with self.assertRaisesRegex(ArithmeticError,'population conservation'):
                read_audited_field(path,grid,inventory,audit,**opts)
