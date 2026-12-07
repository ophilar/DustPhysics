import hashlib
import json

import numpy as np
import pytest

from benchmarks.nofe_optical_coordinates import transform_dataset
from benchmarks.nofe_optical_audit import audit_artifacts


def test_transformed_audit_provenance_and_physical_units():
    field = {'x': [[0,0,0],[0,0,1],[0,1,0],[1,0,0]],
             'y': [[0.,0.],[1.,.5],[4.,.25],[9.,1.]],
             'cell_volume_m3': .5,'cloud_sha256':'a'*64,'total_grid_cells':4}
    data = {'channel_order':['extinction_m_inv','albedo'],'wavelengths_m':[5e-7],
            'train':[field],'test':[field]}
    raw = json.dumps(data).encode()
    transformed = transform_dataset(data)
    coordinates = json.dumps(transformed).encode()
    values = transformed['test'][0]['y']
    predictions = {'input_sha256': hashlib.sha256(coordinates).hexdigest(),
                   'samples':[{'sample_index':0,'reconstruction':{'nofe':values},
                               'query_indices':[1,2],'query_reconstruction':{'nofe':[values[1],values[2]]}}]}
    result = audit_artifacts(raw,predictions,coordinates)
    assert result['reference_sha256'] == hashlib.sha256(raw).hexdigest()
    for key in ('reconstruction','query'):
        metric = result['samples'][0][key]['nofe'][0]
        assert metric['negative_extinction_fraction']==0
        assert metric['extinction_rmse_m_inv']==pytest.approx(0,abs=1e-14)
    assert transformed['channel_order'][0]=='sqrt_absorption_m_neg_half'
    assert data['test'][0]['y']==field['y']
    with pytest.raises(ValueError,match='hash mismatch'):
        audit_artifacts(raw,predictions)
    transformed['test'][0]['x'][0][0]=10
    changed = json.dumps(transformed).encode()
    predictions['input_sha256']=hashlib.sha256(changed).hexdigest()
    with pytest.raises(ValueError,match='does not derive'):
        audit_artifacts(raw,predictions,changed)


def test_native_report_export_and_split_gates(tmp_path):
    from benchmarks.nofe_optical_fields import build_dataset, sample_snapshot
    wave=5e-7
    base={"grid":{"origin_m":[0,0,0],"spacing_m":[1,1,1],"shape":[2,2,1]},
          "material":[{"wavelength_m":wave,"n":1.5,"k":0.01}],
          "native_volume_queries_verified":True,"openfoam_revision":"c"*40,
          "cells":[{"index":[1,1,0],"coefficients":[{"wavelength_m":wave,
                   "extinction_m_inv":4.0,"absorption_m_inv":3.0,"scattering_m_inv":1.0}]}]}
    train=tmp_path/"train.json"
    test=tmp_path/"test.json"
    train.write_text(json.dumps({**base,"cloud_sha256":"a"*64}))
    test.write_text(json.dumps({**base,"cloud_sha256":"b"*64}))
    data=build_dataset([train],[test],4,42)
    assert data==build_dataset([train],[test],4,42)
    with pytest.raises(ValueError,match="Local file budget"):
        build_dataset([train],[test],4,42,max_report_bytes=1)
    with pytest.raises(ValueError,match="retained sample budget"):
        build_dataset([train],[test],4,42,max_dataset_values=47)
    with pytest.raises(ValueError,match="volume budget"):
        build_dataset([train],[test],4,42,max_volume_bytes=1)
    for field in (data["train"][0],data["test"][0]):
        assert sorted(field["sampled_cell_indices"])==[0,1,2,3]
        assert sum(row[0] for row in field["y"])==4.0
        assert sum(row[1] for row in field["y"])==0.25
        assert field["y"][field["sampled_cell_indices"].index(3)]==[4.0,0.25]
    with pytest.raises(ValueError,match="Duplicate native snapshot"):
        build_dataset([train],[train],4,42)
    with pytest.raises(ValueError,match="sample budget"):
        sample_snapshot(base,4,np.random.default_rng(42),remaining_values=23)
    test.write_text(json.dumps({**base,"cloud_sha256":"b"*64,"mass_history_sha256":"a"*64}))
    with pytest.raises(ValueError,match="replay leakage"):
        build_dataset([train],[test],4,42)
    assert transform_dataset(data)["test"][0]["y"]
