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
