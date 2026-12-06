"""Audit raw optical reconstructions; report physical violations without clipping."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def metrics(truth, estimate, volume, wavelengths):
    if truth.ndim != 2 or truth.shape != estimate.shape or truth.shape[1] != 2*len(wavelengths):
        raise ValueError('Expected aligned extinction/albedo wavelength channels')
    if not np.isfinite(truth).all() or not np.isfinite(estimate).all() or not np.isfinite(volume) or volume <= 0:
        raise ValueError('Invalid finite optical field or cell volume')
    extinction, albedo = truth[:, ::2], truth[:, 1::2]
    e, a = estimate[:, ::2], estimate[:, 1::2]
    if np.any(extinction < 0) or np.any((albedo < 0) | (albedo > 1)):
        raise ValueError('Nonphysical reference coefficients')
    output = []
    for i, wavelength in enumerate(wavelengths):
        cross = {}
        for name, actual, predicted in (
            ('extinction', extinction[:, i], e[:, i]),
            ('scattering', extinction[:, i]*albedo[:, i], e[:, i]*a[:, i]),
            ('absorption', extinction[:, i]*(1-albedo[:, i]), e[:, i]*(1-a[:, i]))):
            ref, est = float(actual.sum()*volume), float(predicted.sum()*volume)
            cross[name] = {'reference_m2': ref, 'estimate_m2': est,
                           'absolute_error_m2': abs(est-ref),
                           'relative_error': abs(est-ref)/abs(ref) if ref else None}
        output.append({'wavelength_m': wavelength, 'sampled_cross_sections': cross,
                       'extinction_rmse_m_inv': float(np.sqrt(np.mean((e[:, i]-extinction[:, i])**2))),
                       'albedo_rmse': float(np.sqrt(np.mean((a[:, i]-albedo[:, i])**2))),
                       'negative_extinction_fraction': float(np.mean(e[:, i] < 0)),
                       'invalid_albedo_fraction': float(np.mean((a[:, i] < 0) | (a[:, i] > 1)))})
    return output


def audit(dataset, predictions):
    if dataset['channel_order'] != ['extinction_m_inv', 'albedo']:
        raise ValueError('Unknown optical channel order')
    samples, records = dataset['test'], predictions['samples']
    if [r['sample_index'] for r in records] != list(range(len(samples))):
        raise ValueError('Prediction sample identities do not align')
    result = []
    for sample, record in zip(samples, records):
        truth = np.asarray(sample['y'], dtype=np.float64)
        volume = sample['cell_volume_m3']
        waves = dataset['wavelengths_m']
        row = {'sample_index': record['sample_index'], 'cloud_sha256': sample['cloud_sha256'],
               'sampled_cells': len(truth), 'total_grid_cells': sample['total_grid_cells']}
        row['reconstruction'] = {name: metrics(truth, np.asarray(values), volume, waves)
                                 for name, values in record['reconstruction'].items()}
        if 'query_reconstruction' in record:
            ix = np.asarray(record['query_indices'])
            if ix.ndim != 1 or ix.dtype.kind not in 'iu' or len(np.unique(ix)) != len(ix) or np.any((ix < 0) | (ix >= len(truth))):
                raise ValueError('Invalid held-out query indices')
            row['query'] = {name: metrics(truth[ix], np.asarray(values), volume, waves)
                            for name, values in record['query_reconstruction'].items()}
        result.append(row)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset', type=Path, required=True)
    p.add_argument('--predictions', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    raw = a.dataset.read_bytes()
    predictions = json.loads(a.predictions.read_text())
    digest = hashlib.sha256(raw).hexdigest()
    if predictions['input_sha256'] != digest:
        p.error('Prediction dataset hash mismatch')
    with a.output.open('x') as f:
        json.dump({'input_sha256': digest, 'scope': 'sampled cells only, not full-domain conservation unless all cells sampled',
                   'samples': audit(json.loads(raw), predictions)}, f, indent=2, allow_nan=False)
