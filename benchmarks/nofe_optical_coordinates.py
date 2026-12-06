"""Research coordinate chart: square roots of absorption and scattering.

The inverse guarantees nonnegative coefficients and optical balance, but not
integrated cross-section conservation. No test truth or global total is used.
"""
import copy
import numpy as np


def encode(values):
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 2 or values.shape[1] % 2 or not np.isfinite(values).all():
        raise ValueError('Expected finite extinction/albedo pairs')
    e, a = values[:, ::2], values[:, 1::2]
    if np.any(e < 0) or np.any((a < 0) | (a > 1)) or np.any((e == 0) & (a != 0)):
        raise ValueError('Nonphysical optical coefficients')
    out = np.empty_like(values)
    out[:, ::2] = np.sqrt(e * (1-a))
    out[:, 1::2] = np.sqrt(e * a)
    return out


def decode(values):
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 2 or values.shape[1] % 2 or not np.isfinite(values).all():
        raise ValueError('Expected finite absorption/scattering coordinates')
    absorption, scattering = values[:, ::2]**2, values[:, 1::2]**2
    e = absorption + scattering
    if not np.isfinite(e).all():
        raise ValueError('Nonfinite decoded extinction')
    out = np.empty_like(values)
    out[:, ::2] = e
    out[:, 1::2] = np.divide(scattering, e, out=np.zeros_like(e), where=e > 0)
    return out


def transform_dataset(dataset):
    if dataset['channel_order'] != ['extinction_m_inv', 'albedo']:
        raise ValueError('Unknown source channel order')
    data = copy.deepcopy(dataset)
    data['channel_order'] = ['sqrt_absorption_m_inv', 'sqrt_scattering_m_inv']
    for split in ('train', 'test'):
        for sample in data[split]:
            sample['y'] = encode(sample['y']).tolist()
    return data


def decode_predictions(predictions):
    records = copy.deepcopy(predictions)
    for record in records:
        for key in ('reconstruction', 'query_reconstruction'):
            if key in record:
                record[key] = {name: decode(values).tolist() for name, values in record[key].items()}
    return records
