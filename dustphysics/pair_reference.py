"""Collinear two-sphere specialization of the finite-cluster reference."""
from math import isfinite
from .cluster_reference import cluster_reference

def pair_reference(constituent, separation_m, cosine):
    """Identical spheres parallel to incident propagation; m² sr⁻¹."""
    if not isfinite(separation_m) or separation_m<2*constituent.radius_m:
        raise ValueError("Require non-overlapping identical spheres")
    return cluster_reference(constituent,[(0,0,0),(0,0,separation_m)],
                             cosine,0.0,max_pairs=1)
