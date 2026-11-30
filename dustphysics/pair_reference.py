"""Collinear two-sphere specialization of the finite-cluster reference."""
from .cluster_reference import cluster_reference

def pair_reference(constituent, separation_m, cosine):
    """Identical spheres parallel to incident propagation; m² sr⁻¹."""
    return cluster_reference(constituent,[(0,0,0),(0,0,separation_m)],
                             cosine,0.0,max_pairs=1)
