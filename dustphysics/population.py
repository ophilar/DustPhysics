"""Exact-rational reference discretization of a closed, well-mixed population.

Pivots are particle masses; populations are number densities. Kernels have
units volume/time. This is a finite-grid, forward-Euler reference, not a
continuum solver or a closure for unresolved collision products.
"""
from bisect import bisect_left
from fractions import Fraction

def rational(value):
    if not isinstance(value, (int, Fraction)):
        raise TypeError("Reference inputs must be integers or exact fractions")
    return Fraction(value)

def grid_masses(pivots):
    masses = tuple(map(rational, pivots))
    if not masses or masses[0] <= 0 or any(a >= b for a, b in zip(masses, masses[1:])):
        raise ValueError("Mass pivots must be positive and strictly increasing")
    return masses

def remap(masses, mass):
    """Return sparse (pivot index, weight) pairs preserving count and mass."""
    mass = rational(mass)
    if mass < masses[0] or mass > masses[-1]:
        raise ValueError("Product lies outside the mass grid")
    i = bisect_left(masses, mass)
    if masses[i] == mass:
        return ((i, Fraction(1)),)
    left, right = masses[i-1], masses[i]
    return ((i-1, (right-mass)/(right-left)), (i, (mass-left)/(right-left)))

def pivot_weights(pivots, mass):
    return remap(grid_masses(pivots), mass)

def coagulation_step(pivots, number_density, kernel, dt):
    """Advance binary sticking on a closed grid with a symmetric kernel.

    Reject unrepresented products and steps that exceed available populations;
    no clipping, mass sinks or implicit collision-efficiency assumptions.
    The supplied kernel must already include sticking efficiency.
    """
    masses = grid_masses(pivots)
    n = tuple(map(rational, number_density))
    k = tuple(tuple(map(rational, row)) for row in kernel)
    dt = rational(dt)
    size = len(masses)
    if len(n) != size or len(k) != size or any(len(row) != size for row in k):
        raise ValueError("Population/kernel dimensions must match the grid")
    if dt < 0 or any(v < 0 for v in n):
        raise ValueError("Time and number densities must be nonnegative")
    if any(k[i][j] < 0 or k[i][j] != k[j][i] for i in range(size) for j in range(size)):
        raise ValueError("Kernel must be symmetric and nonnegative")
    losses = [Fraction(0) for _ in n]
    gains = losses.copy()
    for i in range(size):
        for j in range(i, size):
            events = dt * k[i][j] * n[i] * n[j]
            if i == j:
                events /= 2
            if not events:
                continue
            losses[i] += events
            losses[j] += events
            for index, weight in remap(masses, masses[i]+masses[j]):
                gains[index] += events * weight
    if any(loss > available for loss, available in zip(losses, n)):
        raise ValueError("Time step exceeds gross-loss positivity bound")
    return tuple(v-loss+gain for v, loss, gain in zip(n, losses, gains))
