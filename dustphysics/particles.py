"""Isolated spherical particles in the low-Reynolds-number Stokes regime.

Inputs are SI. Binary64 screening only: regime selection, empirical slip
correction validity, collision efficiency and uncertainty must be established
externally. Brownian and differential-settling encounter rates are separate
limiting kernels, not a generally additive combined collision model.
"""
from dataclasses import dataclass
from math import exp, isfinite, pi

BOLTZMANN = 1.380649e-23

def positive(value):
    return isfinite(value) and value > 0

@dataclass(frozen=True)
class Gas:
    temperature: float
    viscosity: float
    density: float
    mean_free_path: float

    def __post_init__(self):
        if not all(positive(v) for v in (self.temperature, self.viscosity, self.density, self.mean_free_path)):
            raise ValueError("Gas properties must be finite and positive")

@dataclass(frozen=True)
class Sphere:
    diameter: float
    density: float

    def __post_init__(self):
        if not all(positive(v) for v in (self.diameter, self.density)):
            raise ValueError("Sphere diameter and density must be finite and positive")

    @property
    def mass(self):
        return pi*self.density*self.diameter**3/6

def slip_factor(particle, gas):
    kn = 2*gas.mean_free_path/particle.diameter
    return 1+kn*(1.257+0.4*exp(-1.1/kn))

def relaxation_time(particle, gas):
    return particle.density*particle.diameter**2*slip_factor(particle, gas)/(18*gas.viscosity)

def diffusivity(particle, gas):
    return BOLTZMANN*gas.temperature*slip_factor(particle, gas)/(3*pi*gas.viscosity*particle.diameter)

def settling_velocity(particle, gas, gravity):
    """Signed downward velocity including buoyancy (gravity >= 0)."""
    if not isfinite(gravity) or gravity < 0:
        raise ValueError("Gravity magnitude must be finite and nonnegative")
    # Cancel particle density analytically before evaluation. Near neutral
    # buoyancy the subtraction of nearby represented densities is exact
    # (Sterbenz's lemma); subtracting a rounded ratio from one is not.
    return (particle.density-gas.density)*gravity*particle.diameter**2*slip_factor(particle,gas)/(18*gas.viscosity)

def brownian_encounter_kernel(first, second, gas):
    """Continuum diffusion-limited encounter rate, absorbing contact."""
    radius = (first.diameter+second.diameter)/2
    return 4*pi*radius*(diffusivity(first, gas)+diffusivity(second, gas))

def settling_encounter_kernel(first, second, gas, gravity):
    """Geometric differential-settling encounter rate without flow deflection."""
    radius = (first.diameter+second.diameter)/2
    return pi*radius**2*abs(settling_velocity(first, gas, gravity)-settling_velocity(second, gas, gravity))
