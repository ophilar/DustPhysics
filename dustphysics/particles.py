"""Isolated spherical particles in the low-Reynolds-number Stokes regime.

Inputs are SI. Arithmetic enclosures do not certify regime selection, empirical slip
correction validity, collision efficiency and uncertainty must be established
externally. Brownian and differential-settling encounter rates are separate
limiting kernels, not a generally additive combined collision model.
"""
from dataclasses import dataclass
from math import exp, isfinite, pi

BOLTZMANN_DECIMAL = "1.380649e-23"
BOLTZMANN = float(BOLTZMANN_DECIMAL)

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

def slip_correction(diameter,mean_free_path,constant,exponential):
    kn=2*mean_free_path/diameter
    return 1+kn*(constant("1.257")+constant("0.4")*exponential(-constant("1.1")/kn))

def slip_factor(particle, gas):
    return slip_correction(particle.diameter,gas.mean_free_path,float,exp)

def relaxation_time(particle, gas):
    return particle.density*particle.diameter**2*slip_factor(particle, gas)/(18*gas.viscosity)

def diffusion_value(diameter,temperature,viscosity,slip,circle,kb):
    return kb*temperature*slip/(3*circle*viscosity*diameter)

def diffusivity(particle, gas):
    return diffusion_value(particle.diameter,gas.temperature,gas.viscosity,slip_factor(particle,gas),pi,BOLTZMANN)

def settling_value(diameter,density,gas_density,viscosity,gravity,slip):
    return (density-gas_density)*gravity*diameter**2*slip/(18*viscosity)

def settling_velocity(particle, gas, gravity):
    """Signed downward velocity including buoyancy (gravity >= 0)."""
    if not isfinite(gravity) or gravity < 0:
        raise ValueError("Gravity magnitude must be finite and nonnegative")
    # Cancel particle density analytically before evaluation. Near neutral
    # buoyancy the subtraction of nearby represented densities is exact
    # (Sterbenz's lemma); subtracting a rounded ratio from one is not.
    return settling_value(particle.diameter,particle.density,gas.density,gas.viscosity,gravity,slip_factor(particle,gas))

def brownian_value(radius,first_diffusion,second_diffusion,circle):
    return 4*circle*radius*(first_diffusion+second_diffusion)

def differential_settling_value(radius,first_velocity,second_velocity,circle):
    return circle*radius**2*abs(first_velocity-second_velocity)

def brownian_encounter_kernel(first, second, gas):
    """Continuum diffusion-limited encounter rate, absorbing contact."""
    radius = (first.diameter+second.diameter)/2
    return brownian_value(radius,diffusivity(first,gas),diffusivity(second,gas),pi)

def settling_encounter_kernel(first, second, gas, gravity):
    """Geometric differential-settling encounter rate without flow deflection."""
    radius = (first.diameter+second.diameter)/2
    return differential_settling_value(radius,settling_velocity(first,gas,gravity),settling_velocity(second,gas,gravity),pi)
