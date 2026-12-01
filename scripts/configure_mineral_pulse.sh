#!/usr/bin/env bash
# Called only inside a fresh copy of the upstream injectionChannel tutorial.
# Synthetic prescribed-source benchmark; not terrain entrainment or CESAM.
set -eo pipefail
command -v foamDictionary
set_entry() {
    foamDictionary "$1" -entry "$2" -set "$3"
    printf '%s %s = ' "$1" "$2"
    foamDictionary "$1" -entry "$2" -value
}
cloud=constant/cloudProperties
set_entry "$cloud" constantProperties/rho0 2650
# Edit both injectors explicitly: foamDictionary expands model inheritance.
for model in model1 model2; do
    base=subModels/injectionModels/$model
    set_entry "$cloud" "$base/nParticle" 100
    set_entry "$cloud" "$base/parcelsPerSecond" 20000
    set_entry "$cloud" "$base/duration" 0.02
    set_entry "$cloud" "$base/sizeDistribution/min" 1e-6
    set_entry "$cloud" "$base/sizeDistribution/max" 20e-6
    set_entry "$cloud" "$base/sizeDistribution/mu" 10e-6
    set_entry "$cloud" "$base/sizeDistribution/sigma" 3e-6
done
# The upstream channel has zero gravity; include the native buoyancy force.
set_entry constant/g value '(0 -9.81 0)'
set_entry "$cloud" subModels/particleForces/gravity '{}'
# Dynamic viscosity 1.8e-5 Pa s at the upstream air density of 1.2 kg/m³.
set_entry constant/physicalProperties nu 1.5e-5
set_entry system/controlDict writeInterval 0.01
# Preserve end time, native mesh/flow, MPPIC solver, rebound and escape rules.
