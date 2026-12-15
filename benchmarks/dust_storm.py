"""Prescribed radial dust-storm evolution; reuse native planetary optics."""
import argparse
from hashlib import sha256
import json
from math import exp, expm1, fsum, isclose, isfinite
from pathlib import Path
import re


def column_density(column, height, scale_height, layers):
    """Cell-average exponential density, normalized to the supplied column mass."""
    if (type(layers) is not int or not 1 <= layers <= 4096
            or not all(isfinite(x) for x in (column,height,scale_height))
            or column < 0 or height <= 0 or scale_height <= 0):
        raise ValueError("Invalid atmospheric column")
    dz=height/layers
    weights=[exp(-i*dz/scale_height)*(-expm1(-dz/scale_height)) for i in range(layers)]
    total=fsum(weights)
    if not total > 0 or dz <= 0:
        raise ValueError("Unrepresentable atmospheric layers")
    rho=[column*(w/total)/dz for w in weights]
    if not all(isfinite(v) for v in rho) or not isclose(fsum(v*dz for v in rho),column,rel_tol=1e-12,abs_tol=0.):
        raise ArithmeticError("Column mass conservation failed")
    return rho


def snapshots(case, optics, digest):
    radius,height=case['radius_m'],case['height_m']
    if not all(isfinite(x) for x in (radius,height,radius+height)) or not 0<radius<radius+height:
        raise ValueError("Invalid planetary radius")
    nodes=optics['spectral']
    if not 2<=len(nodes)<=4096:
        raise ValueError("Require bounded spectral nodes")
    if any(len(case[k])!=len(nodes) for k in ('gas_vertical_tau','rayleigh_vertical_tau','stellar_irradiance_w_m2_m')):
        raise ValueError("Atmospheric spectral inventory differs from optics")
    reflectance=case['surface_reflectance']
    if not isfinite(reflectance) or not 0<=reflectance<=1:
        raise ValueError("Invalid surface reflectance")
    layers=case['layers']
    scale=case['scale_height_m']
    phases=case['phases']
    if not 1<=len(phases)<=32:
        raise ValueError("Require bounded storm phases")
    times=[p['time_s'] for p in phases]
    if any(not isfinite(t) or t<0 for t in times) or any(a>=b for a,b in zip(times,times[1:])):
        raise ValueError("Require strictly increasing storm times")
    for phase in phases:
        column=phase['column_mass_kg_m2']
        rho=column_density(column,height,scale,layers)
        spectral=[]
        diagnostics=[]
        for j,node in enumerate(nodes):
            wave=node['wavelength_m']
            gas,rayleigh,stellar=(case[k][j] for k in ('gas_vertical_tau','rayleigh_vertical_tau','stellar_irradiance_w_m2_m'))
            a,s=node['absorption_m2_kg'],node['scattering_m2_kg']
            if not all(isfinite(x) and x>=0 for x in (gas,rayleigh,stellar,a,s)) or not isfinite(wave) or wave<=0:
                raise ValueError("Invalid spectral storm coefficients")
            dust_tau=column*(a+s)
            total_tau=fsum((dust_tau,gas,rayleigh))
            if not isfinite(total_tau):
                raise ValueError("Unrepresentable storm optical depth")
            spectral.append(dict(wavelength_m=wave,gas_absorption_m_inv=column_density(gas,height,scale,layers),
                rayleigh_scattering_m_inv=column_density(rayleigh,height,scale,layers),
                surface_reflectance=reflectance,stellar_irradiance_w_m2_m=stellar))
            diagnostics.append(dict(wavelength_m=wave,dust_vertical_tau=dust_tau,total_vertical_tau=total_tau,
                                    direct_vertical_transmittance=exp(-total_tau)))
        scene=dict(schema='dustphysics.spherical-scene.v1',radius_m=radius,outer_radius_m=radius+height,
                   particle_density_kg_m3=rho,spectral=spectral,angular=case['angular'],camera=case['camera'],
                   stellar_direction=case['stellar_direction'],optics_sha256=digest)
        yield scene,dict(time_s=phase['time_s'],column_mass_kg_m2=column,vertical_optics=diagnostics)


def prepare(config, name, output):
    from dustphysics.aerosol import export_optics
    from dustphysics.coupling import MaterialSample
    from scripts.source_acquisition import read_bounded_file, sha256_file
    raw=read_bounded_file(config,max_bytes=1024**2)
    spec=json.loads(raw)
    if not re.fullmatch(r'[a-z0-9_]+',name) or name not in spec['scenarios']:
        raise ValueError("Unknown storm scenario")
    case=spec['scenarios'][name]
    material=spec['material']
    counts={row['diameter_m']:row['number_weight'] for row in spec['population']}
    if len(counts)!=len(spec['population']):
        raise ValueError("Duplicate particle diameters")
    output=Path(output)
    output.mkdir()
    optics_path=output/'optics.json'
    optics=export_optics(optics_path,counts=counts,density_kg_m3=material['density_kg_m3'],
        spectrum=[MaterialSample(**row) for row in material['spectrum']],
        material_sha256=sha256(raw).hexdigest(),material_reference=material['reference'])
    frames=[]
    for i,(scene,diagnostics) in enumerate(snapshots(case,optics,sha256_file(optics_path))):
        path=output/f'scene_{i:03d}.json'
        with path.open('x') as stream:
            json.dump(scene,stream,allow_nan=False)
        frames.append(dict(scene=path.name,scene_sha256=sha256_file(path),**diagnostics))
    report=dict(complete=True,scenario=name,scope=case['scope'],config_sha256=sha256(raw).hexdigest(),
                optics_sha256=sha256_file(optics_path),frames=frames,
                model='prescribed radial mass-column evolution; no prediction of wind, entrainment or weather')
    with (output/'report.json').open('x') as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--name',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(prepare(args.config,args.name,args.output),allow_nan=False))
