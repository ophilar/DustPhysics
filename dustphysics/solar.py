"""Ground-level ASTM G173-03 spectral reference and explicit sky approximation."""
from math import cos, radians, pi, isfinite
import numpy as np


def ground_spectral_illumination(reference, wavelengths_nm, *, ground_albedo):
    """Derive an isotropic diffuse sky/ground closure from tilted global and DNI.

    This is not a measured horizontal diffuse spectrum or angular sky map.
    The reference surface faces the sun. Lambertian ground and isotropic sky
    are explicit assumptions. Output irradiance/radiance per metre of wavelength.
    """
    if not isfinite(ground_albedo) or not 0<=ground_albedo<=1:
        raise ValueError("Require ground albedo in [0,1]")
    if reference["columns"]!=["wavelength_nm","extraterrestrial","global_37deg","direct_normal"] or reference["units"]!="W m^-2 nm^-1":
        raise ValueError("Unexpected reference spectrum convention")
    data=np.asarray(reference["rows"],dtype=float)
    nodes=np.asarray(wavelengths_nm,dtype=float)
    if (data.ndim!=2 or data.shape[1]!=4 or len(data)<2
            or not np.all(np.isfinite(data)) or np.any(data<0)
            or np.any(np.diff(data[:,0])<=0) or nodes.ndim!=1 or not nodes.size
            or not np.all(np.isfinite(nodes)) or np.any(np.diff(nodes)<=0)
            or nodes[0]<data[0,0] or nodes[-1]>data[-1,0]):
        raise ValueError("Invalid or unsupported ground spectrum")
    zenith,tilt=reference["solar_zenith_deg"],reference["plane_tilt_deg"]
    if not (0<=zenith<90 and 0<=tilt<=90):
        raise ValueError("Require valid reference geometry")
    cz,ct,ci=cos(radians(zenith)),cos(radians(tilt)),cos(radians(zenith-tilt))
    sky_view=(1+ct)/2
    ground_view=(1-ct)/2
    global_tilt=np.interp(nodes,data[:,0],data[:,2])*1e9
    direct=np.interp(nodes,data[:,0],data[:,3])*1e9
    diffuse=(global_tilt-direct*(ci+ground_albedo*cz*ground_view))/(sky_view+ground_albedo*ground_view)
    if np.any(diffuse<=0) or np.any(direct<=0):
        raise ValueError("Ground closure requires positive diffuse and direct spectra")
    ground=ground_albedo*(diffuse+direct*cz)/pi
    return [{"wavelength_nm":float(w),"sky_radiance":float(d/pi),
             "ground_radiance":float(g),"direct_irradiance":float(e)}
            for w,d,g,e in zip(nodes,diffuse,ground,direct,strict=True)]
