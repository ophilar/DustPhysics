"""Strict adapter for upstream refractiveindex.info tabulated nk records.

No dispersion formulas, extrapolation, implicit anisotropy averaging or
host-medium conversion. Source records describe absolute indices in vacuum;
the sampled values are appropriate to the unit-index lossless host only.
"""
from dataclasses import dataclass
from scripts.source_acquisition import read_bounded_file
from math import isfinite
import hashlib

@dataclass(frozen=True)
class TabulatedMaterial:
    source_sha256: str
    reference: str
    comments: str
    rows: tuple

    @classmethod
    def from_yaml(cls,path,*,max_bytes=16*1024**2):
        import yaml
        raw=read_bounded_file(path,max_bytes=max_bytes)
        record=yaml.safe_load(raw)
        blocks=record["DATA"]
        if len(blocks)!=1 or blocks[0]["type"]!="tabulated nk":
            raise ValueError("Require a single explicit tabulated nk record")
        rows=[]
        for line in blocks[0]["data"].splitlines():
            if not line.strip():
                continue
            w,n,k=map(float,line.split())
            if not all(isfinite(v) for v in (w,n,k)) or w<=0 or n<=0 or k<0:
                raise ValueError("Nonphysical optical constant row")
            rows.append((w*1e-6,n,k))
        if len(rows)<2 or any(a[0]>=b[0] for a,b in zip(rows,rows[1:])):
            raise ValueError("Require strictly increasing wavelengths")
        if not record.get("REFERENCES") or not record.get("COMMENTS"):
            raise ValueError("Require source reference and material description")
        return cls(hashlib.sha256(raw).hexdigest(),record["REFERENCES"],
                   record["COMMENTS"],tuple(rows))

    def sample(self,wavelength_m):
        """Explicit piecewise-linear interpolation in vacuum wavelength, SI."""
        from bisect import bisect_left
        from .coupling import MaterialSample
        if not isfinite(wavelength_m) or not self.rows[0][0]<=wavelength_m<=self.rows[-1][0]:
            raise ValueError("Wavelength outside tabulated range; extrapolation prohibited")
        i=bisect_left(self.rows,wavelength_m,key=lambda row:row[0])
        if self.rows[i][0]==wavelength_m:
            _,n,k=self.rows[i]
        else:
            a,b=self.rows[i-1],self.rows[i]
            weight=(wavelength_m-a[0])/(b[0]-a[0])
            n=(1-weight)*a[1]+weight*b[1]
            k=(1-weight)*a[2]+weight*b[2]
        return MaterialSample(wavelength_m,n,k)
