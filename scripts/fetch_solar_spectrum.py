"""Acquire RTSOS's native TSIS-1 full-spectrum extension from LASP."""
import argparse
import csv
from hashlib import sha256
import io
import json
from math import isfinite
from pathlib import Path

from scripts.source_acquisition import fetch_source

NAME="tsis1_hsrs_binned_fs.csv"
URL="https://lasp.colorado.edu/lisird/latis/dap/"+NAME


def acquire(output):
    raw,resolved=fetch_source(URL,allowed_hosts={"lasp.colorado.edu"},max_download_bytes=30000000)
    # RTSOS SUNLREADIN requires a header and exactly 199885 triples.
    reader=csv.reader(io.StringIO(raw.decode("utf-8-sig")))
    header=next(reader)
    count=0
    first=previous=None
    for row in reader:
        if len(row)!=3:
            raise ValueError("Unexpected TSIS native column count")
        wavelength,irradiance,uncertainty=map(float,row)
        if not all(isfinite(x) for x in (wavelength,irradiance,uncertainty)) or wavelength<=0 or irradiance<0 or uncertainty<0:
            raise ValueError("Invalid solar spectrum")
        if previous is not None and wavelength<=previous:
            raise ValueError("Non-increasing native solar wavelengths")
        if first is None:
            first=wavelength
        previous=wavelength
        count+=1
    if len(header)!=3 or count!=199885 or not first<10000<previous:
        raise ValueError(f"Unexpected native TSIS grid: {count}, {first}, {previous}")
    output.mkdir()
    (output/NAME).write_bytes(raw)
    report={"source":resolved,"doi":"10.25980/249q-fs39","sha256":sha256(raw).hexdigest(),
            "header":header,"rows":count,"wavelength_range_nm":[first,previous]}
    (output/"source.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    acquire(p.parse_args().output)


def node_irradiance(directory, wavelengths_nm):
    """Sample the verified TSIS-1 binned reference, in its native units.

    The returned positive factors weight linear unit-irradiance transport.
    Relative weights do not depend on conversion from per nm to per metre.
    No atmosphere or ground-level spectrum is inferred.
    """
    import numpy as np
    source=json.loads((directory/"source.json").read_text())
    raw=(directory/NAME).read_bytes()
    if sha256(raw).hexdigest()!=source["sha256"]:
        raise ValueError("Solar reference hash mismatch")
    reader=csv.reader(io.StringIO(raw.decode("utf-8-sig")))
    header=next(reader)
    if header!=source["header"]:
        raise ValueError("Solar reference header mismatch")
    rows=np.asarray([[float(v) for v in row] for row in reader],dtype=float)
    nodes=np.asarray(wavelengths_nm,dtype=float)
    if nodes.min()<rows[0,0] or nodes.max()>rows[-1,0]:
        raise ValueError("Solar nodes outside the reference spectrum")
    factors=np.interp(nodes,rows[:,0],rows[:,1])
    if not np.all(np.isfinite(factors)) or np.any(factors<=0):
        raise ValueError("Require positive finite node irradiances")
    return factors,source
