"""Strict source-specific ingestion of the original Niger CESAM observations.

Keep the two declared time axes independent; no offset estimation, alignment,
negative-absorbance clipping, or conversion of absorbance to optical depth.
"""
import argparse
import hashlib
import json
import re
from math import isfinite
from pathlib import Path
from scripts.source_acquisition import read_bounded_file

MASS_NAMES=("MCtot","MC(<2µm)","MC(2-5µm)","MC(>5µm)","Deff")
ORIGIN="seconds since 2014-02-17 10:28:39 Local time"


def parse_edf(raw, kind):
    lines=raw.decode("utf-8-sig").splitlines()
    names=tuple(f"abs{i}" for i in range(1,94)) if kind=="ftir" else MASS_NAMES if kind=="mass" else None
    if names is None:
        raise ValueError("Unsupported source schema")
    boundaries=[i for i,l in enumerate(lines) if re.fullmatch(r"&+",l)]
    if len(boundaries)!=1:
        raise ValueError("Expected one EDF data delimiter")
    end=boundaries[0]
    header=lines[:end]
    def value(key):
        hits=[line.split("=",1)[1] for line in header if line.startswith(key+"=")]
        if len(hits)!=1:
            raise ValueError(f"Missing or duplicate header {key}")
        return hits[0]
    if value("EXPERIMENT")!="Niger dust" or value("NAME_OF_PLATFORM")!="CESAM":
        raise ValueError("Experiment identity mismatch")
    if value("UNITS(0)")!=ORIGIN or value("COLUMN 0")!="TIME" or int(value("NUMBER OF COLUMNS"))!=len(names)+1:
        raise ValueError("Unexpected time or column schema")
    channels=[]
    for i,name in enumerate(names,1):
        if value(f"SHORT_NAME({i})")!=name or value(f"COLUMN {i}")!=name:
            raise ValueError("Column identity mismatch")
        unit=value(f"UNITS({i})")
        description=value(f"DESCRIPTION({i})")
        if value(f"MISSING_VALUE({i})")!="-9999":
            raise ValueError("Unexpected missing-value sentinel")
        item={"name":name,"original_unit":unit,"description":description,
              "accuracy_rel":value(f"ACCURACY_REL({i})")}
        if kind=="ftir":
            wave=740+8*(i-1)
            if unit!="a.u." or description!=f"aerosol absorbance from FTIR at {wave} cm-1":
                raise ValueError("Unexpected FTIR spectral channel")
            item.update(wavenumber_cm_inv=wave,wavelength_m=.01/wave,unit="a.u.")
        else:
            if unit!=("µm" if i==5 else "µg m-3"):
                raise ValueError("Unexpected mass or diameter unit")
            item["unit"]="m" if i==5 else "kg m-3"
        channels.append(item)
    rows=[]
    for line in lines[end+1:]:
        if not line.strip():
            continue
        data=list(map(float,line.split()))
        if len(data)!=len(names)+1 or not all(isfinite(v) for v in data):
            raise ValueError("Malformed EDF data row")
        time=data[0]
        if time<0 or (rows and time<=rows[-1]["time_s"]):
            raise ValueError("Invalid EDF time axis")
        values=[]
        for i,v in enumerate(data[1:]):
            if v==-9999:
                values.append(None)
            elif kind=="mass":
                if v<0:
                    raise ValueError("Negative physical mass or diameter")
                values.append(v*(1e-6 if i==4 else 1e-9))
            else:
                values.append(v)
        rows.append({"time_s":time,"values":values})
    valid=[r["time_s"] for r in rows if any(v is not None for v in r["values"])]
    if not valid:
        raise ValueError("No observations")
    return {"kind":kind,"time_origin":ORIGIN,"channels":channels,"rows":rows,
            "valid_time_range_s":[min(valid),max(valid)],"valid_rows":len(valid),
            "missing_values":sum(v is None for row in rows for v in row["values"]),
            "negative_observations":sum(v is not None and v<0 for row in rows for v in row["values"])}


def overlap(a,b):
    if a["time_origin"]!=b["time_origin"]:
        raise ValueError("Distinct time origins")
    lo=max(a["valid_time_range_s"][0],b["valid_time_range_s"][0])
    hi=min(a["valid_time_range_s"][1],b["valid_time_range_s"][1])
    return {"overlap_s":[lo,hi] if lo<=hi else None,
            "gap_s":max(0.,lo-hi),
            "joint_calibration_permitted":False,
            "status":"nonoverlapping recorded windows" if lo>hi else "overlap alone does not verify time alignment"}


def ingest(root):
    root=Path(root)
    manifest=json.loads(read_bounded_file(root/"manifest.json", max_bytes=1024**2))
    if not manifest["passed"] or manifest["doi"].casefold()!="10.25326/fajb-0944":
        raise ValueError("Require verified Niger acquisition")
    results={}
    for name,kind in (("Niger_FTIR.edf","ftir"),("Niger_mass_concentration_Deff.edf","mass")):
        rows=[r for r in manifest["files"] if r["name"]==name]
        if len(rows)!=1 or not rows[0]["verified"]:
            raise ValueError("Missing verified measurement")
        expected=rows[0]["expected_bytes"]
        if type(expected) is not int or not 0 < expected <= 2*1024**2:
            raise ValueError("Invalid measurement byte budget")
        raw=read_bounded_file(root/name, max_bytes=expected)
        if len(raw)!=rows[0]["expected_bytes"] or hashlib.sha256(raw).hexdigest()!=rows[0]["sha256"]:
            raise ValueError("Measurement bytes differ from acquisition evidence")
        results[kind]=parse_edf(raw,kind)
        results[kind]["sha256"]=rows[0]["sha256"]
    return {"doi":manifest["doi"],"measurements":results,
            "temporal_alignment":overlap(results["ftir"],results["mass"]),
            "scope":"observed original time axes; no inferred offset, injection rate or optical-depth conversion"}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    report=ingest(a.source)
    with a.output.open("x") as f:
        json.dump(report,f,indent=2,ensure_ascii=False,allow_nan=False)
    print(json.dumps({"measurements":{k:{x:v for x,v in row.items() if x not in ("rows","channels")}
                                     for k,row in report["measurements"].items()},
                      "temporal_alignment":report["temporal_alignment"]},indent=2))
