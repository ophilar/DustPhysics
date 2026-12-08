"""Create a local, offline HTML viewer of a completed cloud imaging replay.

Uses existing radiance arrays and filter metrics without rerunning transport.
The physical quantities, units and fixed filter angles come from the report.
"""
import argparse
from base64 import b64encode
from html import escape
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import Normalize
from scripts.source_acquisition import read_bounded_file, inspect_archive_file
from dustphysics.stokes_archive import load_stokes_frame, load_float_array
from zipfile import ZipFile


def image_grid(data, prefix, angles, shape, max_frame_bytes):
    observed=load_stokes_frame(data,prefix+"_observed",shape=shape,max_frame_bytes=max_frame_bytes)
    if observed.ndim!=3 or observed.shape[-1]!=4 or not np.isfinite(observed).all():
        raise ValueError("Expected finite HxWx4 observed Stokes image")
    intensity=observed[...,0]
    filtered=[load_float_array(data,f"{prefix}_linear_{a:g}",shape=shape[:2],
                               max_frame_bytes=max_frame_bytes) for a in angles]
    if any(a.shape!=intensity.shape or not np.isfinite(a).all() for a in filtered):
        raise ValueError("Invalid filtered image")
    vmin=min(0.,float(intensity.min()),*(float(a.min()) for a in filtered))
    vmax=max(float(intensity.max()),*(float(a.max()) for a in filtered))
    scale=Normalize(vmin,vmax)
    signed=max(float(np.abs(observed[...,1:]).max()),np.finfo(float).tiny)
    polarization=Normalize(-signed,signed)
    maps=[("Unfiltered I",intensity,"inferno",scale),
          *[(f"Linear {a:g}°",img,"inferno",scale) for a,img in zip(angles,filtered)],
          *[(name,observed[...,i],"RdBu_r",polarization)
            for i,name in enumerate(("Q","U","V"),1)],
          ("Degree of linear polarization",load_float_array(data,prefix+"_dolp",shape=shape[:2],max_frame_bytes=max_frame_bytes,allow_nan=True),"viridis",Normalize(0,1)),
          ("Angle of linear polarization (rad)",load_float_array(data,prefix+"_aolp_rad",shape=shape[:2],max_frame_bytes=max_frame_bytes,allow_nan=True),"twilight",Normalize(-np.pi/2,np.pi/2))]
    figure=Figure(figsize=(12,3.0*((len(maps)+2)//3)),layout="constrained")
    FigureCanvasAgg(figure)
    for i,(title,img,cmap,norm) in enumerate(maps,1):
        if np.asarray(img).shape!=intensity.shape:
            raise ValueError("Image map shape mismatch")
        axis=figure.add_subplot((len(maps)+2)//3,3,i)
        artist=axis.imshow(np.ma.masked_invalid(img),cmap=cmap,norm=norm,interpolation="nearest")
        axis.set_title(title,fontsize=10)
        axis.set_xticks([])
        axis.set_yticks([])
        figure.colorbar(artist,ax=axis,shrink=.75)
    out=BytesIO()
    figure.savefig(out,format="png",dpi=115)
    return b64encode(out.getvalue()).decode("ascii")


def number(value):
    return "undefined" if value is None else f"{value:.6g}"


def case_html(data,view,case,units,shape,max_frame_bytes):
    title=f'{view["view"]["name"]} · {view["wavelength_m"]*1e9:g} nm · reference τ {view["loading"]["requested_reference_tau"]} · {case["name"]}'
    illumination=view.get("illumination")
    if illumination is not None:
        title+=" · "+illumination["name"]
    angles=[a["angle_deg"] for a in case["analyzers"]]
    if not angles:
        raise ValueError("No declared analyzer angles")
    png=image_grid(data,case["array_prefix"],angles,shape,max_frame_bytes)
    pixel_count=shape[0]*shape[1]
    no_filter_rejection=0. if case["unfiltered_radiance_sum"]>0 else None
    rows=f'<tr><td>No filter</td><td>{number(case["mean_intensity"])}</td><td>{number(no_filter_rejection)}</td></tr>'
    rows+="".join("<tr>"+"".join(f"<td>{escape(number(x))}</td>" for x in
        (a["angle_deg"],a["filtered_radiance_sum"]/pixel_count,a["rejection_percent"]))+"</tr>" for a in case["analyzers"])
    return f'''<details><summary>{escape(title)}</summary>
<p>Central optical depth: {number(view["central_sightline_tau"])} · Mean I: {number(case["mean_intensity"])} {escape(units)} · Global ideal maximum analyzer attenuation: {number(case["ideal_global_max_rejection_percent"])}%</p>
<img alt="Stokes and analyzer maps for this condition" loading="lazy" src="data:image/png;base64,{png}">
<table><thead><tr><th>Angle (°)</th><th>Mean radiance</th><th>Rejection (%)</th></tr></thead><tbody>{rows}</tbody></table>
</details>
'''


def render_dashboard(evidence,output,*,max_archive_bytes):
    evidence=Path(evidence)
    report=json.loads(read_bounded_file(evidence/"report.json",max_bytes=16*1024**2))
    if report.get("complete") is not True or report.get("objective")!="cloud":
        raise ValueError("Require complete cloud acquisition report")
    source=evidence/"stokes.npz"
    inspect_archive_file(source,max_archive_bytes=max_archive_bytes,max_uncompressed_bytes=max_archive_bytes)
    imaging=report["configuration"]["imaging"]
    shape=(imaging["film_height"],imaging["film_width"],4)
    conditions=0
    with ZipFile(source) as data, Path(output).open("x",encoding="utf-8") as html:
        html.write("""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>DustPhysics — cloud optics</title><style>
body{font:16px system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;background:#f5f7fa;color:#182331}
details{background:white;margin:1rem 0;padding:1rem;border:1px solid #d9e0e8;border-radius:8px}
summary{cursor:pointer;font-weight:600}img{max-width:100%;height:auto}
table{border-collapse:collapse;width:100%}td,th{border-bottom:1px solid #d9e0e8;padding:.5rem;text-align:right}
</style><h1>DustPhysics — cloud optics</h1>""")
        # Older complete reports predate the explicit metric label.
        # Infer only from their declared radiation component; never relabel
        # thermal emission as scattered-light rejection.
        if "analyzer_metric_scope" not in report:
            scopes={"external_scattering":"external scattering rejection",
                    "total_thermal_observed":"total observed attenuation, not external scattering rejection"}
            report["analyzer_metric_scope"]=scopes[report["radiation_component"]]
        for key in ("profile","mode","radiation_component","analyzer_metric_scope","native_variant","scope","radiance_units"):
            html.write(f"<p><b>{escape(key.replace('_',' ').title())}:</b> {escape(str(report[key]))}</p>")
        html.write("<p>Expand a condition. Unfiltered and filtered intensity maps share a radiance scale within that condition. Polarization components share a signed scale. Images are native diagnostic pixels, not photographs. Analyzer attenuation is relative to the same acquisition without a filter (0% for a nonzero signal). For total thermal observed acquisitions it is not external scattered-light rejection.</p>")
        for view in report["views"]:
            for case in view["cloud_cases"]:
                html.write(case_html(data,view,case,report["radiance_units"],shape,max_archive_bytes))
                conditions+=1
        if not conditions:
            raise ValueError("No cloud conditions available")
        html.write("</html>")
    return conditions


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--max-archive-bytes",type=int,required=True)
    args=parser.parse_args()
    print(f"Rendered {render_dashboard(args.evidence,args.output,max_archive_bytes=args.max_archive_bytes)} cloud conditions")


if __name__=="__main__":
    main()
