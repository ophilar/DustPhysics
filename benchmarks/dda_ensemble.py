"""Bounded pilot of native coupled scattering across independent realizations.

Reuse the same source ensemble and per-configuration ADDA verification.
The sample size is a pilot, not a statistically converged population estimate.
"""
import argparse,json
from pathlib import Path
from statistics import mean,stdev
from .dda_cluster import benchmark

def run(executable,source,output,angular_input):
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    # Predeclared subset, selected without looking at scattering outcomes.
    # All use original +z incidence, not orientation-averaged Maxwell results.
    plan=[(1,0),(1,1),(1,2),(2,0),(2,1),(2,2)]
    report={"scope":"six synthetic finite clusters; fixed incidence; pilot only",
            "plan":plan,"resolutions":[12,16],"cases":[],"accepted":False}
    for experiment,replicate in plan:
        result=benchmark(executable,source,output/f"fraction-{experiment}-replicate-{replicate}",
                         angular_input,experiment_index=experiment,replicate_index=replicate,
                         resolutions=(12,16),max_box_voxels=6000000)
        final=result["attempts"][-1]
        report["cases"].append({"experiment_index":experiment,"replicate_index":replicate,
          "solid_fraction":result["solid_fraction"],"accepted":result["accepted"],
          "native_to_incoherent":final["cross_sections_m2"]["scattering"]/result["incoherent_scattering_m2"],
          "native_to_coherent":1+final["relative_to_coherent"],
          "coherent_to_incoherent":result["coherent_uncoupled_scattering_m2"]/result["incoherent_scattering_m2"],
          "max_polarization_energy_residual":max(final["polarization_energy_balance_relative"].values()),
          "max_grid_difference":max(final["successive_relative_errors"]),
          "max_polarization_grid_difference":max(max(v) for v in final["polarization_successive_relative_errors"].values()),
          "reference_quadrature_error":result["quadrature_history"][-1]["coherent_successive_relative_error"]})
        (output/"ensemble.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    report["summaries"]=[]
    for experiment in (1,2):
        rows=[r for r in report["cases"] if r["experiment_index"]==experiment]
        summary={"solid_fraction":rows[0]["solid_fraction"],"n":len(rows),
                 "accepted":all(r["accepted"] for r in rows)}
        for key in ("native_to_incoherent","native_to_coherent","coherent_to_incoherent"):
            values=[row[key] for row in rows]
            summary[key]={"mean":mean(values),"sample_sd":stdev(values)}
        report["summaries"].append(summary)
    report["accepted"]=all(row["accepted"] for row in report["summaries"])
    (output/"ensemble.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report["summaries"],indent=2))
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("adda","source","output","angular-input"):
        p.add_argument("--"+name,required=True)
    a=p.parse_args()
    raise SystemExit(0 if run(a.adda,a.source,a.output,a.angular_input)["accepted"] else 1)
