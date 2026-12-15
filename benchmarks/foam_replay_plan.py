"""Authoritative particle replay and spectral artifact selection."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import sys


def broad_visible_response(scene):
    """The configured broad-run camera grid, shared by planning and replay."""
    spec=scene["imaging"]["broad_visible_response"]
    source=Path(spec["path"])
    response=json.loads(source.read_text())
    step=spec["step_nm"]
    if step not in (5,10,20) or response["wavelengths_nm"]!=list(range(400,701,5)):
        raise ValueError("Invalid broad visible reference grid")
    return source,step,[w for w in response["wavelengths_nm"] if (w-400)%step==0]


def profile_controls(scene, profile):
    """Single authority for the existing one-level profile inheritance."""
    from copy import deepcopy
    profiles=scene["imaging"]["profiles"]
    controls=profiles[profile]
    if "refines" in controls:
        parent=profiles[controls["refines"]]
        if "refines" in parent:
            raise ValueError("Require one-level refinement of a canonical acquisition profile")
        controls={**parent,**{key:value for key,value in controls.items() if key!="refines"}}
    return deepcopy(controls)


def admit_broad_population(scene, profile, source):
    """Bound exact phase storage by admitted native size population.

    Keep historical 24-class resource settings unchanged. The 64-class
    experiment uses the same exact-size phase path, with explicit bounds.
    """
    from math import prod
    provenance=source.get("size_distribution_provenance")
    if not isinstance(provenance,dict):
        raise ValueError("Broad profiles require a broad-population source artifact")
    count=len({row["diameter_m"] for row in source["sources"]})
    if count not in (24,64) or count!=len(provenance["bands"])*provenance["bins_per_band"]:
        raise ValueError("Require an admitted 24- or 64-class prescribed population")
    if count==64:
        controls=profile_controls(scene,profile)
        phase=scene["imaging"]["phase"]
        overrides=controls["phase_overrides"]
        overrides.update(max_components=count,
            max_weight_bytes=(count-1)*prod(scene["grid"]["shape"])*4,
            max_table_values=count*(phase["max_intervals"]+1)*16)
        scene["imaging"]["profiles"][profile]=controls
    return count


def particle_matrix(replay, scene, kind, *, source_run_id, reference_run_id=None):
    plan=replay["particle_replay"]
    nodes=plan["diagnostic_nodes"]
    def rows(profiles, source=None):
        return [{"mode":mode,"wavelength_nm":wave,"profile":profile,
                 **({"source_run_id":source} if source is not None else {})}
                for mode,wave in nodes.items() for profile in profiles]
    responses=scene["imaging"]["cloud"]["spectral_responses"]
    def spectral_rows(profiles,source=None):
        return [{"mode":mode,"wavelength_nm":"all","profile":profile,
                 **({"source_run_id":source} if source is not None else {})}
                for profile in profiles for mode in responses]
    if type(source_run_id) is not int or source_run_id<=0:
        raise ValueError("Require explicit successful native source run ID")
    if kind in ("full","parcel"):
        if type(reference_run_id) is not int or reference_run_id<=0 or reference_run_id==source_run_id:
            raise ValueError("Require distinct explicit reference run ID")
    elif reference_run_id is not None:
        raise ValueError("Reference run ID applies only to paired comparisons")
    if kind=="full":
        result=rows(plan["camera_profiles"]+plan["dense_profiles"],source_run_id)
        result.extend(spectral_rows(plan["spectral_regression_profiles"],reference_run_id))
    elif kind=="parcel":
        result=[row for source in (reference_run_id,source_run_id)
                for row in rows(plan["physical_profiles"],source)]
    elif kind=="broad":
        result=rows(["cloud_broad_dense"])
        result.append({"mode":"visible","wavelength_nm":nodes["visible"],"profile":"cloud_broad_ground_solar"})
    elif kind=="broad_spectral":
        result=[{"mode":mode,"wavelength_nm":"all","profile":profile}
                for profile in ("cloud_broad_dense","cloud_broad_ground_solar")
                for mode in (("visible","thermal") if profile=="cloud_broad_dense" else ("visible",))]
    elif kind=="native":
        result=rows(plan["physical_profiles"]+plan["dense_profiles"])
    elif kind=="manual":
        result=spectral_rows([plan["spectral_profile"]])
        result.extend({**row,"snapshot_label_s":label}
                      for label in plan["time_labels_s"] for row in rows([plan["time_profile"]]))
    else:
        raise ValueError("Unknown replay experiment")
    result=[{"source_run_id":source_run_id,**row} for row in result]
    if not result or any(row["profile"] not in scene["imaging"]["profiles"] for row in result):
        raise ValueError("Invalid acquisition plan")
    if len({json.dumps(row,sort_keys=True) for row in result})!=len(result):
        raise ValueError("Duplicate acquisition")
    return {"include":result}


ARTIFACT=re.compile(r"particle-optical-evidence-(visible|thermal)-(all|[0-9]+)-(cloud_[a-z0-9_]+)((?:-t[0-9]+(?:\.[0-9]+)?)?(?:-run[0-9]+)?)")


def spectral_matrix(names, scene, replay):
    """Group by band, profile, time and source; report incomplete diagnostics."""
    groups=defaultdict(set)
    profiles=scene["imaging"]["profiles"]
    def expected_nodes(mode,profile):
        if (mode=="visible" and profile.startswith("cloud_broad_")
                and not profile_controls(scene,profile).get("coarse_preview_response")):
            return set(broad_visible_response(scene)[2])
        return set(scene["imaging"]["cloud"]["spectral_responses"][mode]["wavelengths_nm"])
    for name in names:
        match=ARTIFACT.fullmatch(name.strip())
        if match is None:
            if name.startswith("particle-optical-evidence-") and "-cloud_" in name:
                raise ValueError(f"Unrecognized cloud artifact identity: {name}")
            continue
        mode,wave,profile,suffix=match.groups()
        if profile not in profiles:
            raise ValueError(f"Unknown cloud profile {profile}")
        key=(mode,profile,suffix)
        nodes=expected_nodes(mode,profile) if wave=="all" else {int(wave)}
        if nodes & groups[key]:
            raise ValueError(f"Duplicate spectral node: {name}")
        groups[key].update(nodes)
    complete=[]
    diagnostics=[]
    responses=scene["imaging"]["cloud"]["spectral_responses"]
    plan=replay["particle_replay"]
    partial=set(plan["physical_profiles"]+plan["dense_profiles"]+plan["camera_profiles"]+[plan["time_profile"],"cloud_broad_dense","cloud_broad_ground_solar"])
    for (mode,profile,suffix),actual in sorted(groups.items()):
        expected=expected_nodes(mode,profile)
        if not actual<=expected:
            raise ValueError(f"Unexpected spectral nodes in {(mode,profile,suffix)}")
        identity={"mode":mode,"profile":profile,"suffix":suffix}
        if actual==expected:
            complete.append(identity)
        elif profile in partial or profile_controls(scene,profile).get("wavelength_nm") is not None:
            diagnostics.append({**identity,"available":sorted(actual),"missing":sorted(expected-actual)})
        else:
            raise ValueError(f"Incomplete spectral band {identity}: missing {sorted(expected-actual)}")
    return {"include":complete},diagnostics


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=("full","parcel","native","broad","broad_spectral","manual","spectral"))
    p.add_argument("--replay",type=Path,default=Path("benchmarks/foam_replay_config.json"))
    p.add_argument("--scene",type=Path,default=Path("benchmarks/vehicle-sightlines.json"))
    p.add_argument("--source-run-id",type=int)
    p.add_argument("--reference-run-id",type=int)
    a=p.parse_args()
    replay=json.loads(a.replay.read_text())
    scene=json.loads(a.scene.read_text())
    if a.kind=="spectral":
        matrix,diagnostics=spectral_matrix(sys.stdin.read().splitlines(),scene,replay)
        print(json.dumps({"monochromatic_diagnostics":diagnostics},sort_keys=True),file=sys.stderr)
    else:
        matrix=particle_matrix(replay,scene,a.kind,source_run_id=a.source_run_id,reference_run_id=a.reference_run_id)
    print(json.dumps(matrix,separators=(",",":")))


if __name__=="__main__":
    main()
