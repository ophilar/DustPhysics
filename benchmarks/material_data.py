"""Sample published laboratory optical constants with upstream provenance."""
import argparse,json,subprocess,shutil
from pathlib import Path
from dataclasses import asdict
from dustphysics.material_data import TabulatedMaterial
from dustphysics.scattering import SphereCase,mie_sphere

RECORDS=(
    "database/data/main/SiO2/nk/Franta.yml",
    "database/data/main/Al2O3/nk/Franta.yml",
)

def run(database,output,wavelengths):
    database=Path(database).resolve()
    output=Path(output)
    found=shutil.which("git")
    if found is None or not Path(found).is_absolute():
        raise RuntimeError("Require an absolute trusted Git executable")
    git=str(Path(found).resolve(strict=True))
    revision=subprocess.check_output([git,"-C",str(database),"rev-parse","HEAD"],text=True,timeout=60).strip()
    if subprocess.check_output([git,"-C",str(database),"status","--porcelain"],text=True,timeout=60).strip():
        raise ValueError("Refuse modified upstream optical database")
    tables=[TabulatedMaterial.from_yaml(database/path) for path in RECORDS]
    samples=[]
    evidence=[]
    for w in wavelengths:
        values=[table.sample(w) for table in tables]
        samples.append({"wavelength_m":w,"materials":[[v.n,v.k] for v in values]})
        efficiencies=[asdict(mie_sphere(SphereCase(1e-7,w,v.n,v.k))) for v in values]
        evidence.append({"wavelength_m":w,"sphere_radius_m":1e-7,"efficiencies":efficiencies})
    output.mkdir(parents=True,exist_ok=False)
    (output/"spectrum.json").write_text(json.dumps(samples,indent=2,allow_nan=False))
    report={"scope":"fused silica plate and evaporated alumina film; measurement-informed tabulations, not natural dust",
            "database":"https://github.com/polyanskiy/refractiveindex.info-database",
            "database_revision":revision,"database_license":"CC0-1.0",
            "database_doi":"10.1038/s41597-023-02898-2",
            "interpolation":"linear in vacuum wavelength; no extrapolation; unit-index host",
            "materials":[{"path":path,"sha256":table.source_sha256,
                "reference":table.reference,"comments":table.comments,
                "wavelength_range_m":[table.rows[0][0],table.rows[-1][0]]}
                for path,table in zip(RECORDS,tables)],
            "samples":samples,"mie_screening":evidence}
    (output/"provenance.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--database",required=True)
    p.add_argument("--output",required=True)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--wavelengths",nargs="+",type=float)
    group.add_argument("--wavelengths-from",type=Path)
    a=p.parse_args()
    wavelengths=a.wavelengths if a.wavelengths is not None else [row["wavelength_m"] for row in json.loads(a.wavelengths_from.read_text())]
    if not wavelengths or len(set(wavelengths))!=len(wavelengths):
        raise ValueError("Distinct wavelength samples required")
    run(a.database,a.output,wavelengths)
