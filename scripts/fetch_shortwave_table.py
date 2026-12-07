"""Acquire the publisher's Table 4 workbook for independent reconciliation."""
import argparse
import hashlib
import json
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile
from defusedxml import ElementTree
from scripts.source_acquisition import fetch_source, inspect_archive, read_bounded_file

def reconcile(raw, data):
    """Compare every individual sample and spectral uncertainty to Table 4."""
    if hashlib.sha256(raw).hexdigest() != data["publisher_table_sha256"]:
        raise ValueError("Publisher workbook changed; review source before updating the digest")
    # Parse only the reviewed workbook; no formula evaluation or external links.
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(BytesIO(raw)) as workbook:
        strings = ["".join(node.itertext()) for node in
                   ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"), forbid_dtd=True).findall("s:si", ns)]
        sheet = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"), forbid_dtd=True)
    cells = {}
    for cell in sheet.findall(".//s:sheetData/s:row/s:c", ns):
        value = cell.findtext("s:v", namespaces=ns)
        if cell.find("s:f", ns) is not None:
            raise ValueError("Unexpected formula in publisher table")
        if value is not None:
            cells[cell.attrib["r"]] = strings[int(value)] if cell.get("t") == "s" else float(value)
    if [cells[c+"1"] for c in "ABCDK"] != ["Sample", "nSW", "σnSW", "k", "σk"]:
        raise ValueError("Unexpected Table 4 headers")
    for group in ("DEFGHIJ", "KLMNOPQ"):
        wavelengths = [round(float(cells[c+"2"].split()[0])*1000) for c in group]
        if wavelengths != data["wavelengths_nm"]:
            raise ValueError("Unexpected Table 4 wavelength grid")
    # Table 4 contains 19 individual rows plus regional/summary aggregates.
    indices = [5,6,7,8,9,11,12,13,15,16,17,19,20,22,24,25,27,28,30]
    expected = []
    for i in indices:
        values = [cells[c+str(i)] for c in "ABCDEFGHIJKLMNOPQ"]
        expected.append({"name": values[0], "n_sw": values[1], "sigma_n_sw": values[2],
                         "k": values[3:10], "sigma_k": values[10:17]})
    if data["samples"] != expected:
        raise ValueError("Individual samples or uncertainties differ from publisher Table 4")
    return {"samples_verified": len(expected), "wavelengths_verified": len(data["wavelengths_nm"]),
            "numeric_values_verified": sum(2+len(row["k"])+len(row["sigma_k"]) for row in expected)}


def acquire(inventory, output):
    data = json.loads(read_bounded_file(inventory, max_bytes=1024**2))
    url = data["publisher_table"]
    raw, resolved = fetch_source(url, allowed_hosts={"acp.copernicus.org"},
                                 max_download_bytes=5*1024**2)
    members = inspect_archive(raw, max_uncompressed_bytes=20*1024**2)
    names = {row["name"] for row in members}
    if not {"[Content_Types].xml", "xl/workbook.xml"} <= names:
        raise ValueError("Expected publisher XLSX workbook")
    reconciliation = reconcile(raw, data)
    report = {"doi": data["doi"], "requested_url": url, "resolved_url": resolved,
              "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw),
              "members": members, "scope": "publisher workbook and all individual nominal values and reported uncertainties reconciled",
              **reconciliation}
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    (output/"table4.xlsx").write_bytes(raw)
    (output/"source.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    acquire(args.inventory, args.output)
