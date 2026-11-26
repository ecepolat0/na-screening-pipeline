#!/usr/bin/env python3
"""
run_plip_batch.py  (v2)

Runs PLIP SEPARATELY (in an isolated subprocess) for every receptor+ligand
file in a complex-PDB directory and produces an XML report for each.

THE CRITICAL BUG IN v1:
    In single-input mode ('-f file.pdb -o dir -x') PLIP writes the XML as
    <dir>/report.xml; it does NOT NAME IT after the input file.
    v1 expected <dir>/<stem>_report.xml. The result:
      - all 500 files overwrote the same report.xml (one report survived),
      - since the expected file never appeared, every file was marked "ERROR",
      - with --jobs > 1 there was a parallel write race on the same file.
    v2 writes each complex into a SEPARATE subdirectory, then moves the XML to
    <out-dir>/<stem>_report.xml. That avoids the clash and keeps the naming
    reference_fingerprint.py expects.

OTHER v2 ADDITIONS:
  - --timeout on the subprocess (protection against hanging on a pathological
    molecule).
  - SILENT-FAILURE CHECK: PLIP can return code 0 while having detected no
    ligand at all (an empty report). The XML is parsed and the ligand binding
    site and interaction count are verified.
  - Composite ligand warning: PLIP may merge HETATMs that sit close together
    (e.g. Ca2+ + LIG -> 'CA-LIG'). This is reported; if needed you can split
    them with --plip-arg --breakcomposite.
  - All results (successful + failed) are written to a QC CSV.
  - Parallelism uses a ThreadPool rather than a ProcessPool: the work happens
    in a subprocess anyway, so threads are enough and use less memory.
  - --limit for a pilot run.

Usage:
    python run_plip_batch.py --in-dir top500_complex_pdb --out-dir top500_plip_out --limit 5
    python run_plip_batch.py --in-dir top500_complex_pdb --out-dir top500_plip_out --jobs 4
"""

import argparse
import csv
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def inspect_xml(xml_path: Path, resname: str):
    """
    Looks for the ligand binding site in the XML.
    Returns: (n_sites, n_interactions, composite_names, all_hetids)
    """
    try:
        root = ET.parse(str(xml_path)).getroot()
    except ET.ParseError as e:
        return 0, 0, [], [], f"XML parse error: {e}"

    n_sites = n_inter = 0
    composites, all_hetids = [], []
    for bs in root.iter("bindingsite"):
        hetid = (bs.findtext("identifiers/hetid") or "").strip()
        longname = (bs.findtext("identifiers/longname") or "").strip()
        all_hetids.append(hetid or longname)
        if resname not in (hetid, longname) and resname not in longname.split("-"):
            continue
        n_sites += 1
        if hetid != resname:
            composites.append(f"{hetid}/{longname}")
        inter = bs.find("interactions")
        if inter is not None:
            for group in inter:
                n_inter += len(list(group))
    return n_sites, n_inter, composites, all_hetids, ""


def run_plip_one(pdb_path: Path, out_dir: Path, extra_args, timeout: int, resname: str):
    work_dir = out_dir / f"_work_{pdb_path.stem}"
    if work_dir.exists():
        shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    cmd = ["plip", "-f", str(pdb_path), "-o", str(work_dir), "-x"] + list(extra_args)
    row = {
        "complex": pdb_path.name, "ok": False, "n_sites": 0,
        "n_interactions": 0, "composite": "", "other_ligands": "", "error": "",
    }
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        shutil.rmtree(work_dir, ignore_errors=True)
        row["error"] = f"timeout ({timeout}s)"
        return row
    except FileNotFoundError:
        shutil.rmtree(work_dir, ignore_errors=True)
        row["error"] = "the 'plip' command was not found (PATH?)"
        return row

    xmls = sorted(work_dir.glob("*.xml"))
    if not xmls:
        err = (res.stderr.strip() or res.stdout.strip() or "no XML was produced")
        row["error"] = err.splitlines()[-1][:300]
        shutil.rmtree(work_dir, ignore_errors=True)
        return row

    final_xml = out_dir / f"{pdb_path.stem}_report.xml"
    shutil.move(str(xmls[0]), str(final_xml))
    shutil.rmtree(work_dir, ignore_errors=True)

    n_sites, n_inter, composites, hetids, parse_err = inspect_xml(final_xml, resname)
    row["n_sites"] = n_sites
    row["n_interactions"] = n_inter
    row["composite"] = ";".join(composites)
    row["other_ligands"] = ";".join(sorted(set(h for h in hetids if h and h != resname)))
    if parse_err:
        row["error"] = parse_err
    elif n_sites == 0:
        row["error"] = f"the '{resname}' binding site is not in the XML (no ligand detected)"
    elif n_inter == 0:
        row["error"] = "there is a binding site but no interactions at all"
    row["ok"] = res.returncode == 0 and n_sites > 0 and n_inter > 0
    return row


def main():
    ap = argparse.ArgumentParser(description="Isolated PLIP runs for a set of complexes")
    ap.add_argument("--in-dir", required=True, help="output directory of merge_receptor_ligand.py")
    ap.add_argument("--out-dir", default="top500_plip_out", help="XML report output directory")
    ap.add_argument("--jobs", type=int, default=1, help="number of parallel jobs (default: 1)")
    ap.add_argument("--timeout", type=int, default=600, help="per-file time limit in seconds")
    ap.add_argument("--resname", default="LIG", help="ligand residue name (default: LIG)")
    ap.add_argument("--limit", type=int, default=0, help="process only the first N complexes (pilot)")
    ap.add_argument("--plip-arg", action="append", default=[],
                    help="extra argument for PLIP, repeatable (e.g. --plip-arg --breakcomposite)")
    ap.add_argument("--results-csv", default="plip_results.csv",
                    help="QC table for all files")
    args = ap.parse_args()

    in_dir, out_dir = Path(args.in_dir), Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pdb_files = sorted(p for p in in_dir.glob("*.pdb"))
    if not pdb_files:
        sys.exit(f"[ERROR] there is no .pdb file in {in_dir}")
    if args.limit:
        pdb_files = pdb_files[:args.limit]
        print(f"[PILOT] only the first {len(pdb_files)} complexes will be processed")

    rows = []

    def _work(p):
        return run_plip_one(p, out_dir, args.plip_arg, args.timeout, args.resname)

    if args.jobs > 1:
        with ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futures = {ex.submit(_work, p): p for p in pdb_files}
            for i, fut in enumerate(as_completed(futures), 1):
                row = fut.result()
                rows.append(row)
                print(f"[{i}/{len(pdb_files)}] {row['complex']}: "
                      f"{'OK' if row['ok'] else 'HATA'} "
                      f"({row['n_sites']} sites, {row['n_interactions']} interactions)")
    else:
        for i, p in enumerate(pdb_files, 1):
            row = _work(p)
            rows.append(row)
            print(f"[{i}/{len(pdb_files)}] {row['complex']}: "
                  f"{'OK' if row['ok'] else 'HATA'} "
                  f"({row['n_sites']} sites, {row['n_interactions']} interactions)")

    rows.sort(key=lambda r: r["complex"])
    with open(args.results_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n_ok = sum(1 for r in rows if r["ok"])
    n_comp = sum(1 for r in rows if r["composite"])
    print(f"\n{n_ok}/{len(rows)} succeeded.  QC table -> {args.results_csv}")
    if n_ok < len(rows):
        print("Examples of failures:")
        for r in rows:
            if not r["ok"]:
                print(f"  {r['complex']}: {r['error']}")
                if sum(1 for x in rows if not x["ok"]) > 10:
                    break
    if n_comp:
        print(f"\n[WARNING] in {n_comp} complexes the ligand was reported as COMPOSITE "
              "(PLIP merged nearby HETATMs).")
        print("        That breaks the fingerprint; retry with '--plip-arg --breakcomposite'.")
    if rows and rows[0]["other_ligands"]:
        print(f"\n[INFO] the XML also holds other binding sites: {rows[0]['other_ligands']}")
        print("        reference_fingerprint.py MUST filter these out "
              f"(only hetid == '{args.resname}').")


if __name__ == "__main__":
    main()
