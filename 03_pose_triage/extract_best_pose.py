#!/usr/bin/env python3
"""
extract_best_pose.py

For every ligand in the hit list, picks the pose with the best (most negative)
affinity across the three replicates and writes it out to a separate directory
as a single-model PDBQT file.

ASSUMPTIONS - update the CONFIG section to match your own layout:
  1. The file given with --csv must ALREADY be filtered to your hit list
     (e.g. the output of reconcile_triplicates.py) and contain at least
     these columns:
       ligand_id, affinity_rep1, affinity_rep2, affinity_rep3
     If your column names differ, update REP_COLUMNS / LIGAND_ID_COLUMN below.
  2. The raw QuickVina2-GPU output of each replicate is organised as:
       <REP_DIR_TEMPLATE.format(rep=1)>/<ligand_id>_out.pdbqt
     (e.g. docking_results/rep1/LIG00001_out.pdbqt)
     If your directory layout differs, update REP_DIR_TEMPLATE and
     PDBQT_FILENAME_TEMPLATE.
  3. In every PDBQT file the best pose is MODEL 1 and the file holds several
     MODEL blocks sorted by affinity (the standard Vina/QVGPU output).

The script extracts MODEL 1 only, and compares the affinity on the
REMARK VINA RESULT line against the value in the CSV, warning on any
mismatch (a small sanity check).
"""

import argparse
import csv
import re
from pathlib import Path

# ===========================================================================
# CONFIG -- edit for your own project
# ===========================================================================
REP_COLUMNS = {
    1: "affinity_rep1",
    2: "affinity_rep2",
    3: "affinity_rep3",
}
LIGAND_ID_COLUMN = "ligand_id"
REP_DIR_TEMPLATE = "docking_results/rep{rep}"      # path to the replicate directories
PDBQT_FILENAME_TEMPLATE = "{ligand_id}_out.pdbqt"  # filename inside a replicate directory
AFFINITY_TOLERANCE = 0.05  # kcal/mol, tolerance for the CSV vs PDBQT comparison
# ===========================================================================


def parse_model1_affinity(pdbqt_text: str):
    """Returns the REMARK VINA RESULT affinity of the first MODEL block in a PDBQT."""
    match = re.search(r"REMARK VINA RESULT:\s*(-?\d+\.?\d*)", pdbqt_text)
    return float(match.group(1)) if match else None


def extract_model1(pdbqt_text: str) -> str:
    """
    Returns the first MODEL...ENDMDL block only.
    If the file carries no MODEL/ENDMDL tags (single-pose file), returns the
    whole content unchanged.
    """
    if "MODEL" not in pdbqt_text:
        return pdbqt_text

    lines = pdbqt_text.splitlines(keepends=True)
    out_lines = []
    started = False
    for line in lines:
        if line.startswith("MODEL"):
            if started:  # stop once we reach the second MODEL line
                break
            started = True
        out_lines.append(line)
        if started and line.startswith("ENDMDL"):
            break
    return "".join(out_lines)


def main():
    parser = argparse.ArgumentParser(
        description="Picks and extracts the best pose across three replicates for each hit ligand."
    )
    parser.add_argument("--csv", required=True, help="reconciled CSV holding the hit ligands")
    parser.add_argument("--out-dir", default="top500_best_pose_pdbqt", help="output directory")
    parser.add_argument(
        "--manifest",
        default="top500_best_pose_manifest.csv",
        help="log file recording which replicate/affinity was chosen for each ligand",
    )
    parser.add_argument("--dry-run", action="store_true", help="only show the choices, write no files")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    n_ok, n_missing, n_mismatch = 0, 0, 0

    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ligand_id = row[LIGAND_ID_COLUMN]

            # find the best (most negative) affinity across the three replicates
            rep_affinities = {}
            for rep, col in REP_COLUMNS.items():
                val = row.get(col, "")
                if val not in ("", None):
                    rep_affinities[rep] = float(val)

            if not rep_affinities:
                print(f"[WARNING] {ligand_id}: no affinity found for any replicate, skipping")
                n_missing += 1
                continue

            best_rep = min(rep_affinities, key=rep_affinities.get)
            best_affinity_csv = rep_affinities[best_rep]

            pdbqt_path = Path(REP_DIR_TEMPLATE.format(rep=best_rep)) / PDBQT_FILENAME_TEMPLATE.format(
                ligand_id=ligand_id
            )

            if not pdbqt_path.exists():
                print(f"[MISSING] {ligand_id}: {pdbqt_path} not found")
                n_missing += 1
                continue

            pdbqt_text = pdbqt_path.read_text(errors="replace")
            model1_affinity = parse_model1_affinity(pdbqt_text)

            if model1_affinity is not None and abs(model1_affinity - best_affinity_csv) > AFFINITY_TOLERANCE:
                print(
                    f"[MISMATCH] {ligand_id}: CSV={best_affinity_csv} kcal/mol, "
                    f"PDBQT MODEL 1={model1_affinity} kcal/mol (rep{best_rep})"
                )
                n_mismatch += 1

            if not args.dry_run:
                model1_text = extract_model1(pdbqt_text)
                out_path = out_dir / f"{ligand_id}.pdbqt"
                out_path.write_text(model1_text)

            manifest_rows.append(
                {
                    "ligand_id": ligand_id,
                    "chosen_rep": best_rep,
                    "affinity_csv": best_affinity_csv,
                    "affinity_pdbqt_model1": model1_affinity,
                    "rep1": rep_affinities.get(1, ""),
                    "rep2": rep_affinities.get(2, ""),
                    "rep3": rep_affinities.get(3, ""),
                }
            )
            n_ok += 1

    with open(args.manifest, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "ligand_id",
                "chosen_rep",
                "affinity_csv",
                "affinity_pdbqt_model1",
                "rep1",
                "rep2",
                "rep3",
            ],
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(f"\nDone: {n_ok} ligands processed, {n_missing} missing files, {n_mismatch} affinity mismatches.")
    print(f"Output directory: {out_dir}")
    print(f"Manifest: {args.manifest}")


if __name__ == "__main__":
    main()
