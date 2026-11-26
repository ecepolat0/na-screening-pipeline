"""
Sorts QuickVina2-GPU docking output written into a single directory
(all batches included) by affinity (kcal/mol).

USAGE:
    python sort_affinities.py <docking_output_dir> [-o out.csv]

Example (for several receptors):
    python sort_affinities.py ~/docking/3TI3_output
    python sort_affinities.py ~/docking/3CL0_output -o 3CL0_sorted.csv
"""

import argparse
import glob
import csv
from pathlib import Path


def best_affinity(pdbqt_path):
    """Returns the best (mode 1) affinity value in a PDBQT output file."""
    with open(pdbqt_path, errors="ignore") as f:
        for line in f:
            if line.startswith("REMARK VINA RESULT"):
                # Format: REMARK VINA RESULT:    -8.3      0.000      0.000
                return float(line.split()[3])
    return None  # if no affinity was found (corrupt file etc.)


def main():
    parser = argparse.ArgumentParser(description="Sorts docking output by affinity.")
    parser.add_argument("output_dir", help="directory holding the PDBQT output files")
    parser.add_argument(
        "-o", "--out",
        help="output CSV filename (default: <dir_name>_sorted.csv)",
        default=None,
    )
    args = parser.parse_args()

    output_dir = args.output_dir
    output_csv = args.out or f"{Path(output_dir).name}_sorted.csv"

    pdbqt_files = glob.glob(f"{output_dir}/*.pdbqt")
    if not pdbqt_files:
        print(f"WARNING: no .pdbqt file found in '{output_dir}'.")
        return

    results = []
    skipped = []

    for pdbqt_file in pdbqt_files:
        aff = best_affinity(pdbqt_file)
        ligand_name = Path(pdbqt_file).stem
        if aff is not None:
            results.append((ligand_name, aff))
        else:
            skipped.append(pdbqt_file)

    # Most negative = strongest binding -> sort ascending
    results.sort(key=lambda x: x[1])

    with open(output_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ligand", "affinity_kcal_mol"])
        writer.writerows(results)

    print(f"{len(results)} ligands sorted -> {output_csv}")
    if skipped:
        print(f"WARNING: no affinity found in {len(skipped)} files (first 5): {skipped[:5]}")

    print("\nTop 10 ligands:")
    for name, aff in results[:10]:
        print(f"  {name:30s}  {aff:.2f} kcal/mol")


if __name__ == "__main__":
    main()
