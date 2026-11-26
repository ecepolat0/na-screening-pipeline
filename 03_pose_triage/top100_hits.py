"""
Extracts a separate top-100 hit list per condition (water configuration,
WT/mutant) from QuickVina2-GPU docking output.

ASSUMPTIONS (check them against your own setup):
- There is one PDBQT output file per ligand (after docking).
- Inside the file, the "REMARK VINA RESULT:" line carries the affinity of the
  best pose (mode 1) as its first number (kcal/mol, more negative = better).
  Verify this on a single file first:
    grep "RESULT" one_example_file.pdbqt
- The ligand ID is derived from the filename (e.g. "molecule_0001_out.pdbqt" ->
  "molecule_0001"). Change the extract_ligand_id function to match your own
  naming scheme.

REPLICATE WARNING:
If you use an adaptive 2-then-3 replicate strategy, run this script SEPARATELY
FOR EACH REPLICATE, then merge the results with pandas and take the mean or the
most consistent score -- never treat a single replicate as the final affinity.
"""

import re
import csv
import argparse
from pathlib import Path


def extract_affinity(pdbqt_path: Path):
    """Pulls the affinity of the best pose (mode 1) out of a PDBQT file."""
    with open(pdbqt_path, "r") as f:
        for line in f:
            if "RESULT:" in line:
                match = re.search(r"RESULT:\s*(-?\d+\.?\d*)", line)
                if match:
                    return float(match.group(1))
    return None  # if no affinity was found


def extract_ligand_id(filename: str) -> str:
    """Extracts the ligand ID from the filename - adapt to your own naming scheme."""
    return filename.replace("_out.pdbqt", "").replace(".pdbqt", "")


def extract_parent_id(ligand_id: str) -> str:
    """Strips the variant/tautomer/protonation/stereo suffix and returns the PARENT ID of the molecule.
    MAKE SURE TO CHECK/EDIT THIS FOR YOUR OWN NAMING SCHEME. The pattern below tries to cover the
    common shapes (molecule_0001_var2, molecule_0001-3, molecule_0001_state1,
    molecule_0001_tautomer2) - if it does not match the real pattern of your Gypsum-DL output you
    will need to fix it."""
    return re.sub(r'([_-](var|variant|tautomer|state|stereo|protonation)?\d+)$', '', ligand_id, flags=re.IGNORECASE)


def count_heavy_atoms(pdbqt_path: Path) -> int:
    """Counts the heavy atoms in the first pose (mode 1) - polar hydrogens (HD) excluded.
    Nonpolar hydrogens are not separate atoms in a PDBQT anyway (united-atom)."""
    count = 0
    with open(pdbqt_path, "r") as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break  # end of the first pose, do not count the others
            if line.startswith(("ATOM", "HETATM")):
                parts = line.split()
                atom_type = parts[-1] if parts else ""
                if not atom_type.upper().startswith("H"):
                    count += 1
    return count


def print_distribution_summary(values, metric_name="affinity_kcal_mol"):
    """Summarises the distribution of the given metric (percentiles) - to see whether it piles up.
    It gives finer resolution in the top region (0.5/1/2/5 percentiles), because the hit
    selection decision is usually made exactly there."""
    if not values:
        return
    scores = sorted(values)
    n = len(scores)

    def pct(p):
        idx = min(n - 1, int(n * p))
        return scores[idx]

    print(f"  {n} molecules in total ({metric_name}).")
    print(f"  min:             {scores[0]:.3f}")
    print(f"  0.5th percentile: {pct(0.005):.3f}  (~{int(n*0.005)} molecules)")
    print(f"  1st percentile:   {pct(0.01):.3f}  (~{int(n*0.01)} molecules)")
    print(f"  2nd percentile:   {pct(0.02):.3f}  (~{int(n*0.02)} molecules)")
    print(f"  5th percentile:   {pct(0.05):.3f}  (~{int(n*0.05)} molecules)")
    print(f"  10th percentile:  {pct(0.10):.3f}")
    print(f"  25th percentile:  {pct(0.25):.3f}")
    print(f"  median:           {pct(0.50):.3f}")
    print(f"  75th percentile:  {pct(0.75):.3f}")
    print(f"  max:             {scores[-1]:.3f}")


def build_top_hits(docked_dir: str, condition_label: str, top_n: int = None,
                    threshold: float = None, rank_by: str = "affinity",
                    dedupe_variants: bool = False):
    """Scans every docked PDBQT file in one condition directory and ranks them by the chosen metric.

    rank_by: "affinity" (raw Vina score, lower=better) or "le" (ligand efficiency,
             -affinity/heavy_atom_count, higher=better - corrects for the size
             advantage of large/flexible molecules).
    top_n: how many molecules to take (rank-based cutoff). None means no limit.
    threshold: with rank_by="affinity" it means "<=threshold" (e.g. -9.0), with
               rank_by="le" it means ">=threshold" (e.g. 0.3).
    dedupe_variants: if True, when the same parent molecule (as determined by
               extract_parent_id) has several variants (tautomer/protonation/stereo), keeps only
               the best-scoring one - top_n then means "top_n unique molecules".
    """
    docked_dir = Path(docked_dir)
    if not docked_dir.exists():
        print(f"WARNING: directory not found -> {docked_dir}")
        return []

    results = []
    for pdbqt_file in docked_dir.glob("*.pdbqt"):
        affinity = extract_affinity(pdbqt_file)
        if affinity is None:
            print(f"Warning: no affinity found -> {pdbqt_file.name}")
            continue
        heavy_atoms = count_heavy_atoms(pdbqt_file)
        le = round(-affinity / heavy_atoms, 4) if heavy_atoms else None
        ligand_id = extract_ligand_id(pdbqt_file.name)
        results.append({
            "ligand_id": ligand_id,
            "parent_id": extract_parent_id(ligand_id),
            "affinity_kcal_mol": affinity,
            "heavy_atom_count": heavy_atoms,
            "ligand_efficiency": le,
            "condition": condition_label,
        })

    if rank_by == "le":
        results = [r for r in results if r["ligand_efficiency"] is not None]
        results.sort(key=lambda x: x["ligand_efficiency"], reverse=True)  # larger = better
        metric_key, metric_name = "ligand_efficiency", "ligand_efficiency"
    else:
        results.sort(key=lambda x: x["affinity_kcal_mol"])  # smaller (more negative) = better
        metric_key, metric_name = "affinity_kcal_mol", "affinity_kcal_mol"

    print(f"[{condition_label}] distribution ({metric_name}, per variant, before dedupe):")
    print_distribution_summary([r[metric_key] for r in results], metric_name)

    if dedupe_variants:
        seen_parents = set()
        deduped = []
        for r in results:
            if r["parent_id"] not in seen_parents:
                seen_parents.add(r["parent_id"])
                deduped.append(r)
        print(f"  Variant merging: {len(results)} variants -> {len(deduped)} unique molecules")
        results = deduped
        print(f"[{condition_label}] distribution ({metric_name}, AFTER dedupe, per unique molecule):")
        print_distribution_summary([r[metric_key] for r in results], metric_name)
        print(f"[{condition_label}] distribution ({metric_name}, after dedupe, unique molecules):")
        print_distribution_summary([r[metric_key] for r in results], metric_name)

    if threshold is not None:
        if rank_by == "le":
            results = [r for r in results if r["ligand_efficiency"] >= threshold]
        else:
            results = [r for r in results if r["affinity_kcal_mol"] <= threshold]
        print(f"  remaining after the threshold ({threshold}): {len(results)}")

    if top_n is not None:
        results = results[:top_n]

    return results


def save_to_csv(hits, output_path: str):
    fieldnames = ["ligand_id", "parent_id", "affinity_kcal_mol", "heavy_atom_count",
                  "ligand_efficiency", "condition"]
    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(hits)
    print(f"{len(hits)} hits written -> {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Extracts a top-N or threshold-based hit list for one condition from QuickVina2-GPU docking output."
    )
    parser.add_argument("docked_dir", help="Directory holding the docked PDBQT files")
    parser.add_argument("condition_label", help="Label for this condition, e.g. WT_1water")
    parser.add_argument("--rank_by", choices=["affinity", "le"], default="affinity",
                         help="affinity: raw Vina score. le: ligand efficiency (size-normalised).")
    parser.add_argument("--top_n", type=int, default=None,
                         help="How many hits to take (rank-based cutoff). Defaults to 100 when --threshold is not given.")
    parser.add_argument("--threshold", type=float, default=None,
                         help="Upper bound for rank_by=affinity (e.g. -9.0), lower bound for rank_by=le (e.g. 0.3)")
    parser.add_argument("--dedupe_variants", action="store_true",
                         help="Of several variants of the same parent molecule (tautomer/protonation/stereo) "
                              "keeps only the best one; top_n then means the number of unique molecules.")
    parser.add_argument("--out", default=None, help="Output CSV name (generated automatically by default)")
    args = parser.parse_args()

    if args.top_n is None and args.threshold is None:
        args.top_n = 100  # if neither was given, keep the old default behaviour

    label_part = f"{args.top_n}" if args.top_n is not None else f"thr{args.threshold}"
    dedupe_part = "_dedupe" if args.dedupe_variants else ""
    output_path = args.out or f"top{label_part}_{args.rank_by}{dedupe_part}_{args.condition_label}.csv"

    top_hits = build_top_hits(
        args.docked_dir,
        condition_label=args.condition_label,
        top_n=args.top_n,
        threshold=args.threshold,
        rank_by=args.rank_by,
        dedupe_variants=args.dedupe_variants,
    )
    if top_hits:
        save_to_csv(top_hits, output_path)


if __name__ == "__main__":
    main()
