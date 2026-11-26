#!/usr/bin/env python3
"""
consolidate_mmgbsa.py

Consolidates MM-GBSA results (ALL_RESULTS.dat) per ligand.

For each ligand:
  - which receptor sets it completed MM-GBSA in
  - in how many distinct STRUCTURAL FAMILIES (clusters) it passed  -> this is
    where the real strength of evidence comes from
  - whether it also passed in the mutant (H274Y)
  - a water-dependence classification (behaviour in water-containing vs
    water-free sets)
  - dG_GB statistics (mean / min / max / std) and component means

Output: CSV (default: consolidated_hits.csv)

Usage:
    python3 consolidate_mmgbsa.py ALL_RESULTS.dat -o consolidated_hits.csv
    python3 consolidate_mmgbsa.py ALL_RESULTS.dat --wide   # also write a set x ligand dG matrix
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------------
# CONFIG -- edit for your own sets
# ---------------------------------------------------------------------------

# Structural families (derived from a Jaccard similarity analysis).
# Sets in the same family are very similar to each other -> passing three times
# in one family is NOT three independent pieces of evidence. Passing in
CLUSTERS = {
    "A_150loop_open": ["WT_3ti3", "WT_3ti4", "WT_3ti5"],
    "B_alt_conf":     ["WT_3ti6", "WT_6g01"],
    "C_water_free":   ["WT_3ti6_susuz"],
}

# Mutant sets
MUTANT_SETS = ["H274Y_5nwe"]

# Water-containing / water-free sets (for the water-dependence analysis)
WATER_SETS      = ["WT_3ti3", "WT_3ti4", "WT_3ti5", "WT_3ti6", "WT_6g01"]
WATER_FREE_SETS = ["WT_3ti6_susuz"]

# The water/no-water pair of the same structure -> a directly controlled comparison
PAIRED_CONTROL = ("WT_3ti6", "WT_3ti6_susuz")


# ---------------------------------------------------------------------------

def load_results(path):
    """Read the ALL_RESULTS.dat file (whitespace separated, header starting with '#')."""
    df = pd.read_csv(path, sep=r"\s+")
    df.columns = [c.lstrip("#").strip() for c in df.columns]

    required = {"Set", "Ligand", "dG_GB"}
    missing = required - set(df.columns)
    if missing:
        sys.exit(f"ERROR: these columns are missing from the file: {sorted(missing)}")

    # Force the numeric columns
    for col in ["dG_GB", "VDW", "EEL", "EGB", "ESURF", "q"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    n_bad = df["dG_GB"].isna().sum()
    if n_bad:
        print(f"WARNING: dG_GB could not be read on {n_bad} rows, skipping them.", file=sys.stderr)
        df = df.dropna(subset=["dG_GB"])

    return df


def set_to_cluster(set_name):
    """Map a set name to its structural family label."""
    for cluster, members in CLUSTERS.items():
        if set_name in members:
            return cluster
    return None


def classify_water_dependence(sets_present):
    """Classify the water dependence of a ligand."""
    in_water = bool(sets_present & set(WATER_SETS))
    in_free  = bool(sets_present & set(WATER_FREE_SETS))

    if in_water and not in_free:
        return "WATER_DEPENDENT"      # only gives the canonical interaction when water is present
    if in_free and not in_water:
        return "WATER_INTOLERANT"     # disappears once water is added (steric clash?)
    if in_water and in_free:
        return "WATER_INDEPENDENT"    # solid either way
    return "UNCLASSIFIED"


def assign_tier(n_clusters, in_mutant):
    """
    The strength-of-evidence tier.
    Main criterion: in how many distinct STRUCTURAL FAMILIES it passed (not the
    raw number of sets). Passing in the mutant as well lifts it one tier.
    """
    if n_clusters >= 3:
        base = "TIER1_multi_cluster"
    elif n_clusters == 2:
        base = "TIER2_two_cluster"
    else:
        base = "TIER3_single_cluster"

    if in_mutant:
        base += "_MUT_CONFIRMED"
    return base


def consolidate(df):
    """Build the consolidated per-ligand table."""
    all_sets = sorted(df["Set"].unique())
    known = {s for members in CLUSTERS.values() for s in members} | set(MUTANT_SETS)
    unknown = set(all_sets) - known
    if unknown:
        print(f"WARNING: sets not defined in CLUSTERS/MUTANT_SETS: {sorted(unknown)}\n"
              f"       These will not count towards the family tally. Update the "
              f"configuration at the top of the script.", file=sys.stderr)

    wt_sets = [s for s in all_sets if s not in MUTANT_SETS]
    rows = []

    for ligand, grp in df.groupby("Ligand"):
        sets_present = set(grp["Set"])
        wt_present   = sets_present & set(wt_sets)
        mut_present  = sets_present & set(MUTANT_SETS)

        clusters_hit = {c for c in (set_to_cluster(s) for s in wt_present) if c}

        wt_rows  = grp[grp["Set"].isin(wt_sets)]
        mut_rows = grp[grp["Set"].isin(MUTANT_SETS)]

        row = {
            "Ligand": ligand,
            "n_sets_total":    len(sets_present),
            "n_wt_sets":       len(wt_present),
            "n_clusters":      len(clusters_hit),
            "clusters":        ";".join(sorted(clusters_hit)) or "NONE",
            "in_mutant":       bool(mut_present),
            "sets_present":    ";".join(sorted(sets_present)),
            "water_class":     classify_water_dependence(wt_present),
            "evidence_tier":   assign_tier(len(clusters_hit), bool(mut_present)),
            # WT MM-GBSA statistics
            "dG_WT_mean":      round(wt_rows["dG_GB"].mean(), 3) if len(wt_rows) else None,
            "dG_WT_best":      round(wt_rows["dG_GB"].min(), 3)  if len(wt_rows) else None,
            "dG_WT_worst":     round(wt_rows["dG_GB"].max(), 3)  if len(wt_rows) else None,
            "dG_WT_std":       round(wt_rows["dG_GB"].std(), 3)  if len(wt_rows) > 1 else None,
            # Mutant
            "dG_MUT":          round(mut_rows["dG_GB"].mean(), 3) if len(mut_rows) else None,
        }

        # WT -> mutant loss (positive = weaker in the mutant)
        if row["dG_WT_mean"] is not None and row["dG_MUT"] is not None:
            row["dG_shift_MUT_minus_WT"] = round(row["dG_MUT"] - row["dG_WT_mean"], 3)
        else:
            row["dG_shift_MUT_minus_WT"] = None

        # Paired water control (same structure, water vs no water)
        a, b = PAIRED_CONTROL
        va = grp.loc[grp["Set"] == a, "dG_GB"]
        vb = grp.loc[grp["Set"] == b, "dG_GB"]
        row["dG_paired_water"]      = round(va.iloc[0], 3) if len(va) else None
        row["dG_paired_waterfree"]  = round(vb.iloc[0], 3) if len(vb) else None
        row["dG_paired_delta"] = (
            round(va.iloc[0] - vb.iloc[0], 3) if len(va) and len(vb) else None
        )

        # Energy components (WT means) -- for the dependence profile
        for comp in ["VDW", "EEL", "EGB", "ESURF"]:
            if comp in grp.columns and len(wt_rows):
                row[f"{comp}_WT_mean"] = round(wt_rows[comp].mean(), 3)
            else:
                row[f"{comp}_WT_mean"] = None

        if "q" in grp.columns:
            qs = grp["q"].dropna().unique()
            row["charge"] = int(qs[0]) if len(qs) == 1 else ";".join(map(str, sorted(qs)))
        else:
            row["charge"] = None

        rows.append(row)

    out = pd.DataFrame(rows)

    # Ranking: family diversity first, then mutant confirmation, then best dG
    out = out.sort_values(
        by=["n_clusters", "in_mutant", "dG_WT_best"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    out.insert(0, "rank", out.index + 1)
    return out


def make_wide_matrix(df):
    """Ligand x Set dG_GB matrix (gaps = did not pass in that set)."""
    return df.pivot_table(index="Ligand", columns="Set", values="dG_GB").round(3)


def print_summary(out):
    print("\n" + "=" * 62)
    print("CONSOLIDATION SUMMARY")
    print("=" * 62)
    print(f"Total unique ligands:    {len(out)}")
    print(f"Also passed in mutant:   {int(out['in_mutant'].sum())}")

    print("\nStructural family diversity:")
    for n, c in out["n_clusters"].value_counts().sort_index(ascending=False).items():
        print(f"  passed in {n} families: {c:4d} ligands")

    print("\nEvidence tiers:")
    for tier, c in out["evidence_tier"].value_counts().items():
        print(f"  {tier:36s} {c:4d}")

    print("\nWater-dependence classification:")
    for wc, c in out["water_class"].value_counts().items():
        print(f"  {wc:20s} {c:4d}")

    top = out.head(15)
    print("\nTop 15 (family diversity > mutant confirmation > best dG):")
    cols = ["rank", "Ligand", "n_clusters", "clusters", "in_mutant",
            "dG_WT_best", "dG_MUT", "water_class"]
    print(top[cols].to_string(index=False))
    print("=" * 62 + "\n")


def main():
    ap = argparse.ArgumentParser(
        description="Consolidates MM-GBSA results per ligand and writes a CSV."
    )
    ap.add_argument("infile", help="path to ALL_RESULTS.dat")
    ap.add_argument("-o", "--output", default="consolidated_hits.csv",
                    help="output CSV (default: consolidated_hits.csv)")
    ap.add_argument("--wide", action="store_true",
                    help="also write the ligand x set dG matrix")
    ap.add_argument("--wide-output", default="dG_matrix.csv",
                    help="matrix output file (default: dG_matrix.csv)")
    ap.add_argument("--quiet", action="store_true", help="suppress the summary printout")
    args = ap.parse_args()

    path = Path(args.infile)
    if not path.exists():
        sys.exit(f"ERROR: file not found: {path}")

    df = load_results(path)
    print(f"Read: {len(df)} rows, {df['Ligand'].nunique()} unique ligands, "
          f"{df['Set'].nunique()} set")

    out = consolidate(df)
    out.to_csv(args.output, index=False)
    print(f"Written: {args.output}  ({len(out)} rows)")

    if args.wide:
        wide = make_wide_matrix(df)
        wide.to_csv(args.wide_output)
        print(f"Written: {args.wide_output}  ({wide.shape[0]} x {wide.shape[1]})")

    if not args.quiet:
        print_summary(out)


if __name__ == "__main__":
    main()
