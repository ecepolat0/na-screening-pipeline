"""
Reconciling Triplicate (3-Replicate) Docking Results
======================================================================
Merges the binding affinity scores of three independent docking runs
(replicates) on the ligand ID, checks how consistent the replicates are with
each other, and writes a reconciled (consensus) CSV.

Logic (per ligand):
  - The three replicate scores are compared pairwise.
  - All three agree (difference <= SCORE_THRESHOLD)              -> CONSISTENT
  - Two agree, one is far off                                    -> OUTLIER_EXCLUDED
    (the outlier is dropped, the final score is the mean of the other two)
  - Only two pairs agree (no single clear outlier)               -> AMBIGUOUS
  - No pair agrees                                               -> NO_CONSENSUS
  - Present in only 2 replicates and those two agree             -> PARTIAL_CONSISTENT
  - Present in only 2 replicates and those two disagree          -> PARTIAL_DISAGREE
  - Present in 0 or 1 replicate                                  -> INCOMPLETE

Usage:
    python3 reconcile_triplicates.py rep1.csv rep2.csv rep3.csv -o top500_reconciled.csv

    (without -o the output defaults to top500_reconciled.csv)
"""

import argparse

import numpy as np
import pandas as pd

# ===========================================================================
# CONFIG -- edit the column names and the threshold for your own files
# ===========================================================================
LIGAND_ID_COL = "ligand_id"     # column that uniquely identifies the ligand
SCORE_COL = "affinity"          # binding affinity column (kcal/mol)

SCORE_THRESHOLD = 1.0           # kcal/mol; pick a value in the range you decided on (e.g. 0.5-1.0)
# ===========================================================================


def load_replicate(path, rep_num, id_col, score_col):
    df = pd.read_csv(path)
    if id_col not in df.columns or score_col not in df.columns:
        raise ValueError(
            f"the expected columns were not found in '{path}'.\n"
            f"  looking for -> LIGAND_ID_COL='{id_col}', SCORE_COL='{score_col}'\n"
            f"  in the file -> {df.columns.tolist()}\n"
            f"  update the CONFIG section above to match your files."
        )
    out = df[[id_col, score_col]].copy()
    out[id_col] = out[id_col].astype(str).str.strip()
    out.columns = [id_col, f"affinity_rep{rep_num}"]
    # if one ligand has several rows (e.g. several modes reported), keep the best (lowest) score
    out = out.groupby(id_col, as_index=False).min()
    return out


def analyze_row(row, score_cols, threshold):
    vals = {c: row[c] for c in score_cols if pd.notna(row[c])}

    if len(vals) == 2:
        # The 3rd replicate is probably missing because of the top-N cutoff boundary.
        # If the two replicates we do have agree, that counts as enough evidence.
        keys = list(vals.keys())
        diff = abs(vals[keys[0]] - vals[keys[1]])
        status = "PARTIAL_CONSISTENT" if diff <= threshold else "PARTIAL_DISAGREE"
        return pd.Series({
            "agreement_status": status,
            "outlier_replicate": np.nan,
            "final_affinity": float(np.mean(list(vals.values()))),
        })

    if len(vals) < 2:
        return pd.Series({
            "agreement_status": "INCOMPLETE",
            "outlier_replicate": np.nan,
            "final_affinity": float(np.mean(list(vals.values()))) if vals else np.nan,
        })

    keys = list(vals.keys())
    pairs = [(keys[0], keys[1]), (keys[0], keys[2]), (keys[1], keys[2])]
    agreeing = [p for p in pairs if abs(vals[p[0]] - vals[p[1]]) <= threshold]

    if len(agreeing) == 3:
        status, outlier, final = "CONSISTENT", np.nan, float(np.mean(list(vals.values())))
    elif len(agreeing) == 1:
        agree_keys = set(agreeing[0])
        outlier = (set(keys) - agree_keys).pop()
        status = "OUTLIER_EXCLUDED"
        final = float(np.mean([vals[k] for k in agree_keys]))
    elif len(agreeing) == 2:
        # two pairs are under the threshold but no single clear outlier -> needs a manual look
        status, outlier, final = "AMBIGUOUS", np.nan, float(np.mean(list(vals.values())))
    else:
        status, outlier, final = "NO_CONSENSUS", np.nan, float(np.mean(list(vals.values())))

    return pd.Series({
        "agreement_status": status,
        "outlier_replicate": outlier,
        "final_affinity": final,
    })


def main():
    parser = argparse.ArgumentParser(description="Reconcile three replicate docking runs")
    parser.add_argument("rep1", help="replicate 1 CSV file")
    parser.add_argument("rep2", help="replicate 2 CSV file")
    parser.add_argument("rep3", help="replicate 3 CSV file")
    parser.add_argument(
        "-o", "--output",
        default="top500_reconciled.csv",
        help="output CSV file (default: top500_reconciled.csv)",
    )
    parser.add_argument(
        "-n", "--top-n",
        type=int,
        default=None,
        help="if given: also writes the best N ligands to a separate file, with INCOMPLETE ones dropped",
    )
    args = parser.parse_args()

    replicate_files = {1: args.rep1, 2: args.rep2, 3: args.rep3}

    replicate_dfs = [
        load_replicate(path, rep_num, LIGAND_ID_COL, SCORE_COL)
        for rep_num, path in replicate_files.items()
    ]

    merged = replicate_dfs[0]
    for df in replicate_dfs[1:]:
        merged = merged.merge(df, on=LIGAND_ID_COL, how="outer")

    score_cols = [c for c in merged.columns if c.startswith("affinity_rep")]

    merged["mean_affinity"] = merged[score_cols].mean(axis=1)
    merged["range_affinity"] = merged[score_cols].max(axis=1) - merged[score_cols].min(axis=1)

    analysis = merged.apply(lambda r: analyze_row(r, score_cols, SCORE_THRESHOLD), axis=1)
    merged = pd.concat([merged, analysis], axis=1)
    merged = merged.sort_values("final_affinity").reset_index(drop=True)

    n_total = len(merged)
    counts = merged["agreement_status"].value_counts()

    print("=" * 55)
    print(f"Total ligands: {n_total}")
    for status in ["CONSISTENT", "OUTLIER_EXCLUDED", "PARTIAL_CONSISTENT",
                   "AMBIGUOUS", "PARTIAL_DISAGREE", "NO_CONSENSUS", "INCOMPLETE"]:
        n = int(counts.get(status, 0))
        print(f"  {status:<18}: {n:>4}  ({n / n_total * 100:5.1f}%)")
    print("=" * 55)

    review = merged[merged["agreement_status"].isin(
        ["AMBIGUOUS", "PARTIAL_DISAGREE", "NO_CONSENSUS", "INCOMPLETE"]
    )]
    if len(review) > 0:
        print(f"\n[WARNING] {len(review)} ligands need a manual look:")
        print(review[[LIGAND_ID_COL, "agreement_status"] + score_cols].to_string(index=False))

    merged.to_csv(args.output, index=False)
    print(f"\nReconciled table written -> {args.output}")

    if args.top_n is not None:
        # INCOMPLETE = present in only 1 (or 0) replicate, not reliable on its own -> drop
        usable = merged[merged["agreement_status"] != "INCOMPLETE"].copy()
        usable = usable.sort_values("final_affinity").reset_index(drop=True)
        top = usable.head(args.top_n)

        if len(usable) < args.top_n:
            print(f"\n[WARNING] only {len(usable)} ligands remain after dropping INCOMPLETE, "
                  f"the requested {args.top_n} could not be reached.")

        base, ext = args.output.rsplit(".", 1) if "." in args.output else (args.output, "csv")
        top_output = f"{base}_top{args.top_n}.{ext}"
        top.to_csv(top_output, index=False)
        print(f"Best {len(top)} ligands (INCOMPLETE dropped) written -> {top_output}")


if __name__ == "__main__":
    main()
