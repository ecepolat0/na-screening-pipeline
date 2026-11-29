#!/usr/bin/env python3
"""
extract_smiles.py

Turns the filtered COCONUT table into the files the rest of the pipeline wants:

  <prefix>.smi        SMILES <TAB> identifier, one molecule per line.
                      This is what Gypsum-DL (and RDKit, and OpenBabel) read.
  <prefix>_full.csv   identifier, SMILES, name and source organism, so that a
                      docking hit can be traced back to the plant it came from.

KEEP THE IDENTIFIERS. A .smi file holding SMILES alone is tempting because it
is one column less, but every downstream tool then invents its own names, and
once a hit comes back from docking there is no way to say which compound, or
which plant, it is. The identifier column costs nothing and saves the analysis.

Usage:
    python3 extract_smiles.py --in anatolian_compounds.csv --prefix anatolian_library
    python3 extract_smiles.py --in anatolian_compounds.csv --prefix lib --deduplicate
"""

import argparse
import os
import sys

import pandas as pd


# ===========================================================================
# CONFIG -- column names are auto-detected; these are only the preferences
# ===========================================================================
SMILES_CANDIDATES = ["canonical_smiles", "smiles", "SMILES", "structure_smiles"]
ID_CANDIDATES = ["identifier", "coconut_id", "inchikey", "id"]
NAME_CANDIDATES = ["name", "preferred_name", "iupac_name", "compound_name"]
EXTRA_COLUMNS = ["organisms", "matched_species"]   # carried through when present
# ===========================================================================


def pick_column(df, candidates, kind):
    """Picks the first candidate column present, else the first containing the word."""
    for c in candidates:
        if c in df.columns:
            return c
    loose = [c for c in df.columns if kind in c.lower()]
    return loose[0] if loose else None


def main():
    ap = argparse.ArgumentParser(
        description="Extract a .smi library and a traceability CSV from a COCONUT subset.")
    ap.add_argument("--in", dest="infile", required=True,
                    help="filtered COCONUT CSV (output of filter_coconut_by_species.py)")
    ap.add_argument("--prefix", default="library",
                    help="output file prefix (default: library)")
    ap.add_argument("--smiles-column", default=None, help="override the SMILES column")
    ap.add_argument("--id-column", default=None, help="override the identifier column")
    ap.add_argument("--deduplicate", action="store_true",
                    help="keep only the first occurrence of each SMILES string")
    ap.add_argument("--overwrite", action="store_true",
                    help="overwrite the output files if they already exist")
    args = ap.parse_args()

    if not os.path.exists(args.infile):
        sys.exit(f"ERROR: not found: {args.infile}")

    smi_path = f"{args.prefix}.smi"
    csv_path = f"{args.prefix}_full.csv"
    for path in (smi_path, csv_path):
        if os.path.exists(path) and not args.overwrite:
            sys.exit(f"ERROR: {path} already exists. Use --overwrite or another --prefix.")

    df = pd.read_csv(args.infile, dtype=str, low_memory=False)
    print(f"{len(df):,} rows read from {args.infile}")

    smiles_col = args.smiles_column or pick_column(df, SMILES_CANDIDATES, "smiles")
    if smiles_col is None:
        sys.exit(f"ERROR: no SMILES column found. Columns: {list(df.columns)[:15]}")
    id_col = args.id_column or pick_column(df, ID_CANDIDATES, "identifier")
    name_col = pick_column(df, NAME_CANDIDATES, "name")

    print(f"  SMILES column     : {smiles_col}")
    print(f"  identifier column : {id_col if id_col else 'NONE -- row numbers will be used'}")
    print(f"  name column       : {name_col if name_col else '(none)'}")

    n_before = len(df)
    df = df[df[smiles_col].notna() & (df[smiles_col].str.strip() != "")].copy()
    n_empty = n_before - len(df)
    if n_empty:
        print(f"  {n_empty:,} rows dropped: empty SMILES")

    if id_col is None:
        id_col = "identifier"
        df[id_col] = [f"CMP{i:06d}" for i in range(1, len(df) + 1)]
        print("  WARNING: the input had no identifier column, so sequential ones were "
              "generated. They are NOT stable between runs; prefer a real identifier.")

    df[smiles_col] = df[smiles_col].str.strip()
    df[id_col] = df[id_col].astype(str).str.strip()

    # Duplicates matter: the same compound is often reported from several plants,
    # and docking it twice wastes GPU hours and distorts any hit-rate statistic.
    dup_smiles = int(df[smiles_col].duplicated().sum())
    dup_ids = int(df[id_col].duplicated().sum())
    if dup_smiles:
        print(f"  {dup_smiles:,} duplicate SMILES "
              f"({'removed' if args.deduplicate else 'kept -- use --deduplicate to drop them'})")
    if dup_ids:
        print(f"  {dup_ids:,} duplicate identifiers -- check the input, these should be unique")
    if args.deduplicate:
        df = df.drop_duplicates(subset=[smiles_col], keep="first")

    with open(smi_path, "w", encoding="utf-8") as fh:
        for smiles, ident in zip(df[smiles_col], df[id_col]):
            fh.write(f"{smiles}\t{ident}\n")

    keep = [id_col, smiles_col] + [c for c in ([name_col] if name_col else []) + EXTRA_COLUMNS
                                   if c in df.columns and c not in (id_col, smiles_col)]
    df[keep].to_csv(csv_path, index=False, encoding="utf-8")

    print(f"\n{len(df):,} molecules written")
    print(f"  {smi_path}       SMILES + identifier, for Gypsum-DL")
    print(f"  {csv_path}  identifier, SMILES, name, source organism")
    print("\nNext step: generate 3D conformers and protonation states with Gypsum-DL, "
          "then convert to PDBQT with 01_library_prep/batch_sdf_to_pdbqt.py")


if __name__ == "__main__":
    main()
