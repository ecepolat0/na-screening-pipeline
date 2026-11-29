#!/usr/bin/env python3
"""
filter_coconut_by_species.py

Pulls every compound reported from a given list of plant species out of the
full COCONUT natural-product database and writes them to one CSV.

Only the species filter is applied here: no filtering on molecular properties,
on compound class, or on anything else. Narrow the library later if you need to.

WHY THE MATCHING IS NOT A PLAIN STRING COMPARISON
-------------------------------------------------
A species list from a botanical paper carries the author citation
("Sambucus ebulus L.", "Tanacetum parthenium (L.) Sch. Bip."), while COCONUT
stores organisms as bare binomials ("Sambucus ebulus"), often several per
compound, separated by "|". Comparing the two strings directly matches almost
nothing, and it fails *silently* - you get an empty result and no error.

So each species is turned into a genus + epithet pattern instead. The two words
must appear close together and with no "|", ";", "," or "]" between them, so
that a genus from one organism cannot pair up with an epithet from the next one
in the list.

Entries without an epithet (e.g. "Citrus spp.") match the genus alone, which is
what the source list intends.

Usage:
    python3 filter_coconut_by_species.py \\
        --coconut coconut_csv-07-2026.csv \\
        --species data/anatolian_medicinal_plants.csv \\
        --out anatolian_compounds.csv

    # see which columns the COCONUT dump has, then stop
    python3 filter_coconut_by_species.py --coconut coconut_csv-07-2026.csv --inspect

The COCONUT dump is large, so it is read in chunks; memory stays flat.
Download it from https://coconut.naturalproducts.net (full CSV export).
"""

import argparse
import os
import re
import sys

import pandas as pd


# ===========================================================================
# CONFIG -- defaults; all of them can be overridden on the command line
# ===========================================================================
DEFAULT_COCONUT = "coconut_csv-07-2026.csv"
DEFAULT_SPECIES = "data/anatolian_medicinal_plants.csv"
DEFAULT_OUTPUT = "anatolian_compounds.csv"
ORGANISM_COLUMN = "organisms"      # column in the COCONUT dump holding the source organisms
CHUNK_SIZE = 50_000                # rows read at a time
MAX_GAP = 60                       # characters allowed between genus and epithet
# ===========================================================================


def inspect_columns(path, organism_column=ORGANISM_COLUMN):
    """Prints the columns of the COCONUT dump and a few organism values."""
    sample = pd.read_csv(path, nrows=5)
    print("Columns:")
    for col in sample.columns:
        print(f"  - {col}")
    if organism_column in sample.columns:
        print(f"\nExample values in '{organism_column}':")
        print(sample[organism_column].head(10).to_string())
    else:
        print(f"\nWARNING: there is no '{organism_column}' column; "
              f"pass the right one with --organism-column")


def parse_species_name(raw):
    """'Sambucus ebulus L.' -> ('Sambucus', 'ebulus');  'Citrus spp.' -> ('Citrus', '').

    Used only when the species file has no genus/species_epithet columns.
    """
    tokens = str(raw).strip().split()
    if not tokens:
        return "", ""
    genus = re.sub(r"[^A-Za-z\-]", "", tokens[0])
    if len(tokens) < 2 or not genus:
        return genus, ""
    second = tokens[1].lower().rstrip(".")
    if second in ("spp", "sp"):
        return genus, ""
    # "Mentha x piperita L." -> the epithet is the third token
    idx = 2 if (second == "x" and len(tokens) >= 3) else 1
    if idx >= len(tokens):
        return genus, ""
    epithet = re.sub(r"[^A-Za-z\-]", "", tokens[idx])
    # an uppercase token here is an author name, not an epithet
    if not epithet or not tokens[idx][0].islower():
        return genus, ""
    return genus, epithet.lower()


def load_species(path):
    """Reads the species file and returns [(label, genus, epithet), ...].

    Accepts either the cleaned CSV shipped with this repository (which already
    has genus / species_epithet columns) or any table with a scientific name
    column, in which case the name is parsed.
    """
    sep = ";" if path.lower().endswith((".txt", ".tsv")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str).fillna("")

    if {"genus", "species_epithet"} <= set(df.columns):
        pairs = [(r["genus"].strip(), r["species_epithet"].strip()) for _, r in df.iterrows()]
    else:
        name_col = next((c for c in df.columns
                         if c.lower() in ("scientific_name", "species", "taxon", "name")), None)
        if name_col is None:
            sys.exit(f"ERROR: {path} has neither genus/species_epithet columns nor a "
                     f"scientific name column. Columns present: {list(df.columns)}")
        pairs = [parse_species_name(v) for v in df[name_col]]

    out, seen = [], set()
    for genus, epithet in pairs:
        if not genus or (genus, epithet) in seen:
            continue
        seen.add((genus, epithet))
        label = f"{genus} {epithet}".strip()
        out.append((label, genus, epithet))
    return out


def build_matchers(species, max_gap=MAX_GAP):
    """Compiles one regular expression per species."""
    matchers = []
    for label, genus, epithet in species:
        g = re.escape(genus.lower())
        if epithet:
            e = re.escape(epithet.lower())
            pattern = re.compile(rf"\b{g}\b[^|;,\]]{{0,{max_gap}}}?\b{e}\b")
        else:
            pattern = re.compile(rf"\b{g}\b")
        matchers.append((label, pattern))
    return matchers


def match_species(organism_text, matchers):
    """Returns the label of the first species matching the organism string."""
    if not organism_text or pd.isna(organism_text):
        return None
    text = str(organism_text).lower()
    for label, pattern in matchers:
        if pattern.search(text):
            return label
    return None


def main():
    ap = argparse.ArgumentParser(
        description="Filter the COCONUT database down to a list of plant species.")
    ap.add_argument("--coconut", default=DEFAULT_COCONUT,
                    help=f"full COCONUT CSV export (default: {DEFAULT_COCONUT})")
    ap.add_argument("--species", default=DEFAULT_SPECIES,
                    help=f"species list (default: {DEFAULT_SPECIES})")
    ap.add_argument("--out", default=DEFAULT_OUTPUT,
                    help=f"output CSV (default: {DEFAULT_OUTPUT})")
    ap.add_argument("--organism-column", default=ORGANISM_COLUMN,
                    help=f"organism column in the COCONUT dump (default: {ORGANISM_COLUMN})")
    ap.add_argument("--chunk-size", type=int, default=CHUNK_SIZE,
                    help=f"rows read at a time (default: {CHUNK_SIZE})")
    ap.add_argument("--max-gap", type=int, default=MAX_GAP,
                    help=f"characters allowed between genus and epithet (default: {MAX_GAP})")
    ap.add_argument("--drop-matched-column", action="store_true",
                    help="do not add the matched_species column to the output")
    ap.add_argument("--overwrite", action="store_true",
                    help="overwrite the output file if it already exists")
    ap.add_argument("--inspect", action="store_true",
                    help="only print the columns of the COCONUT dump, then stop")
    args = ap.parse_args()
    organism_column = args.organism_column

    if args.inspect:
        inspect_columns(args.coconut, organism_column)
        return

    for path in (args.coconut, args.species):
        if not os.path.exists(path):
            sys.exit(f"ERROR: not found: {path}")

    # The output is written chunk by chunk in append mode, so an existing file
    # from an earlier run would be silently extended with duplicate rows.
    if os.path.exists(args.out):
        if not args.overwrite:
            sys.exit(f"ERROR: {args.out} already exists. Use --overwrite, or choose "
                     f"another name with --out.")
        os.remove(args.out)

    species = load_species(args.species)
    print(f"{len(species)} unique genus/species patterns read from {args.species}")
    matchers = build_matchers(species, args.max_gap)

    header_cols = pd.read_csv(args.coconut, nrows=1).columns
    if organism_column not in header_cols:
        sys.exit(f"ERROR: there is no '{organism_column}' column in {args.coconut}.\n"
                 f"       Run with --inspect to list the columns.")

    print(f"Scanning {args.coconut} (chunk size: {args.chunk_size:,})...")

    total_rows = 0
    total_matched = 0
    per_species = {}
    first_write = True

    reader = pd.read_csv(args.coconut, chunksize=args.chunk_size, dtype=str, low_memory=False)
    for chunk_idx, chunk in enumerate(reader):
        total_rows += len(chunk)
        chunk = chunk.copy()
        chunk["matched_species"] = chunk[organism_column].apply(
            lambda x: match_species(x, matchers))
        hits = chunk[chunk["matched_species"].notna()]

        if not hits.empty:
            for label, n in hits["matched_species"].value_counts().items():
                per_species[label] = per_species.get(label, 0) + int(n)
            out_chunk = hits.drop(columns=["matched_species"]) if args.drop_matched_column else hits
            out_chunk.to_csv(args.out, mode="a", header=first_write, index=False)
            first_write = False
            total_matched += len(hits)

        if (chunk_idx + 1) % 5 == 0:
            print(f"  ...{total_rows:,} rows scanned, {total_matched:,} matches so far")

    print("\n" + "=" * 62)
    print("SUMMARY")
    print("=" * 62)
    print(f"Rows scanned          : {total_rows:,}")
    print(f"Compounds matched     : {total_matched:,}")
    print(f"Species with a hit    : {len(per_species)} / {len(species)}")
    print(f"Output                : {args.out}")

    if per_species:
        print("\nTop 15 species by compound count:")
        for label, n in sorted(per_species.items(), key=lambda kv: -kv[1])[:15]:
            print(f"  {label:<40} {n:>6}")

    silent = [label for label, _, _ in species if label not in per_species]
    if silent:
        print(f"\n{len(silent)} species produced no compounds at all. That is normal for "
              f"taxa that are simply not in COCONUT, but check a few by hand: a "
              f"consistently empty result can also mean a spelling or synonym problem.")
        print("  " + ", ".join(silent[:10]) + (" ..." if len(silent) > 10 else ""))

    if total_matched == 0:
        print("\nNo compounds matched at all. Check --organism-column and the format of "
              "the organism strings with --inspect before changing anything else.")


if __name__ == "__main__":
    main()
