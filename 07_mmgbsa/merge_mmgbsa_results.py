#!/usr/bin/env python3
"""
Merges ALL_RESULTS.dat plus any re-run .dat files into a single CSV.

Re-run ligands REPLACE the old rows (they are not appended).

Usage
-----
    python3 merge_mmgbsa_results.py ALL_RESULTS.dat \
        --rerun WT_3ti6=new/3ti6_GBSA.dat \
        --rerun WT_3ti6_waterfree=new/3ti6_waterfree_GBSA.dat \
        --rerun H274Y_5nwe=new/5nwe_GBSA.dat \
        --rerun WT_6g01=new/6g01_GBSA.dat \
        -o MMGBSA_FINAL.csv

Expected columns
----------------
    ALL_RESULTS.dat : set  ligand  dG_GB  VDW  EEL  EGB  ESURF  charge   (8 fields)
    rerun .dat      : ligand  dG_GB  VDW  EEL  EGB  ESURF  charge        (7 fields)

In 7-field files the set name is taken from the --rerun label. In 8-field files
the set name in the file is used, and a mismatch with the label is warned about.
"""

import argparse
import csv
import sys
from pathlib import Path

TOL = 0.01  # kcal/mol -- tolerance for the internal potential terms

FIELDS = ["receptor_set", "ligand", "dG_MMGBSA", "VDW", "EEL", "EGB", "ESURF",
          "charge", "internal_residual", "source"]


class Row:
    __slots__ = ("rset", "lig", "dg", "vdw", "eel", "egb", "esurf", "q",
                 "resid", "source", "lineno", "path")

    def __init__(self, rset, lig, vals, q, source, lineno, path):
        self.rset, self.lig = rset, lig
        self.dg, self.vdw, self.eel, self.egb, self.esurf = vals
        self.q = q
        self.resid = self.dg - (self.vdw + self.eel + self.egb + self.esurf)
        self.source, self.lineno, self.path = source, lineno, path

    @property
    def key(self):
        return (self.rset, self.lig)

    @property
    def ok(self):
        return abs(self.resid) <= TOL


def parse(path, source, label=None):
    """Reads one .dat file. Detects the 7- and 8-field formats automatically."""
    rows, skipped = [], []
    for lineno, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = line.split()
        try:
            if len(p) >= 8:
                rset, lig, nums, q = p[0], p[1], p[2:7], p[7]
                if label and rset != label:
                    print(f"  WARNING {Path(path).name}:{lineno} "
                          f"set '{rset}' in the file != label '{label}'")
            elif len(p) == 7:
                if label is None:
                    skipped.append((lineno, "no set name, a --rerun label is required"))
                    continue
                rset, lig, nums, q = label, p[0], p[1:6], p[6]
            else:
                skipped.append((lineno, f"{len(p)} fields (7 or 8 were expected)"))
                continue
            vals = [float(x) for x in nums]
        except ValueError as exc:
            skipped.append((lineno, f"could not be converted to a number: {exc}"))
            continue
        rows.append(Row(rset, lig, vals, q, source, lineno, str(path)))

    for lineno, why in skipped:
        print(f"  SKIPPED {Path(path).name}:{lineno} -- {why}")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base", help="ALL_RESULTS.dat")
    ap.add_argument("--rerun", action="append", default=[],
                    metavar="SET=DOSYA",
                    help="re-run result file (can be given more than once)")
    ap.add_argument("-o", "--out", default="MMGBSA_FINAL.csv")
    ap.add_argument("--keep-bad", action="store_true",
                    help="write inconsistent rows to the CSV anyway")
    args = ap.parse_args()

    print(f"[1] Base file: {args.base}")
    base_rows = parse(args.base, "original")
    print(f"    {len(base_rows)} rows read")

    rerun_rows = []
    for spec in args.rerun:
        if "=" not in spec:
            sys.exit(f"ERROR: --rerun must be in the form SET=FILE, got: {spec}")
        label, path = spec.split("=", 1)
        if not Path(path).is_file():
            sys.exit(f"ERROR: not found: {path}")
        print(f"[2] Re-run: {label} <- {path}")
        got = parse(path, "rerun", label=label)
        print(f"    {len(got)} rows read")
        rerun_rows.extend(got)

    # --- are the re-run files internally duplicated? ---
    seen = {}
    for r in rerun_rows:
        if r.key in seen:
            sys.exit(f"ERROR: {r.rset}/{r.lig} appears in more than one rerun file "
                     f"({seen[r.key].path} ve {r.path})")
        seen[r.key] = r

    # --- merge: a rerun row replaces the old one ---
    merged = {r.key: r for r in base_rows}
    replaced, added = [], []
    for r in rerun_rows:
        if r.key in merged:
            replaced.append((merged[r.key], r))
        else:
            added.append(r)
        merged[r.key] = r

    print(f"\n[3] Merge")
    print(f"    replaced     : {len(replaced)}")
    print(f"    newly added  : {len(added)}")
    print(f"    total        : {len(merged)}")

    if added:
        print("\n    WARNING -- these were not in ALL_RESULTS.dat and were added:")
        for r in added:
            print(f"      {r.rset}/{r.lig}")

    if replaced:
        print("\n[4] Changed values")
        print(f"    {'set':<16} {'ligand':<28} {'old':>9} {'new':>9} {'diff':>8}")
        for old, new in sorted(replaced, key=lambda t: t[1].dg):
            print(f"    {new.rset:<16} {new.lig:<28} "
                  f"{old.dg:>9.4f} {new.dg:>9.4f} {new.dg - old.dg:>+8.4f}")

    # --- QC: were the internal potential terms zeroed out? ---
    bad = [r for r in merged.values() if not r.ok]
    print(f"\n[5] Consistency check (|residual| <= {TOL})")
    if bad:
        print(f"    {len(bad)} INCONSISTENT rows:")
        for r in sorted(bad, key=lambda r: -abs(r.resid)):
            print(f"      {r.rset:<16} {r.lig:<28} "
                  f"dG={r.dg:>9.4f} residual={r.resid:>+9.4f} [{r.source}]")
        if not args.keep_bad:
            print("    -> NOT WRITTEN to the CSV (use --keep-bad to write them anyway)")
            merged = {k: v for k, v in merged.items() if v.ok}
    else:
        print("    CLEAN -- the internal terms are zeroed on every row")

    # --- ligand name check ---
    generic = [r for r in merged.values() if r.lig.upper() == "LIG"]
    if generic:
        print(f"\n    WARNING: the ligand name is 'LIG' on {len(generic)} rows. "
              f"The \\$base variable may not have been substituted in the script.")

    # --- write ---
    out_rows = sorted(merged.values(), key=lambda r: (r.rset, r.dg))
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        for r in out_rows:
            w.writerow([r.rset, r.lig, f"{r.dg:.4f}", f"{r.vdw:.4f}",
                        f"{r.eel:.4f}", f"{r.egb:.4f}", f"{r.esurf:.4f}",
                        r.q, f"{r.resid:.4f}", r.source])

    print(f"\n[6] Written: {args.out}  ({len(out_rows)} rows)")
    print("\n    per set:")
    counts = {}
    for r in out_rows:
        counts[r.rset] = counts.get(r.rset, 0) + 1
    for k in sorted(counts):
        print(f"      {k:<18} {counts[k]:>4}")


if __name__ == "__main__":
    main()
