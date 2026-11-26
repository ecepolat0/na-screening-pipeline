#!/usr/bin/env python3
"""
Picks PDBQT files out of a pool according to the ligand IDs listed in a CSV.

USAGE
  # a single csv
  python collect_pdbqt.py --csv hits.csv --pdbqt-dir docking_out/ --out selected/

  # several csv files, or a directory full of them
  python collect_pdbqt.py --csv results/ --pdbqt-dir docking_out/ --out selected/

  # name the column yourself
  python collect_pdbqt.py --csv hits.csv --column ligand_id \
                          --pdbqt-dir docking_out/ --out selected/

  # see what would happen first (no copying)
  python collect_pdbqt.py --csv hits.csv --pdbqt-dir docking_out/ \
                          --out selected/ --dry-run

NOTES
  - The PDBQT pool is searched RECURSIVELY, into subdirectories.
  - One ID can match several files (Gypsum-DL variants such as var1..var5,
    _out suffixes). By default ALL of them are copied; use --first-only if you
    want just one.
  - Nothing is ever deleted and the source files are not touched.
"""

import argparse
import csv
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path

ID_HEADER_HINTS = ("ligand", "id", "name", "molecule", "compound",
                   "title", "cnp", "zinc", "smiles_id", "mol")

# in single-column files, detect the header by an EXACT match
# (with a substring match, the "title" inside "untitled_line_329" matches by mistake)
HEADER_WORDS = {
    "id", "ids", "ligand", "ligandid", "ligands", "name", "names",
    "molecule", "moleculeid", "molname", "mol", "molid", "compound",
    "compoundid", "title", "cmpd", "zincid", "code", "identifier",
}

# suffixes dropped when normalising a filename
SUFFIX_RE = re.compile(
    r"_(out|docked|dock|result|pose\d*|model\d*|best|min|rigid|flex)$",
    re.IGNORECASE,
)
# variant suffix: __var3 / _var3 / -var3
VARIANT_RE = re.compile(r"[_\-]{1,2}var\d+$", re.IGNORECASE)


def strip_suffixes(stem: str) -> str:
    """Repeatedly strip the known suffixes."""
    prev = None
    s = stem
    while s != prev:
        prev = s
        s = SUFFIX_RE.sub("", s)
    return s


def base_id(stem: str) -> str:
    """Return the parent ID, stripping the variant suffix as well."""
    return VARIANT_RE.sub("", strip_suffixes(stem))


# --------------------------------------------------------------------
def read_ids(csv_paths, column=None):
    """Extract the ID list from the CSV file(s). Preserves order and source file."""
    ids = []
    seen = set()

    for p in csv_paths:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            try:
                dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
            except csv.Error:
                dialect = csv.excel          # single-column file: assume comma
            try:
                has_header = csv.Sniffer().has_header(sample) if sample else False
            except csv.Error:
                # single column: treat the first row as a header only if it is EXACTLY a header word
                first = sample.splitlines()[0].strip().lower() if sample else ""
                first = re.sub(r"[\s_\-]+", "", first)
                has_header = first in HEADER_WORDS

            reader = csv.reader(fh, dialect)
            rows = [r for r in reader if r and any(c.strip() for c in r)]

        if not rows:
            print(f"  WARNING: empty file -> {p.name}")
            continue

        col_idx = 0
        header = None

        if has_header:
            header = [c.strip() for c in rows[0]]
            rows = rows[1:]
            if column:
                if column in header:
                    col_idx = header.index(column)
                else:
                    sys.exit(f"ERROR: column '{column}' is not present in {p.name}. "
                             f"Columns present: {header}")
            else:
                # pick the first column that contains a hint word
                for i, h in enumerate(header):
                    if any(k in h.lower() for k in ID_HEADER_HINTS):
                        col_idx = i
                        break
            print(f"  {p.name}: using column '{header[col_idx]}'")
        else:
            print(f"  {p.name}: no header, using column 1")

        n_before = len(ids)
        for r in rows:
            if col_idx >= len(r):
                continue
            val = r[col_idx].strip().strip('"').strip("'")
            if not val or val.startswith("#"):
                continue
            # drop the extension if one was written
            for e in (".pdbqt", ".pdb", ".sdf", ".mol2"):
                if val.lower().endswith(e):
                    val = val[: -len(e)]
            if val not in seen:
                seen.add(val)
                ids.append(val)
        print(f"     -> {len(ids) - n_before} yeni ID")

    return ids


def index_pdbqt(pool: Path):
    """Index the pdbqt files in the pool under several keys."""
    exact = defaultdict(list)    # full filename (without extension)
    stripped = defaultdict(list)  # _out vb. atilmis
    base = defaultdict(list)      # variant suffix stripped as well

    files = sorted(pool.rglob("*.pdbqt"))
    for f in files:
        exact[f.stem].append(f)
        stripped[strip_suffixes(f.stem)].append(f)
        base[base_id(f.stem)].append(f)

    return files, exact, stripped, base


def match(lig_id, exact, stripped, base):
    """Find the file(s) for an ID. Returns (files, method)."""
    for table, label in ((exact, "tam"),
                         (stripped, "sonek-atilmis"),
                         (base, "variant-group")):
        if lig_id in table:
            return table[lig_id], label

    # if the ID itself was written with a variant suffix, try the parent ID
    b = base_id(lig_id)
    if b != lig_id and b in base:
        return base[b], "variant-group"

    return [], ""


# --------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, nargs="+",
                    help="CSV file(s), or a directory containing CSV files")
    ap.add_argument("--pdbqt-dir", required=True,
                    help="PDBQT pool (subdirectories are searched too)")
    ap.add_argument("--out", required=True, help="Output directory")
    ap.add_argument("--column", default=None,
                    help="Name of the ID column (detected automatically if omitted)")
    ap.add_argument("--first-only", action="store_true",
                    help="If an ID matches several files, take only the first")
    ap.add_argument("--symlink", action="store_true",
                    help="Create symbolic links instead of copying")
    ap.add_argument("--dry-run", action="store_true",
                    help="Copy nothing, only show what would happen")
    args = ap.parse_args()

    # --- CSV yollarini topla ---
    csv_paths = []
    for c in args.csv:
        p = Path(c).expanduser()
        if p.is_dir():
            csv_paths.extend(sorted(p.glob("*.csv")))
            csv_paths.extend(sorted(p.glob("*.tsv")))
        elif p.exists():
            csv_paths.append(p)
        else:
            sys.exit(f"ERROR: not found -> {p}")
    if not csv_paths:
        sys.exit("ERROR: no CSV file found.")

    pool = Path(args.pdbqt_dir).expanduser()
    if not pool.is_dir():
        sys.exit(f"ERROR: PDBQT directory does not exist -> {pool}")

    outdir = Path(args.out).expanduser()

    print(f"Reading CSV ({len(csv_paths)} files):")
    ids = read_ids(csv_paths, args.column)
    print(f"\nToplam benzersiz ID: {len(ids)}")

    print(f"\nScanning the PDBQT pool: {pool}")
    files, exact, stripped, base = index_pdbqt(pool)
    print(f"  {len(files)} pdbqt files indexed")

    if not files:
        sys.exit("ERROR: the pool holds no .pdbqt files.")

    # --- eslestir ---
    plan = []
    missing = []
    method_count = defaultdict(int)

    for lig_id in ids:
        hits, method = match(lig_id, exact, stripped, base)
        if not hits:
            missing.append(lig_id)
            continue
        if args.first_only:
            hits = hits[:1]
        method_count[method] += 1
        for f in hits:
            plan.append((lig_id, f))

    print(f"\nEslesme: {len(ids) - len(missing)}/{len(ids)} ID  "
          f"-> {len(plan)} files")
    for m, n in method_count.items():
        print(f"    {m:16s} {n} ID")
    if missing:
        print(f"  Eslesmeyen: {len(missing)}")
        for m in missing[:10]:
            print(f"    {m}")
        if len(missing) > 10:
            print(f"    ... and {len(missing) - 10} more")

    if args.dry_run:
        print("\n--dry-run: nothing was copied.")
        print("Example plan (first 10):")
        for lig_id, f in plan[:10]:
            print(f"    {lig_id:35s} <- {f.name}")
        return

    # --- kopyala ---
    outdir.mkdir(parents=True, exist_ok=True)
    n_copy = n_skip = 0
    used = {}

    for lig_id, f in plan:
        dest = outdir / f.name
        # avoid a clash when a different file has the same name
        if dest.exists() and used.get(dest.name) != str(f):
            i = 2
            while (outdir / f"{f.stem}_{i}{f.suffix}").exists():
                i += 1
            dest = outdir / f"{f.stem}_{i}{f.suffix}"
        if dest.exists():
            n_skip += 1
            continue
        if args.symlink:
            dest.symlink_to(f.resolve())
        else:
            shutil.copy2(f, dest)
        used[dest.name] = str(f)
        n_copy += 1

    # --- rapor ---
    with open(outdir / "eslestirme_raporu.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["csv_id", "pdbqt_dosyasi", "kaynak_yol"])
        for lig_id, f in plan:
            w.writerow([lig_id, f.name, str(f)])
        for m in missing:
            w.writerow([m, "ESLESMEDI", ""])

    print(f"\n{'='*60}")
    print(f" Copied     : {n_copy}")
    if n_skip:
        print(f" Skipped    : {n_skip} (already present)")
    print(f" Output     : {outdir}/")
    print(f" Rapor      : {outdir}/eslestirme_raporu.csv")
    print(f"{'='*60}")
    print(f"\nNext step:")
    print(f"  python restore_ligands.py --poses {outdir} \\")
    print(f"         --library <gypsum_cikti_dizini> --out ligands_fixed/")


if __name__ == "__main__":
    main()
