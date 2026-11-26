#!/usr/bin/env python3
"""
na_consensus_merge.py -- Farkli reseptor konfigurasyonlarindaki filtre
ciktilarini baz bilesik duzeyinde birlestirir.

na_consensus_filter.py'nin ürettigi CSV'leri alir, __varN eklerini kaldirip
baz bilesik duzeyinde birlestirir, her bilesigin kac WT su konfigurasyonunda
gectigini sayar ve mutantla karsilastirir.

ONEMLI: Kati kesisim (4/4) varsayilan DEGIL. Once dagilima bak, sonra esigi sec.

Ornek:
  python na_consensus_merge.py \
      --wt nowater=wt_0w.csv 1w=wt_1w.csv 2w=wt_2w.csv 4w=wt_4w.csv \
      --mutant h274y=mut.csv \
      -o consensus.csv --min-configs 3
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

VAR_RE = re.compile(r"^(.*?)__var\d+$")


def base_id(lig_id: str) -> str:
    m = VAR_RE.match(lig_id)
    return m.group(1) if m else lig_id


def parse_kv(items, what):
    """['1w=dosya.csv', ...] -> [(etiket, yol), ...]"""
    out = []
    for it in items:
        if "=" not in it:
            sys.exit(f"--{what} argumani 'etiket=dosya.csv' formatinda olmali: {it}")
        label, path = it.split("=", 1)
        if not os.path.exists(path):
            sys.exit(f"Dosya bulunamadi: {path}")
        out.append((label.strip(), path))
    return out


def load(path, use_all):
    """CSV -> {base_id: {...ozet...}}. Sadece pass=1 satirlari (aksi belirtilmedikce)."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return {}, 0
    has_pass = "pass" in rows[0]
    if has_pass and not use_all:
        rows = [r for r in rows if str(r["pass"]).strip() in ("1", "True", "true")]

    agg = {}
    for r in rows:
        b = base_id(r["ligand_id"])
        try:
            sc = float(r.get("score") or 0)
        except ValueError:
            sc = 0.0
        cur = agg.setdefault(b, {
            "best_score": sc, "n_poses": 0, "smiles": set(),
            "best_row": r,
        })
        cur["n_poses"] += 1
        cur["smiles"].add((r.get("smiles") or "").strip())
        if sc > cur["best_score"]:
            cur["best_score"], cur["best_row"] = sc, r
    return agg, len(rows)


def num(row, key, cast=float):
    try:
        return cast(row.get(key))
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wt", nargs="+", required=True, metavar="ETIKET=CSV",
                    help="Wild-type konfigurasyonlari, or. nowater=a.csv 1w=b.csv")
    ap.add_argument("--mutant", nargs="*", default=[], metavar="ETIKET=CSV",
                    help="Mutant (H274Y) konfigurasyon(lari). Ayri tutulur.")
    ap.add_argument("-o", "--output", default="na_cross_receptor_consensus.csv")
    ap.add_argument("--min-configs", type=int, default=None,
                    help="Kac WT konfigurasyonunda gecmeli. Verilmezse sadece rapor.")
    ap.add_argument("--use-all", action="store_true",
                    help="pass=0 satirlarini da dahil et (pass kolonunu yoksay)")
    args = ap.parse_args()

    wt = parse_kv(args.wt, "wt")
    mut = parse_kv(args.mutant, "mutant") if args.mutant else []

    wt_data, mut_data = {}, {}
    print("Okunan dosyalar")
    print("-" * 62)
    for label, path in wt:
        d, n = load(path, args.use_all)
        wt_data[label] = d
        print(f"  [WT]  {label:<10} {n:>5} poz  ->  {len(d):>5} baz bilesik   {os.path.basename(path)}")
    for label, path in mut:
        d, n = load(path, args.use_all)
        mut_data[label] = d
        print(f"  [MUT] {label:<10} {n:>5} poz  ->  {len(d):>5} baz bilesik   {os.path.basename(path)}")

    wt_labels = [l for l, _ in wt]
    mut_labels = [l for l, _ in mut]
    n_wt = len(wt_labels)

    all_wt = set().union(*wt_data.values()) if wt_data else set()
    all_mut = set().union(*mut_data.values()) if mut_data else set()

    # --- konfigurasyon sayisi dagilimi -------------------------------------
    per_compound = {b: [l for l in wt_labels if b in wt_data[l]] for b in all_wt}
    dist = defaultdict(int)
    for b, labs in per_compound.items():
        dist[len(labs)] += 1

    print(f"\nWT konfigurasyonlarinda gecme dagilimi ({n_wt} konfigurasyon)")
    print("-" * 62)
    print(f"{'kac konfig':>12}{'bilesik':>10}{'kumulatif (>=)':>18}")
    cum = 0
    for k in range(n_wt, 0, -1):
        cum += dist.get(k, 0)
        print(f"{k:>12}{dist.get(k,0):>10}{cum:>18}")

    # --- konfigurasyon ciftleri arasi Jaccard ------------------------------
    if n_wt > 1:
        print(f"\nKonfigurasyonlar arasi ortusme (Jaccard)")
        print("-" * 62)
        print("".ljust(11) + "".join(f"{l:>10}" for l in wt_labels))
        for a in wt_labels:
            line = a.ljust(11)
            for b in wt_labels:
                A, B = set(wt_data[a]), set(wt_data[b])
                j = len(A & B) / len(A | B) if (A | B) else 0
                line += f"{j:>10.2f}"
            print(line)

    # --- cikti tablosu ------------------------------------------------------
    header = (
        ["base_id", "n_wt_configs", "wt_configs", "missing_configs"]
        + [f"score_{l}" for l in wt_labels]
        + ["mean_wt_score", "max_wt_score", "n_poses_total", "n_unique_smiles"]
        + ([f"score_{l}" for l in mut_labels] if mut_labels else [])
        + (["in_mutant", "resistance_class"] if mut_labels else [])
        + ["heavy_atoms", "unpaired_hbd", "unpaired_hba", "smiles"]
    )

    out = []
    for b in sorted(all_wt | all_mut):
        labs = [l for l in wt_labels if b in wt_data[l]]
        scores = [wt_data[l][b]["best_score"] for l in labs]
        rep = None
        for l in labs:
            r = wt_data[l][b]
            if rep is None or r["best_score"] > rep["best_score"]:
                rep = r
        if rep is None:
            for l in mut_labels:
                if b in mut_data[l]:
                    rep = mut_data[l][b]
                    break
        row_src = rep["best_row"]

        n_poses = sum(wt_data[l][b]["n_poses"] for l in labs)
        smi = set()
        for l in labs:
            smi |= wt_data[l][b]["smiles"]

        rec = [
            b, len(labs), "|".join(labs),
            "|".join(l for l in wt_labels if l not in labs),
        ]
        rec += [round(wt_data[l][b]["best_score"], 2) if b in wt_data[l] else "" for l in wt_labels]
        rec += [
            round(sum(scores) / len(scores), 2) if scores else "",
            round(max(scores), 2) if scores else "",
            n_poses, len(smi - {""}),
        ]

        if mut_labels:
            rec += [round(mut_data[l][b]["best_score"], 2) if b in mut_data[l] else ""
                    for l in mut_labels]
            in_mut = any(b in mut_data[l] for l in mut_labels)
            in_wt = bool(labs)
            cls = ("SHARED" if (in_wt and in_mut)
                   else "WT_ONLY" if in_wt else "MUTANT_ONLY")
            rec += [int(in_mut), cls]

        rec += [
            num(row_src, "heavy_atoms", int),
            num(row_src, "unpaired_hbd", int),
            num(row_src, "unpaired_hba", int),
            row_src.get("smiles", ""),
        ]
        out.append((len(labs), sum(scores) / len(scores) if scores else 0, rec))

    if args.min_configs is not None:
        kept = [t for t in out if t[0] >= args.min_configs]
    else:
        kept = out
    kept.sort(key=lambda t: (-t[0], -t[1]))

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for _, _, rec in kept:
            w.writerow(rec)

    # --- direnc siniflari ---------------------------------------------------
    if mut_labels:
        ci = header.index("resistance_class")
        counts = defaultdict(int)
        for _, _, rec in kept:
            counts[rec[ci]] += 1
        print(f"\nDirenc siniflari (min_configs={args.min_configs})")
        print("-" * 62)
        for k in ("SHARED", "WT_ONLY", "MUTANT_ONLY"):
            print(f"  {k:<14}{counts.get(k,0):>6}")
        print("\n  SHARED      : hem WT hem H274Y -- direnc-dayanikli, oncelikli")
        print("  WT_ONLY     : mutasyonla kaybediliyor -- direnc-hassas")
        print("  MUTANT_ONLY : mutant cebe ozgu -- ayri incelemeye deger")

    if args.min_configs is not None:
        print(f"\n>= {args.min_configs} konfigurasyon filtresi: {len(kept)} bilesik")
    print(f"Cikti: {args.output}  ({len(kept)} satir)")


if __name__ == "__main__":
    main()
