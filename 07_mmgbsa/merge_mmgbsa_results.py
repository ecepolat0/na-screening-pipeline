#!/usr/bin/env python3
"""
ALL_RESULTS.dat + yeniden kosulan .dat dosyalarini tek bir CSV'de birlestirir.

Yeniden kosulan ligandlar eski satirlarin YERINE gecer (eklenmez).

Kullanim
--------
    python3 merge_mmgbsa_results.py ALL_RESULTS.dat \
        --rerun WT_3ti6=yeni/3ti6_GBSA.dat \
        --rerun WT_3ti6_susuz=yeni/3ti6_susuz_GBSA.dat \
        --rerun H274Y_5nwe=yeni/5nwe_GBSA.dat \
        --rerun WT_6g01=yeni/6g01_GBSA.dat \
        -o MMGBSA_FINAL.csv

Beklenen sutunlar
-----------------
    ALL_RESULTS.dat : set  ligand  dG_GB  VDW  EEL  EGB  ESURF  charge   (8 alan)
    rerun .dat      : ligand  dG_GB  VDW  EEL  EGB  ESURF  charge        (7 alan)

7 alanli dosyalarda set adi --rerun etiketinden alinir. 8 alanliysa dosyadaki
set adi kullanilir ve etiketle uyusmazsa uyarilir.
"""

import argparse
import csv
import sys
from pathlib import Path

TOL = 0.01  # kcal/mol -- ic potansiyel terimleri icin tolerans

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
    """Bir .dat dosyasini okur. 7 ve 8 alanli formati otomatik ayirt eder."""
    rows, skipped = [], []
    for lineno, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        p = line.split()
        try:
            if len(p) >= 8:
                rset, lig, nums, q = p[0], p[1], p[2:7], p[7]
                if label and rset != label:
                    print(f"  UYARI {Path(path).name}:{lineno} "
                          f"dosyadaki set '{rset}' != etiket '{label}'")
            elif len(p) == 7:
                if label is None:
                    skipped.append((lineno, "set adi yok, --rerun etiketi gerekli"))
                    continue
                rset, lig, nums, q = label, p[0], p[1:6], p[6]
            else:
                skipped.append((lineno, f"{len(p)} alan (7 veya 8 bekleniyordu)"))
                continue
            vals = [float(x) for x in nums]
        except ValueError as exc:
            skipped.append((lineno, f"sayiya cevrilemedi: {exc}"))
            continue
        rows.append(Row(rset, lig, vals, q, source, lineno, str(path)))

    for lineno, why in skipped:
        print(f"  ATLANDI {Path(path).name}:{lineno} -- {why}")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base", help="ALL_RESULTS.dat")
    ap.add_argument("--rerun", action="append", default=[],
                    metavar="SET=DOSYA",
                    help="yeniden kosulan sonuc dosyasi (birden fazla verilebilir)")
    ap.add_argument("-o", "--out", default="MMGBSA_FINAL.csv")
    ap.add_argument("--keep-bad", action="store_true",
                    help="tutarsiz satirlari CSV'ye yine de yaz")
    args = ap.parse_args()

    print(f"[1] Temel dosya: {args.base}")
    base_rows = parse(args.base, "original")
    print(f"    {len(base_rows)} satir okundu")

    rerun_rows = []
    for spec in args.rerun:
        if "=" not in spec:
            sys.exit(f"HATA: --rerun formati SET=DOSYA olmali, alinan: {spec}")
        label, path = spec.split("=", 1)
        if not Path(path).is_file():
            sys.exit(f"HATA: bulunamadi: {path}")
        print(f"[2] Yeniden kosum: {label} <- {path}")
        got = parse(path, "rerun", label=label)
        print(f"    {len(got)} satir okundu")
        rerun_rows.extend(got)

    # --- yeniden kosum dosyalari kendi icinde tekrarli mi ---
    seen = {}
    for r in rerun_rows:
        if r.key in seen:
            sys.exit(f"HATA: {r.rset}/{r.lig} birden fazla rerun dosyasinda var "
                     f"({seen[r.key].path} ve {r.path})")
        seen[r.key] = r

    # --- birlestir: rerun eskisinin yerine gecer ---
    merged = {r.key: r for r in base_rows}
    replaced, added = [], []
    for r in rerun_rows:
        if r.key in merged:
            replaced.append((merged[r.key], r))
        else:
            added.append(r)
        merged[r.key] = r

    print(f"\n[3] Birlestirme")
    print(f"    yerine gecen : {len(replaced)}")
    print(f"    yeni eklenen : {len(added)}")
    print(f"    toplam       : {len(merged)}")

    if added:
        print("\n    UYARI -- bunlar ALL_RESULTS.dat'ta yoktu, eklendi:")
        for r in added:
            print(f"      {r.rset}/{r.lig}")

    if replaced:
        print("\n[4] Degisen degerler")
        print(f"    {'set':<16} {'ligand':<28} {'eski':>9} {'yeni':>9} {'fark':>8}")
        for old, new in sorted(replaced, key=lambda t: t[1].dg):
            print(f"    {new.rset:<16} {new.lig:<28} "
                  f"{old.dg:>9.4f} {new.dg:>9.4f} {new.dg - old.dg:>+8.4f}")

    # --- QC: ic potansiyel terimleri sifirlanmis mi ---
    bad = [r for r in merged.values() if not r.ok]
    print(f"\n[5] Tutarlilik kontrolu (|artik| <= {TOL})")
    if bad:
        print(f"    {len(bad)} TUTARSIZ satir:")
        for r in sorted(bad, key=lambda r: -abs(r.resid)):
            print(f"      {r.rset:<16} {r.lig:<28} "
                  f"dG={r.dg:>9.4f} artik={r.resid:>+9.4f} [{r.source}]")
        if not args.keep_bad:
            print("    -> CSV'ye YAZILMADI (--keep-bad ile yazdirabilirsin)")
            merged = {k: v for k, v in merged.items() if v.ok}
    else:
        print("    TEMIZ -- tum satirlarda ic terimler sifirlanmis")

    # --- ligand adi kontrolu ---
    generic = [r for r in merged.values() if r.lig.upper() == "LIG"]
    if generic:
        print(f"\n    UYARI: {len(generic)} satirda ligand adi 'LIG'. "
              f"Script'te \\$base degiskeni akmamis olabilir.")

    # --- yaz ---
    out_rows = sorted(merged.values(), key=lambda r: (r.rset, r.dg))
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        for r in out_rows:
            w.writerow([r.rset, r.lig, f"{r.dg:.4f}", f"{r.vdw:.4f}",
                        f"{r.eel:.4f}", f"{r.egb:.4f}", f"{r.esurf:.4f}",
                        r.q, f"{r.resid:.4f}", r.source])

    print(f"\n[6] Yazildi: {args.out}  ({len(out_rows)} satir)")
    print("\n    set basina:")
    counts = {}
    for r in out_rows:
        counts[r.rset] = counts.get(r.rset, 0) + 1
    for k in sorted(counts):
        print(f"      {k:<18} {counts[k]:>4}")


if __name__ == "__main__":
    main()
