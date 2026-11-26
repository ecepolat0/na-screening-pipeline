#!/usr/bin/env python3
"""
CSV'deki ligand ID'lerine gore PDBQT dosyalarini havuzdan ayiklar.

KULLANIM
  # tek csv
  python collect_pdbqt.py --csv hits.csv --pdbqt-dir docking_out/ --out secilen/

  # birden fazla csv ya da bir dizin dolusu csv
  python collect_pdbqt.py --csv sonuclar/ --pdbqt-dir docking_out/ --out secilen/

  # kolon adini kendin ver
  python collect_pdbqt.py --csv hits.csv --column ligand_id \
                          --pdbqt-dir docking_out/ --out secilen/

  # once ne olacagini gor (kopyalama yok)
  python collect_pdbqt.py --csv hits.csv --pdbqt-dir docking_out/ \
                          --out secilen/ --dry-run

NOTLAR
  - PDBQT havuzu ALT DIZINLERE kadar taranir.
  - Bir ID birden fazla dosyayla eslesebilir (var1..var5 gibi Gypsum-DL
    varyantlari, _out son ekleri). Varsayilan olarak HEPSI kopyalanir;
    sadece birini istiyorsan --first-only kullan.
  - Hicbir sey silinmez, kaynak dosyalara dokunulmaz.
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

# tek kolonlu dosyalarda basligi TAM eslesmeyle tespit et
# (alt dize kullanilirsa "untitled_line_329" icindeki "title" yanlis eslesir)
HEADER_WORDS = {
    "id", "ids", "ligand", "ligandid", "ligands", "name", "names",
    "molecule", "moleculeid", "molname", "mol", "molid", "compound",
    "compoundid", "title", "cmpd", "zincid", "code", "identifier",
}

# dosya adi normalizasyonunda atilacak son ekler
SUFFIX_RE = re.compile(
    r"_(out|docked|dock|result|pose\d*|model\d*|best|min|rigid|flex)$",
    re.IGNORECASE,
)
# varyant son eki: __var3 / _var3 / -var3
VARIANT_RE = re.compile(r"[_\-]{1,2}var\d+$", re.IGNORECASE)


def strip_suffixes(stem: str) -> str:
    """Tekrar tekrar bilinen son ekleri at."""
    prev = None
    s = stem
    while s != prev:
        prev = s
        s = SUFFIX_RE.sub("", s)
    return s


def base_id(stem: str) -> str:
    """Varyant ekini de atarak ana ID'yi ver."""
    return VARIANT_RE.sub("", strip_suffixes(stem))


# --------------------------------------------------------------------
def read_ids(csv_paths, column=None):
    """CSV(ler)den ID listesi cikar. Sirayi ve kaynak dosyayi korur."""
    ids = []
    seen = set()

    for p in csv_paths:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            try:
                dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
            except csv.Error:
                dialect = csv.excel          # tek kolonlu dosya: virgul varsay
            try:
                has_header = csv.Sniffer().has_header(sample) if sample else False
            except csv.Error:
                # tek kolon: ilk satir TAM olarak bir baslik kelimesiyse baslik say
                first = sample.splitlines()[0].strip().lower() if sample else ""
                first = re.sub(r"[\s_\-]+", "", first)
                has_header = first in HEADER_WORDS

            reader = csv.reader(fh, dialect)
            rows = [r for r in reader if r and any(c.strip() for c in r)]

        if not rows:
            print(f"  UYARI: bos dosya -> {p.name}")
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
                    sys.exit(f"HATA: '{column}' kolonu {p.name} icinde yok. "
                             f"Mevcut kolonlar: {header}")
            else:
                # ipucu iceren ilk kolonu sec
                for i, h in enumerate(header):
                    if any(k in h.lower() for k in ID_HEADER_HINTS):
                        col_idx = i
                        break
            print(f"  {p.name}: kolon '{header[col_idx]}' kullaniliyor")
        else:
            print(f"  {p.name}: basliksiz, 1. kolon kullaniliyor")

        n_before = len(ids)
        for r in rows:
            if col_idx >= len(r):
                continue
            val = r[col_idx].strip().strip('"').strip("'")
            if not val or val.startswith("#"):
                continue
            # uzanti yazilmissa at
            for e in (".pdbqt", ".pdb", ".sdf", ".mol2"):
                if val.lower().endswith(e):
                    val = val[: -len(e)]
            if val not in seen:
                seen.add(val)
                ids.append(val)
        print(f"     -> {len(ids) - n_before} yeni ID")

    return ids


def index_pdbqt(pool: Path):
    """Havuzdaki pdbqt dosyalarini birden fazla anahtarla indeksle."""
    exact = defaultdict(list)    # tam dosya adi (uzantisiz)
    stripped = defaultdict(list)  # _out vb. atilmis
    base = defaultdict(list)      # varyant eki de atilmis

    files = sorted(pool.rglob("*.pdbqt"))
    for f in files:
        exact[f.stem].append(f)
        stripped[strip_suffixes(f.stem)].append(f)
        base[base_id(f.stem)].append(f)

    return files, exact, stripped, base


def match(lig_id, exact, stripped, base):
    """ID icin dosya(lar) bul. (dosyalar, yontem) dondurur."""
    for table, label in ((exact, "tam"),
                         (stripped, "sonek-atilmis"),
                         (base, "varyant-grubu")):
        if lig_id in table:
            return table[lig_id], label

    # ID'nin kendisi varyantli yazilmissa ana ID ile dene
    b = base_id(lig_id)
    if b != lig_id and b in base:
        return base[b], "varyant-grubu"

    return [], ""


# --------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, nargs="+",
                    help="CSV dosyasi/dosyalari ya da CSV iceren dizin")
    ap.add_argument("--pdbqt-dir", required=True,
                    help="PDBQT havuzu (alt dizinler de taranir)")
    ap.add_argument("--out", required=True, help="Cikti dizini")
    ap.add_argument("--column", default=None,
                    help="ID kolonunun adi (verilmezse otomatik bulunur)")
    ap.add_argument("--first-only", action="store_true",
                    help="Bir ID birden fazla dosyayla eslesirse sadece ilkini al")
    ap.add_argument("--symlink", action="store_true",
                    help="Kopyalamak yerine sembolik link olustur")
    ap.add_argument("--dry-run", action="store_true",
                    help="Hicbir sey kopyalama, sadece ne olacagini goster")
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
            sys.exit(f"HATA: bulunamadi -> {p}")
    if not csv_paths:
        sys.exit("HATA: hic CSV bulunamadi.")

    pool = Path(args.pdbqt_dir).expanduser()
    if not pool.is_dir():
        sys.exit(f"HATA: PDBQT dizini yok -> {pool}")

    outdir = Path(args.out).expanduser()

    print(f"CSV okunuyor ({len(csv_paths)} dosya):")
    ids = read_ids(csv_paths, args.column)
    print(f"\nToplam benzersiz ID: {len(ids)}")

    print(f"\nPDBQT havuzu taraniyor: {pool}")
    files, exact, stripped, base = index_pdbqt(pool)
    print(f"  {len(files)} pdbqt dosyasi indekslendi")

    if not files:
        sys.exit("HATA: havuzda hic .pdbqt yok.")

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
          f"-> {len(plan)} dosya")
    for m, n in method_count.items():
        print(f"    {m:16s} {n} ID")
    if missing:
        print(f"  Eslesmeyen: {len(missing)}")
        for m in missing[:10]:
            print(f"    {m}")
        if len(missing) > 10:
            print(f"    ... ve {len(missing) - 10} tane daha")

    if args.dry_run:
        print("\n--dry-run: hicbir sey kopyalanmadi.")
        print("Ornek plan (ilk 10):")
        for lig_id, f in plan[:10]:
            print(f"    {lig_id:35s} <- {f.name}")
        return

    # --- kopyala ---
    outdir.mkdir(parents=True, exist_ok=True)
    n_copy = n_skip = 0
    used = {}

    for lig_id, f in plan:
        dest = outdir / f.name
        # ayni ada sahip farkli dosya varsa cakismayi onle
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
    print(f" Kopyalanan : {n_copy}")
    if n_skip:
        print(f" Atlanan    : {n_skip} (zaten vardi)")
    print(f" Cikti      : {outdir}/")
    print(f" Rapor      : {outdir}/eslestirme_raporu.csv")
    print(f"{'='*60}")
    print(f"\nSonraki adim:")
    print(f"  python restore_ligands.py --poses {outdir} \\")
    print(f"         --library <gypsum_cikti_dizini> --out ligands_fixed/")


if __name__ == "__main__":
    main()
