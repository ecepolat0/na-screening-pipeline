#!/usr/bin/env python3
"""
consolidate_mmgbsa.py

MM-GBSA sonuclarini (ALL_RESULTS.dat) ligand bazinda konsolide eder.

Her ligand icin:
  - Hangi reseptor setlerinde MM-GBSA'yi tamamladigi
  - Kac farkli YAPISAL AILEDE (cluster) gectigi  -> asil kanit gucu buradan gelir
  - Mutantta (H274Y) gecip gecmedigi
  - Su-bagimliligi siniflandirmasi (su-iceren vs susuz setlerdeki davranis)
  - dG_GB istatistikleri (ortalama / min / max / std) ve bilesen ortalamalari

Cikti: CSV (varsayilan: consolidated_hits.csv)

Kullanim:
    python3 consolidate_mmgbsa.py ALL_RESULTS.dat -o consolidated_hits.csv
    python3 consolidate_mmgbsa.py ALL_RESULTS.dat --wide   # set x ligand dG matrisi de yaz
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------------
# YAPILANDIRMA -- kendi setlerine gore duzenle
# ---------------------------------------------------------------------------

# Yapisal aileler (Jaccard benzerlik analizinden turetildi).
# Ayni ailedeki setler birbirine cok benzer -> ayni ailede 3 kez gecmek
# bagimsiz 3 kanit DEGILDIR. Farkli ailelerde gecmek asil guclu sinyaldir.
CLUSTERS = {
    "A_150loop_open": ["WT_3ti3", "WT_3ti4", "WT_3ti5"],
    "B_alt_conf":     ["WT_3ti6", "WT_6g01"],
    "C_water_free":   ["WT_3ti6_susuz"],
}

# Mutant setleri
MUTANT_SETS = ["H274Y_5nwe"]

# Su iceren / icermeyen setler (su-bagimliligi analizi icin)
WATER_SETS      = ["WT_3ti3", "WT_3ti4", "WT_3ti5", "WT_3ti6", "WT_6g01"]
WATER_FREE_SETS = ["WT_3ti6_susuz"]

# Ayni yapinin su var/yok cifti -> dogrudan kontrollu karsilastirma
PAIRED_CONTROL = ("WT_3ti6", "WT_3ti6_susuz")


# ---------------------------------------------------------------------------

def load_results(path):
    """ALL_RESULTS.dat dosyasini oku (bosluk ayracli, '#' ile baslayan header)."""
    df = pd.read_csv(path, sep=r"\s+")
    df.columns = [c.lstrip("#").strip() for c in df.columns]

    required = {"Set", "Ligand", "dG_GB"}
    missing = required - set(df.columns)
    if missing:
        sys.exit(f"HATA: dosyada su kolonlar eksik: {sorted(missing)}")

    # Sayisal kolonlari zorla
    for col in ["dG_GB", "VDW", "EEL", "EGB", "ESURF", "q"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    n_bad = df["dG_GB"].isna().sum()
    if n_bad:
        print(f"UYARI: {n_bad} satirda dG_GB okunamadi, atlaniyor.", file=sys.stderr)
        df = df.dropna(subset=["dG_GB"])

    return df


def set_to_cluster(set_name):
    """Bir set adini yapisal aile etiketine cevir."""
    for cluster, members in CLUSTERS.items():
        if set_name in members:
            return cluster
    return None


def classify_water_dependence(sets_present):
    """Ligandin su-bagimliligini siniflandir."""
    in_water = bool(sets_present & set(WATER_SETS))
    in_free  = bool(sets_present & set(WATER_FREE_SETS))

    if in_water and not in_free:
        return "WATER_DEPENDENT"      # sadece su varken kanonik etkilesim veriyor
    if in_free and not in_water:
        return "WATER_INTOLERANT"     # su eklenince kayboluyor (sterik cakisma?)
    if in_water and in_free:
        return "WATER_INDEPENDENT"    # her iki durumda da saglam
    return "UNCLASSIFIED"


def assign_tier(n_clusters, in_mutant):
    """
    Kanit gucu katmani.
    Ana kriter: kac farkli YAPISAL AILEDE gectigi (ham set sayisi degil).
    Mutantta da gecmek bir katman yukari tasir.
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
    """Ligand bazinda konsolide tablo uret."""
    all_sets = sorted(df["Set"].unique())
    known = {s for members in CLUSTERS.values() for s in members} | set(MUTANT_SETS)
    unknown = set(all_sets) - known
    if unknown:
        print(f"UYARI: CLUSTERS/MUTANT_SETS icinde tanimsiz setler: {sorted(unknown)}\n"
              f"       Bunlar aile sayimina girmeyecek. Scriptin ustundeki "
              f"yapilandirmayi guncelle.", file=sys.stderr)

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
            # WT MM-GBSA istatistikleri
            "dG_WT_mean":      round(wt_rows["dG_GB"].mean(), 3) if len(wt_rows) else None,
            "dG_WT_best":      round(wt_rows["dG_GB"].min(), 3)  if len(wt_rows) else None,
            "dG_WT_worst":     round(wt_rows["dG_GB"].max(), 3)  if len(wt_rows) else None,
            "dG_WT_std":       round(wt_rows["dG_GB"].std(), 3)  if len(wt_rows) > 1 else None,
            # Mutant
            "dG_MUT":          round(mut_rows["dG_GB"].mean(), 3) if len(mut_rows) else None,
        }

        # WT -> mutant kaybi (pozitif = mutantta zayifliyor)
        if row["dG_WT_mean"] is not None and row["dG_MUT"] is not None:
            row["dG_shift_MUT_minus_WT"] = round(row["dG_MUT"] - row["dG_WT_mean"], 3)
        else:
            row["dG_shift_MUT_minus_WT"] = None

        # Eslesmis su kontrolu (ayni yapi, su var vs yok)
        a, b = PAIRED_CONTROL
        va = grp.loc[grp["Set"] == a, "dG_GB"]
        vb = grp.loc[grp["Set"] == b, "dG_GB"]
        row["dG_paired_water"]      = round(va.iloc[0], 3) if len(va) else None
        row["dG_paired_waterfree"]  = round(vb.iloc[0], 3) if len(vb) else None
        row["dG_paired_delta"] = (
            round(va.iloc[0] - vb.iloc[0], 3) if len(va) and len(vb) else None
        )

        # Enerji bilesenleri (WT ortalamalari) -- bagimlilik profili icin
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

    # Siralama: once aile cesitliligi, sonra mutant onayi, sonra en iyi dG
    out = out.sort_values(
        by=["n_clusters", "in_mutant", "dG_WT_best"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    out.insert(0, "rank", out.index + 1)
    return out


def make_wide_matrix(df):
    """Ligand x Set dG_GB matrisi (bosluklar = o sette gecmemis)."""
    return df.pivot_table(index="Ligand", columns="Set", values="dG_GB").round(3)


def print_summary(out):
    print("\n" + "=" * 62)
    print("KONSOLIDASYON OZETI")
    print("=" * 62)
    print(f"Toplam benzersiz ligand: {len(out)}")
    print(f"Mutantta da gecen:       {int(out['in_mutant'].sum())}")

    print("\nYapisal aile cesitliligi:")
    for n, c in out["n_clusters"].value_counts().sort_index(ascending=False).items():
        print(f"  {n} ailede gecen: {c:4d} ligand")

    print("\nKanit katmanlari:")
    for tier, c in out["evidence_tier"].value_counts().items():
        print(f"  {tier:36s} {c:4d}")

    print("\nSu-bagimliligi siniflandirmasi:")
    for wc, c in out["water_class"].value_counts().items():
        print(f"  {wc:20s} {c:4d}")

    top = out.head(15)
    print("\nEn ust 15 (aile cesitliligi > mutant onayi > en iyi dG):")
    cols = ["rank", "Ligand", "n_clusters", "clusters", "in_mutant",
            "dG_WT_best", "dG_MUT", "water_class"]
    print(top[cols].to_string(index=False))
    print("=" * 62 + "\n")


def main():
    ap = argparse.ArgumentParser(
        description="MM-GBSA sonuclarini ligand bazinda konsolide edip CSV yazar."
    )
    ap.add_argument("infile", help="ALL_RESULTS.dat yolu")
    ap.add_argument("-o", "--output", default="consolidated_hits.csv",
                    help="cikti CSV (varsayilan: consolidated_hits.csv)")
    ap.add_argument("--wide", action="store_true",
                    help="ayrica ligand x set dG matrisi yaz")
    ap.add_argument("--wide-output", default="dG_matrix.csv",
                    help="matris cikti dosyasi (varsayilan: dG_matrix.csv)")
    ap.add_argument("--quiet", action="store_true", help="ozet yazdirma")
    args = ap.parse_args()

    path = Path(args.infile)
    if not path.exists():
        sys.exit(f"HATA: dosya bulunamadi: {path}")

    df = load_results(path)
    print(f"Okundu: {len(df)} satir, {df['Ligand'].nunique()} benzersiz ligand, "
          f"{df['Set'].nunique()} set")

    out = consolidate(df)
    out.to_csv(args.output, index=False)
    print(f"Yazildi: {args.output}  ({len(out)} satir)")

    if args.wide:
        wide = make_wide_matrix(df)
        wide.to_csv(args.wide_output)
        print(f"Yazildi: {args.wide_output}  ({wide.shape[0]} x {wide.shape[1]})")

    if not args.quiet:
        print_summary(out)


if __name__ == "__main__":
    main()
