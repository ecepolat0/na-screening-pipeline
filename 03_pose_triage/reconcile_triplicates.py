"""
Top500 Docking Sonuclarinin Triplicate (3 Replicate) Uzlastirilmasi
======================================================================
3 ayri docking kosusundan (replicate) gelen binding affinity skorlarini
ligand ID uzerinden birlestirir, replicate'ler arasindaki tutarliligi
kontrol eder ve uzlastirilmis (consensus) bir top500 CSV dosyasi uretir.

Mantik (her ligand icin):
  - 3 replicate skoru ikili (pairwise) karsilastirilir.
  - Uc replicate de birbirine yakinsa (fark <= SCORE_THRESHOLD)  -> CONSISTENT
  - Ikisi yakin, biri uzaksa                                      -> OUTLIER_EXCLUDED
    (uzak olan disarida birakilir, nihai skor diger ikisinin ortalamasidir)
  - Sadece iki ciftte yakinlik varsa (net tek bir aykiri yoksa)   -> AMBIGUOUS
  - Hicbir cift birbirine yakin degilse                           -> NO_CONSENSUS
  - Sadece 2 replicate'te var ve o ikisi birbirine yakinsa        -> PARTIAL_CONSISTENT
  - Sadece 2 replicate'te var ve o ikisi uyusmuyorsa              -> PARTIAL_DISAGREE
  - 0 veya 1 replicate'te var                                     -> INCOMPLETE

Kullanim:
    python3 reconcile_triplicates.py rep1.csv rep2.csv rep3.csv -o top500_reconciled.csv

    (-o verilmezse cikti varsayilan olarak top500_reconciled.csv olarak kaydedilir)
"""

import argparse

import numpy as np
import pandas as pd

# ================== AYARLAR (kolon adlarini ve esigi kendi dosyana gore duzenle) ==================
LIGAND_ID_COL = "ligand_id"     # ligandi tekillestiren kolon adi
SCORE_COL = "affinity"          # binding affinity kolon adi (kcal/mol)

SCORE_THRESHOLD = 1.0           # kcal/mol; kendi belirledigin 0.5-1.0 araligindan degeri sec
# =====================================================================================================


def load_replicate(path, rep_num, id_col, score_col):
    df = pd.read_csv(path)
    if id_col not in df.columns or score_col not in df.columns:
        raise ValueError(
            f"'{path}' icinde beklenen kolonlar bulunamadi.\n"
            f"  Aranan  -> LIGAND_ID_COL='{id_col}', SCORE_COL='{score_col}'\n"
            f"  Dosyada -> {df.columns.tolist()}\n"
            f"  Yukaridaki AYARLAR bolumunu dosyana gore guncelle."
        )
    out = df[[id_col, score_col]].copy()
    out[id_col] = out[id_col].astype(str).str.strip()
    out.columns = [id_col, f"affinity_rep{rep_num}"]
    # ayni ligand icin birden fazla satir varsa (orn. birden fazla mod raporlanmissa), en iyi (en dusuk) skoru al
    out = out.groupby(id_col, as_index=False).min()
    return out


def analyze_row(row, score_cols, threshold):
    vals = {c: row[c] for c in score_cols if pd.notna(row[c])}

    if len(vals) == 2:
        # 3. replicate'te muhtemelen boundary etkisiyle (top500 kesimi) eksik.
        # elimizdeki iki replicate birbirine yakinsa yeterli kanit sayilir.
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
        # iki cift de esik altinda ama tek bir net aykiri belirlenemiyor -> manuel bakilmali
        status, outlier, final = "AMBIGUOUS", np.nan, float(np.mean(list(vals.values())))
    else:
        status, outlier, final = "NO_CONSENSUS", np.nan, float(np.mean(list(vals.values())))

    return pd.Series({
        "agreement_status": status,
        "outlier_replicate": outlier,
        "final_affinity": final,
    })


def main():
    parser = argparse.ArgumentParser(description="3 replicate docking sonucunu uzlastir")
    parser.add_argument("rep1", help="1. replicate CSV dosyasi")
    parser.add_argument("rep2", help="2. replicate CSV dosyasi")
    parser.add_argument("rep3", help="3. replicate CSV dosyasi")
    parser.add_argument(
        "-o", "--output",
        default="top500_reconciled.csv",
        help="cikti CSV dosyasi (varsayilan: top500_reconciled.csv)",
    )
    parser.add_argument(
        "-n", "--top-n",
        type=int,
        default=None,
        help="verilirse: INCOMPLETE olanlari eleyip en iyi N ligandi ayri bir dosyaya da kaydeder",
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
    print(f"Toplam ligand: {n_total}")
    for status in ["CONSISTENT", "OUTLIER_EXCLUDED", "PARTIAL_CONSISTENT",
                   "AMBIGUOUS", "PARTIAL_DISAGREE", "NO_CONSENSUS", "INCOMPLETE"]:
        n = int(counts.get(status, 0))
        print(f"  {status:<18}: {n:>4}  ({n / n_total * 100:5.1f}%)")
    print("=" * 55)

    review = merged[merged["agreement_status"].isin(
        ["AMBIGUOUS", "PARTIAL_DISAGREE", "NO_CONSENSUS", "INCOMPLETE"]
    )]
    if len(review) > 0:
        print(f"\n[UYARI] {len(review)} ligand manuel inceleme gerektiriyor:")
        print(review[[LIGAND_ID_COL, "agreement_status"] + score_cols].to_string(index=False))

    merged.to_csv(args.output, index=False)
    print(f"\nUzlastirilmis top500 kaydedildi -> {args.output}")

    if args.top_n is not None:
        # INCOMPLETE = sadece 1 (veya 0) replicate'te var, tek basina guvenilir sayilmaz -> ele
        usable = merged[merged["agreement_status"] != "INCOMPLETE"].copy()
        usable = usable.sort_values("final_affinity").reset_index(drop=True)
        top = usable.head(args.top_n)

        if len(usable) < args.top_n:
            print(f"\n[UYARI] INCOMPLETE elendikten sonra sadece {len(usable)} ligand kaldi, "
                  f"istenen {args.top_n} sayisina ulasilamadi.")

        base, ext = args.output.rsplit(".", 1) if "." in args.output else (args.output, "csv")
        top_output = f"{base}_top{args.top_n}.{ext}"
        top.to_csv(top_output, index=False)
        print(f"INCOMPLETE elenmis en iyi {len(top)} ligand kaydedildi -> {top_output}")


if __name__ == "__main__":
    main()
