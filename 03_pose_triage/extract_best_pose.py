#!/usr/bin/env python3
"""
extract_best_pose.py

Top500 listesindeki her ligand icin 3 tekrar (replicate) arasindan en iyi
(en negatif) affinity degerine sahip pose'u secer ve o pose'u iceren tek
modelli bir PDBQT dosyasi olarak ayri bir klasore cikarir.

VARSAYIMLAR - CONFIG bolumunu kendi dosya yapina gore guncelle:
  1. --csv ile verdigin dosya ZATEN top500'e filtrelenmis olmali
     (reconcile_triplicates.py ciktisi gibi) ve en az su sutunlari icermeli:
       ligand_id, affinity_rep1, affinity_rep2, affinity_rep3
     Sutun isimleri farkliysa asagidaki REP_COLUMNS / LIGAND_ID_COLUMN'u guncelle.
  2. Her tekrarin ham QuickVina2-GPU ciktisi soyle organize:
       <REP_DIR_TEMPLATE.format(rep=1)>/<ligand_id>_out.pdbqt
     (orn. docking_results/rep1/LIG00001_out.pdbqt)
     Kendi klasor yapin farkliysa REP_DIR_TEMPLATE ve PDBQT_FILENAME_TEMPLATE'i guncelle.
  3. Her PDBQT dosyasinda en iyi pose MODEL 1'dir ve dosya affinity'e gore
     siralanmis birden fazla MODEL bloğu icerir (Vina/QVGPU standart ciktisi).

Script sadece MODEL 1'i cikarir ve REMARK VINA RESULT satirindaki affinity'i
CSV'deki degerle karsilastirip uyusmazlik varsa uyarir (kucuk bir sanity check).
"""

import argparse
import csv
import re
from pathlib import Path

# ------------------------- CONFIG (kendine gore duzenle) -------------------------
REP_COLUMNS = {
    1: "affinity_rep1",
    2: "affinity_rep2",
    3: "affinity_rep3",
}
LIGAND_ID_COLUMN = "ligand_id"
REP_DIR_TEMPLATE = "docking_results/rep{rep}"      # rep klasorlerinin yolu
PDBQT_FILENAME_TEMPLATE = "{ligand_id}_out.pdbqt"  # rep klasoru icindeki dosya adi
AFFINITY_TOLERANCE = 0.05  # kcal/mol, CSV vs PDBQT karsilastirma toleransi
# -----------------------------------------------------------------------------


def parse_model1_affinity(pdbqt_text: str):
    """PDBQT icindeki ilk MODEL blogunun REMARK VINA RESULT affinity degerini dondurur."""
    match = re.search(r"REMARK VINA RESULT:\s*(-?\d+\.?\d*)", pdbqt_text)
    return float(match.group(1)) if match else None


def extract_model1(pdbqt_text: str) -> str:
    """
    Sadece ilk MODEL...ENDMDL blogunu dondurur.
    Dosyada MODEL/ENDMDL etiketi yoksa (tek pozlu dosya), tum icerigi oldugu gibi dondurur.
    """
    if "MODEL" not in pdbqt_text:
        return pdbqt_text

    lines = pdbqt_text.splitlines(keepends=True)
    out_lines = []
    started = False
    for line in lines:
        if line.startswith("MODEL"):
            if started:  # ikinci MODEL satirina ulastiysak dur
                break
            started = True
        out_lines.append(line)
        if started and line.startswith("ENDMDL"):
            break
    return "".join(out_lines)


def main():
    parser = argparse.ArgumentParser(
        description="Top500 ligandlari icin en iyi pose'u 3 tekrar arasindan secip cikarir."
    )
    parser.add_argument("--csv", required=True, help="Top500 ligandlarini iceren reconcile CSV dosyasi")
    parser.add_argument("--out-dir", default="top500_best_pose_pdbqt", help="Cikti klasoru")
    parser.add_argument(
        "--manifest",
        default="top500_best_pose_manifest.csv",
        help="Hangi ligand icin hangi rep/affinity secildigini kaydeden log dosyasi",
    )
    parser.add_argument("--dry-run", action="store_true", help="Dosya yazmadan sadece secimleri goster")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    n_ok, n_missing, n_mismatch = 0, 0, 0

    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ligand_id = row[LIGAND_ID_COLUMN]

            # 3 tekrar arasindan en iyi (en negatif) affinity'yi bul
            rep_affinities = {}
            for rep, col in REP_COLUMNS.items():
                val = row.get(col, "")
                if val not in ("", None):
                    rep_affinities[rep] = float(val)

            if not rep_affinities:
                print(f"[UYARI] {ligand_id}: hicbir rep icin affinity bulunamadi, atlaniyor")
                n_missing += 1
                continue

            best_rep = min(rep_affinities, key=rep_affinities.get)
            best_affinity_csv = rep_affinities[best_rep]

            pdbqt_path = Path(REP_DIR_TEMPLATE.format(rep=best_rep)) / PDBQT_FILENAME_TEMPLATE.format(
                ligand_id=ligand_id
            )

            if not pdbqt_path.exists():
                print(f"[EKSIK] {ligand_id}: {pdbqt_path} bulunamadi")
                n_missing += 1
                continue

            pdbqt_text = pdbqt_path.read_text(errors="replace")
            model1_affinity = parse_model1_affinity(pdbqt_text)

            if model1_affinity is not None and abs(model1_affinity - best_affinity_csv) > AFFINITY_TOLERANCE:
                print(
                    f"[UYUSMAZLIK] {ligand_id}: CSV={best_affinity_csv} kcal/mol, "
                    f"PDBQT MODEL 1={model1_affinity} kcal/mol (rep{best_rep})"
                )
                n_mismatch += 1

            if not args.dry_run:
                model1_text = extract_model1(pdbqt_text)
                out_path = out_dir / f"{ligand_id}.pdbqt"
                out_path.write_text(model1_text)

            manifest_rows.append(
                {
                    "ligand_id": ligand_id,
                    "chosen_rep": best_rep,
                    "affinity_csv": best_affinity_csv,
                    "affinity_pdbqt_model1": model1_affinity,
                    "rep1": rep_affinities.get(1, ""),
                    "rep2": rep_affinities.get(2, ""),
                    "rep3": rep_affinities.get(3, ""),
                }
            )
            n_ok += 1

    with open(args.manifest, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "ligand_id",
                "chosen_rep",
                "affinity_csv",
                "affinity_pdbqt_model1",
                "rep1",
                "rep2",
                "rep3",
            ],
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(f"\nBitti: {n_ok} ligand islendi, {n_missing} eksik dosya, {n_mismatch} affinity uyusmazligi.")
    print(f"Cikti klasoru: {out_dir}")
    print(f"Manifest: {args.manifest}")


if __name__ == "__main__":
    main()
