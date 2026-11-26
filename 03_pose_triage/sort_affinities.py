"""
Tek klasöre yazılmış QuickVina2-GPU docking çıktılarını (tüm batchler dahil)
affiniteye (kcal/mol) göre sıralar.

KULLANIM:
    python sort_affinities.py <docking_output_klasoru> [-o cikti.csv]

Örnek (birden fazla reseptör için):
    python sort_affinities.py ~/docking/3TI3_output
    python sort_affinities.py ~/docking/3CL0_output -o 3CL0_sorted.csv
"""

import argparse
import glob
import csv
from pathlib import Path


def best_affinity(pdbqt_path):
    """Bir PDBQT çıktı dosyasındaki en iyi (mode 1) affinite değerini döndürür."""
    with open(pdbqt_path, errors="ignore") as f:
        for line in f:
            if line.startswith("REMARK VINA RESULT"):
                # Format: REMARK VINA RESULT:    -8.3      0.000      0.000
                return float(line.split()[3])
    return None  # affinite bulunamazsa (bozuk dosya vs.)


def main():
    parser = argparse.ArgumentParser(description="Docking çıktılarını affiniteye göre sıralar.")
    parser.add_argument("output_dir", help="PDBQT çıktı dosyalarının bulunduğu klasör")
    parser.add_argument(
        "-o", "--out",
        help="Çıktı CSV dosya adı (varsayılan: <klasör_adı>_sorted.csv)",
        default=None,
    )
    args = parser.parse_args()

    output_dir = args.output_dir
    output_csv = args.out or f"{Path(output_dir).name}_sorted.csv"

    pdbqt_files = glob.glob(f"{output_dir}/*.pdbqt")
    if not pdbqt_files:
        print(f"UYARI: '{output_dir}' içinde .pdbqt dosyası bulunamadı.")
        return

    results = []
    skipped = []

    for pdbqt_file in pdbqt_files:
        aff = best_affinity(pdbqt_file)
        ligand_name = Path(pdbqt_file).stem
        if aff is not None:
            results.append((ligand_name, aff))
        else:
            skipped.append(pdbqt_file)

    # En negatif = en güçlü bağlanma -> küçükten büyüğe sırala
    results.sort(key=lambda x: x[1])

    with open(output_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ligand", "affinity_kcal_mol"])
        writer.writerows(results)

    print(f"Toplam {len(results)} ligand sıralandı -> {output_csv}")
    if skipped:
        print(f"UYARI: {len(skipped)} dosyada affinite bulunamadı (ilk 5): {skipped[:5]}")

    print("\nEn iyi 10 ligand:")
    for name, aff in results[:10]:
        print(f"  {name:30s}  {aff:.2f} kcal/mol")


if __name__ == "__main__":
    main()
