"""
QuickVina2-GPU docking sonuclarindan, farkli kosullar (su konfigurasyonu, WT/H274Y)
icin ayri ayri top-100 hit listesi cikaran script.

VARSAYIMLAR (kendi kurulumuna gore kontrol et):
- Her ligand icin bir PDBQT cikti dosyasi var (docking sonrasi).
- Dosya icinde "REMARK VINA RESULT:" satiri, en iyi pozun (mode 1) affinity
  degerini ilk sayi olarak iceriyor (kcal/mol, negatif = daha iyi baglanma).
  Once tek bir dosyada bunu dogrula:
    grep "RESULT" bir_ornek_dosya.pdbqt
- Ligand ID'si dosya adindan cikariliyor (orn. "molecule_0001_out.pdbqt" -> "molecule_0001").
  Kendi dosya adlandirma duzenine gore extract_ligand_id fonksiyonunu degistir.

REPLICATE UYARISI:
Adaptif 2-sonra-3 replicate stratejini kullaniyorsan, bu script'i HER REPLICATE
ICIN AYRI calistirip sonucu pandas ile birlestirip ortalama/en tutarli skoru
almani oneririm - tek bir replicate'in sonucunu nihai affinite gibi kullanma.
"""

import re
import csv
import argparse
from pathlib import Path


def extract_affinity(pdbqt_path: Path):
    """PDBQT dosyasindan en iyi pozun (mode 1) affinity degerini ceker."""
    with open(pdbqt_path, "r") as f:
        for line in f:
            if "RESULT:" in line:
                match = re.search(r"RESULT:\s*(-?\d+\.?\d*)", line)
                if match:
                    return float(match.group(1))
    return None  # affinity bulunamadiysa


def extract_ligand_id(filename: str) -> str:
    """Dosya adindan ligand ID'sini cikarir - kendi adlandirma duzenine gore uyarla."""
    return filename.replace("_out.pdbqt", "").replace(".pdbqt", "")


def extract_parent_id(ligand_id: str) -> str:
    """Varyant/tautomer/protonasyon/stereo son ekini temizleyip molekulun EBEVEYN ID'sini dondurur.
    KENDI ADLANDIRMA DUZENINE GORE MUTLAKA KONTROL ET/DUZENLE. Asagidaki desen yaygin kaliplari
    (molecule_0001_var2, molecule_0001-3, molecule_0001_state1, molecule_0001_tautomer2 gibi)
    kapsamaya calisiyor - Gypsum-DL ciktinin gercek deseniyle eslesmezse duzeltmen gerekir."""
    return re.sub(r'([_-](var|variant|tautomer|state|stereo|protonation)?\d+)$', '', ligand_id, flags=re.IGNORECASE)


def count_heavy_atoms(pdbqt_path: Path) -> int:
    """Ilk pozdaki (mode 1) agir atom sayisini sayar - polar hidrojenler (HD) haric.
    Nonpolar hidrojenler zaten PDBQT'de ayri atom olarak yer almiyor (united-atom)."""
    count = 0
    with open(pdbqt_path, "r") as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break  # ilk pozun sonu, digerlerini sayma
            if line.startswith(("ATOM", "HETATM")):
                parts = line.split()
                atom_type = parts[-1] if parts else ""
                if not atom_type.upper().startswith("H"):
                    count += 1
    return count


def print_distribution_summary(values, metric_name="affinity_kcal_mol"):
    """Verilen metrigin dagilimini ozetler (persentiller) - yigilma var mi gormek icin.
    Ust bolgede (0.5/1/2/5 persentil) daha ince cozunurluk saglar, cunku hit secim
    karari genelde tam o bolgede veriliyor."""
    if not values:
        return
    scores = sorted(values)
    n = len(scores)

    def pct(p):
        idx = min(n - 1, int(n * p))
        return scores[idx]

    print(f"  Toplam {n} molekul ({metric_name}).")
    print(f"  min:             {scores[0]:.3f}")
    print(f"  0.5. persentil:  {pct(0.005):.3f}  (~{int(n*0.005)} molekul)")
    print(f"  1. persentil:    {pct(0.01):.3f}  (~{int(n*0.01)} molekul)")
    print(f"  2. persentil:    {pct(0.02):.3f}  (~{int(n*0.02)} molekul)")
    print(f"  5. persentil:    {pct(0.05):.3f}  (~{int(n*0.05)} molekul)")
    print(f"  10. persentil:   {pct(0.10):.3f}")
    print(f"  25. persentil:   {pct(0.25):.3f}")
    print(f"  medyan:          {pct(0.50):.3f}")
    print(f"  75. persentil:   {pct(0.75):.3f}")
    print(f"  max:             {scores[-1]:.3f}")


def build_top_hits(docked_dir: str, condition_label: str, top_n: int = None,
                    threshold: float = None, rank_by: str = "affinity",
                    dedupe_variants: bool = False):
    """Bir kosul klasorundeki tum docked PDBQT dosyalarini tarar, secilen metrige gore siralar.

    rank_by: "affinity" (ham Vina skoru, kucuk=iyi) ya da "le" (ligand efficiency,
             -affinity/agir_atom_sayisi, buyuk=iyi - buyuk/esnek moleküllerin boyut
             avantajini duzeltir).
    top_n: kac molekul alinacak (rank-bazli kesme). None ise sinir yok.
    threshold: rank_by="affinity" ise "<=threshold" (orn. -9.0), rank_by="le" ise
               ">=threshold" (orn. 0.3) anlamina gelir.
    dedupe_variants: True ise, ayni ebeveyn molekulun (extract_parent_id ile belirlenen)
               birden fazla varyanti (tautomer/protonasyon/stereo) varsa sadece EN IYI
               skorlu varyanti tutar - top_n bu durumda "top_n benzersiz molekul" anlamina gelir.
    """
    docked_dir = Path(docked_dir)
    if not docked_dir.exists():
        print(f"UYARI: klasor bulunamadi -> {docked_dir}")
        return []

    results = []
    for pdbqt_file in docked_dir.glob("*.pdbqt"):
        affinity = extract_affinity(pdbqt_file)
        if affinity is None:
            print(f"Uyari: affinity bulunamadi -> {pdbqt_file.name}")
            continue
        heavy_atoms = count_heavy_atoms(pdbqt_file)
        le = round(-affinity / heavy_atoms, 4) if heavy_atoms else None
        ligand_id = extract_ligand_id(pdbqt_file.name)
        results.append({
            "ligand_id": ligand_id,
            "parent_id": extract_parent_id(ligand_id),
            "affinity_kcal_mol": affinity,
            "heavy_atom_count": heavy_atoms,
            "ligand_efficiency": le,
            "condition": condition_label,
        })

    if rank_by == "le":
        results = [r for r in results if r["ligand_efficiency"] is not None]
        results.sort(key=lambda x: x["ligand_efficiency"], reverse=True)  # buyuk = iyi
        metric_key, metric_name = "ligand_efficiency", "ligand_efficiency"
    else:
        results.sort(key=lambda x: x["affinity_kcal_mol"])  # kucuk (negatif) = iyi
        metric_key, metric_name = "affinity_kcal_mol", "affinity_kcal_mol"

    print(f"[{condition_label}] dagilim ({metric_name}, varyant-bazli, dedupe oncesi):")
    print_distribution_summary([r[metric_key] for r in results], metric_name)

    if dedupe_variants:
        seen_parents = set()
        deduped = []
        for r in results:
            if r["parent_id"] not in seen_parents:
                seen_parents.add(r["parent_id"])
                deduped.append(r)
        print(f"  Varyant birlestirme: {len(results)} varyant -> {len(deduped)} benzersiz molekul")
        results = deduped
        print(f"[{condition_label}] dagilim ({metric_name}, dedupe SONRASI, benzersiz molekul bazinda):")
        print_distribution_summary([r[metric_key] for r in results], metric_name)
        print(f"[{condition_label}] dagilim ({metric_name}, dedupe sonrasi, benzersiz molekul):")
        print_distribution_summary([r[metric_key] for r in results], metric_name)

    if threshold is not None:
        if rank_by == "le":
            results = [r for r in results if r["ligand_efficiency"] >= threshold]
        else:
            results = [r for r in results if r["affinity_kcal_mol"] <= threshold]
        print(f"  esik ({threshold}) sonrasi kalan: {len(results)}")

    if top_n is not None:
        results = results[:top_n]

    return results


def save_to_csv(hits, output_path: str):
    fieldnames = ["ligand_id", "parent_id", "affinity_kcal_mol", "heavy_atom_count",
                  "ligand_efficiency", "condition"]
    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(hits)
    print(f"{len(hits)} hit kaydedildi -> {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="QuickVina2-GPU docking sonuclarindan bir kosul icin top-N ya da esik-bazli hit listesi cikarir."
    )
    parser.add_argument("docked_dir", help="Docked PDBQT dosyalarinin bulundugu klasor")
    parser.add_argument("condition_label", help="Bu kosulun etiketi, orn. WT_1water")
    parser.add_argument("--rank_by", choices=["affinity", "le"], default="affinity",
                         help="affinity: ham Vina skoru. le: ligand efficiency (boyut-normalize).")
    parser.add_argument("--top_n", type=int, default=None,
                         help="Kac hit alinacak (rank-bazli kesme). --threshold verilmezse varsayilan 100.")
    parser.add_argument("--threshold", type=float, default=None,
                         help="rank_by=affinity icin ust sinir (orn. -9.0), rank_by=le icin alt sinir (orn. 0.3)")
    parser.add_argument("--dedupe_variants", action="store_true",
                         help="Ayni ebeveyn molekulun varyantlarindan (tautomer/protonasyon/stereo) "
                              "sadece en iyisini tutar; top_n bu durumda benzersiz molekul sayisi olur.")
    parser.add_argument("--out", default=None, help="Cikti CSV adi (varsayilan otomatik olusturulur)")
    args = parser.parse_args()

    if args.top_n is None and args.threshold is None:
        args.top_n = 100  # ikisi de verilmediyse eski varsayilan davranis

    label_part = f"{args.top_n}" if args.top_n is not None else f"thr{args.threshold}"
    dedupe_part = "_dedupe" if args.dedupe_variants else ""
    output_path = args.out or f"top{label_part}_{args.rank_by}{dedupe_part}_{args.condition_label}.csv"

    top_hits = build_top_hits(
        args.docked_dir,
        condition_label=args.condition_label,
        top_n=args.top_n,
        threshold=args.threshold,
        rank_by=args.rank_by,
        dedupe_variants=args.dedupe_variants,
    )
    if top_hits:
        save_to_csv(top_hits, output_path)


if __name__ == "__main__":
    main()
