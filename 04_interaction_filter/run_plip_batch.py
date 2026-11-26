#!/usr/bin/env python3
"""
run_plip_batch.py  (v2)

Kompleks PDB klasorundeki her receptor+ligand dosyasi icin PLIP'i AYRI AYRI
(izole subprocess) calistirip XML rapor uretir.

v1'DEKI KRITIK HATA:
    PLIP tek girdi modunda ('-f dosya.pdb -o klasor -x') XML'i
    <klasor>/report.xml olarak yazar; dosya adina gore ISIMLENDIRMEZ.
    v1 ise <klasor>/<stem>_report.xml bekliyordu. Sonuc:
      - 500 dosyanin hepsi ayni report.xml'i uzerine yazardi (tek rapor kalirdi),
      - beklenen dosya hic olusmadigi icin hepsi "HATA" olarak isaretlenirdi,
      - --jobs > 1 ile ayni dosyaya paralel yazma yarisi olurdu.
    v2 her kompleks icin AYRI bir alt klasore yazdirir, sonra XML'i
    <out-dir>/<stem>_report.xml adiyla tasir. Boylece hem cakisma olmaz hem de
    reference_fingerprint.py'nin bekledigi isimlendirme korunur.

DIGER v2 EKLERI:
  - subprocess'e --timeout (patolojik bir molekulde takilma korumasi).
  - SESSIZ BASARISIZLIK KONTROLU: PLIP returncode 0 dondurup ligandi hic
    tespit etmemis olabilir (bos rapor). XML parse edilip ligand binding
    site'i ve etkilesim sayisi dogrulaniyor.
  - Kompozit ligand uyarisi: PLIP yakin duran HETATM'leri birlestirebilir
    (orn. Ca2+ + LIG -> 'CA-LIG'). Bu durum raporlanir; gerekirse
    --plip-arg --breakcomposite ile ayirabilirsin.
  - Tum sonuclar (basarili + basarisiz) bir QC CSV'sine yazilir.
  - Paralellik ProcessPool yerine ThreadPool: is zaten subprocess'te, thread
    yeterli ve daha az bellek kullaniyor.
  - --limit ile pilot kosusu.

Kullanim:
    python run_plip_batch.py --in-dir top500_complex_pdb --out-dir top500_plip_out --limit 5
    python run_plip_batch.py --in-dir top500_complex_pdb --out-dir top500_plip_out --jobs 4
"""

import argparse
import csv
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def inspect_xml(xml_path: Path, resname: str):
    """
    XML'de ligand binding site'ini arar.
    Doner: (site_sayisi, etkilesim_sayisi, kompozit_isimler, tum_hetid'ler)
    """
    try:
        root = ET.parse(str(xml_path)).getroot()
    except ET.ParseError as e:
        return 0, 0, [], [], f"XML parse hatasi: {e}"

    n_sites = n_inter = 0
    composites, all_hetids = [], []
    for bs in root.iter("bindingsite"):
        hetid = (bs.findtext("identifiers/hetid") or "").strip()
        longname = (bs.findtext("identifiers/longname") or "").strip()
        all_hetids.append(hetid or longname)
        if resname not in (hetid, longname) and resname not in longname.split("-"):
            continue
        n_sites += 1
        if hetid != resname:
            composites.append(f"{hetid}/{longname}")
        inter = bs.find("interactions")
        if inter is not None:
            for group in inter:
                n_inter += len(list(group))
    return n_sites, n_inter, composites, all_hetids, ""


def run_plip_one(pdb_path: Path, out_dir: Path, extra_args, timeout: int, resname: str):
    work_dir = out_dir / f"_work_{pdb_path.stem}"
    if work_dir.exists():
        shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    cmd = ["plip", "-f", str(pdb_path), "-o", str(work_dir), "-x"] + list(extra_args)
    row = {
        "complex": pdb_path.name, "ok": False, "n_sites": 0,
        "n_interactions": 0, "composite": "", "other_ligands": "", "error": "",
    }
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        shutil.rmtree(work_dir, ignore_errors=True)
        row["error"] = f"timeout ({timeout}s)"
        return row
    except FileNotFoundError:
        shutil.rmtree(work_dir, ignore_errors=True)
        row["error"] = "'plip' komutu bulunamadi (PATH?)"
        return row

    xmls = sorted(work_dir.glob("*.xml"))
    if not xmls:
        err = (res.stderr.strip() or res.stdout.strip() or "XML uretilmedi")
        row["error"] = err.splitlines()[-1][:300]
        shutil.rmtree(work_dir, ignore_errors=True)
        return row

    final_xml = out_dir / f"{pdb_path.stem}_report.xml"
    shutil.move(str(xmls[0]), str(final_xml))
    shutil.rmtree(work_dir, ignore_errors=True)

    n_sites, n_inter, composites, hetids, parse_err = inspect_xml(final_xml, resname)
    row["n_sites"] = n_sites
    row["n_interactions"] = n_inter
    row["composite"] = ";".join(composites)
    row["other_ligands"] = ";".join(sorted(set(h for h in hetids if h and h != resname)))
    if parse_err:
        row["error"] = parse_err
    elif n_sites == 0:
        row["error"] = f"'{resname}' binding site XML'de yok (ligand tespit edilmedi)"
    elif n_inter == 0:
        row["error"] = "binding site var ama hic etkilesim yok"
    row["ok"] = res.returncode == 0 and n_sites > 0 and n_inter > 0
    return row


def main():
    ap = argparse.ArgumentParser(description="Kompleksler icin izole PLIP calistirma")
    ap.add_argument("--in-dir", required=True, help="merge_receptor_ligand.py cikti klasoru")
    ap.add_argument("--out-dir", default="top500_plip_out", help="XML rapor cikti klasoru")
    ap.add_argument("--jobs", type=int, default=1, help="Paralel is sayisi (varsayilan: 1)")
    ap.add_argument("--timeout", type=int, default=600, help="Dosya basina saniye limiti")
    ap.add_argument("--resname", default="LIG", help="Ligand residue adi (varsayilan: LIG)")
    ap.add_argument("--limit", type=int, default=0, help="Sadece ilk N kompleksi isle (pilot)")
    ap.add_argument("--plip-arg", action="append", default=[],
                    help="PLIP'e ek argüman, tekrarlanabilir (orn. --plip-arg --breakcomposite)")
    ap.add_argument("--results-csv", default="plip_results.csv",
                    help="Tum dosyalar icin QC tablosu")
    args = ap.parse_args()

    in_dir, out_dir = Path(args.in_dir), Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pdb_files = sorted(p for p in in_dir.glob("*.pdb"))
    if not pdb_files:
        sys.exit(f"[HATA] {in_dir} icinde .pdb dosyasi yok")
    if args.limit:
        pdb_files = pdb_files[:args.limit]
        print(f"[PILOT] sadece ilk {len(pdb_files)} kompleks islenecek")

    rows = []

    def _work(p):
        return run_plip_one(p, out_dir, args.plip_arg, args.timeout, args.resname)

    if args.jobs > 1:
        with ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futures = {ex.submit(_work, p): p for p in pdb_files}
            for i, fut in enumerate(as_completed(futures), 1):
                row = fut.result()
                rows.append(row)
                print(f"[{i}/{len(pdb_files)}] {row['complex']}: "
                      f"{'OK' if row['ok'] else 'HATA'} "
                      f"({row['n_sites']} site, {row['n_interactions']} etkilesim)")
    else:
        for i, p in enumerate(pdb_files, 1):
            row = _work(p)
            rows.append(row)
            print(f"[{i}/{len(pdb_files)}] {row['complex']}: "
                  f"{'OK' if row['ok'] else 'HATA'} "
                  f"({row['n_sites']} site, {row['n_interactions']} etkilesim)")

    rows.sort(key=lambda r: r["complex"])
    with open(args.results_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n_ok = sum(1 for r in rows if r["ok"])
    n_comp = sum(1 for r in rows if r["composite"])
    print(f"\n{n_ok}/{len(rows)} basarili.  QC tablosu -> {args.results_csv}")
    if n_ok < len(rows):
        print("Basarisiz ornekler:")
        for r in rows:
            if not r["ok"]:
                print(f"  {r['complex']}: {r['error']}")
                if sum(1 for x in rows if not x["ok"]) > 10:
                    break
    if n_comp:
        print(f"\n[UYARI] {n_comp} komplekste ligand KOMPOZIT olarak raporlandi "
              "(PLIP yakin HETATM'leri birlestirdi).")
        print("        Fingerprint'i bozar; '--plip-arg --breakcomposite' ile tekrar dene.")
    if rows and rows[0]["other_ligands"]:
        print(f"\n[BILGI] XML'de baska binding site'lar da var: {rows[0]['other_ligands']}")
        print("        reference_fingerprint.py bunlari ELEMELI "
              f"(sadece hetid == '{args.resname}').")


if __name__ == "__main__":
    main()
