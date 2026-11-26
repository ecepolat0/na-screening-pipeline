#!/usr/bin/env python3
"""
merge_receptor_ligand.py  (v2 - metin tabanli)

Docking'de kullanilan receptor PDB'sini, ligand PDB klasorundeki her dosyayla
tek bir kompleks PDB dosyasinda birlestirir. PLIP receptor + ligandi AYNI
dosyada, ligandi HETATM olarak gormek ister.

v1'DEN FARKI (ve NEDEN):
  1) Biopython PDBParser/PDBIO round-trip'i TAMAMEN kaldirildi.
     - PDBParser ayni residue icinde AYNI ISIMDE iki atom gorurse ikincisini
       SESSIZCE ATIYOR (QUIET=True ile uyari da gormuyorsun). Obabel/Meeko
       ciktilarinda tekrar eden atom adlari mumkun -> ligandtan atom kaybi.
     - PDBIO CONECT kayitlarini YAZMIYOR. CONECT olmadan OpenBabel (PLIP'in
       okuyucusu) ligand baglarini mesafeden tahmin eder; dogal urunlerdeki
       gergin halkalar / alisilmadik valanslarda bag derecesi ve aromatiklik
       yanlis cikabilir -> pi-stacking, salt bridge, H-bond donor/acceptor
       atamalari bozulur.
  2) Element tahmini duzeltildi. v1'deki
        "".join(c for c in name if c.isalpha())[:1]
     Cl -> C, Br -> B (bor!), Se -> S yapiyordu. Halojenli dogal urunlerde
     halojen bagi tespiti tamamen kaybolurdu. Artik once PDB'nin 77-78.
     kolonundaki element alani okunuyor, yoksa iki harfli element tablosuyla
     tahmin ediliyor ve uyari basiliyor.
  3) Chain ID cakismasi artik sadece uyari degil: bos bir chain ID otomatik
     seciliyor (v1'de receptor'de Z varsa 500 dosyanin hepsi patlardi).
  4) Receptor bir KEZ isleniyor, her ligand icin deepcopy yok -> cok daha hizli.
  5) --limit ile once kucuk bir pilot kosusu yapabilirsin.

DIKKAT: --receptor olarak docking'de FIILEN kullanilan receptor'u ver. Bu
top500 duzeltilmis (Ca2+ iceren) receptor'le yapilan re-docking'den geliyorsa
o dosyayi ver; yoksa Ca2+ koordinasyon kalintilari (Asp293, Gly297, Asp324,
Gly345, Asn347) yanlis degerlendirilir. Ayrica PLIP ciktisinda gorecegin
residue NUMARALARI bu dosyanin numaralandirmasidir (3TI-serisi vs 6G01/5NWE
+1 kaymasi burada belirlenir).

Kullanim:
    python merge_receptor_ligand.py --receptor receptor.pdb \
        --ligand-dir top500_pdb --out-dir top500_complex_pdb --limit 5
    python merge_receptor_ligand.py --receptor receptor.pdb \
        --ligand-dir top500_pdb --out-dir top500_complex_pdb
"""

import argparse
import sys
from pathlib import Path

LIGAND_RESNAME = "LIG"
PREFERRED_CHAIN_IDS = "ZYXWVUTS"

TWO_LETTER_ELEMENTS = {
    "CL", "BR", "SI", "SE", "FE", "ZN", "MG", "MN", "NA", "CA", "CU", "CO",
    "NI", "AS", "AL", "LI", "SN", "SB", "TE", "PT", "AU", "HG", "PB", "IN",
    "GA", "GE", "MO", "AG", "CD", "BA", "SR", "RB", "CS", "ZR", "TI", "CR",
    "BE", "RU", "RH", "PD",
}


def _pad(line: str) -> str:
    return line.ljust(80)


def _serial(line: str):
    try:
        return int(line[6:11])
    except (ValueError, IndexError):
        return None


def guess_element(name_field: str) -> str:
    """
    PDB konvansiyonu: tek harfli elementlerde atom adi 14. kolondan baslar
    (13. kolon bos). Iki harfli elementler 13-14. kolonu doldurur.
    """
    if name_field[:1] == " ":
        letters = "".join(c for c in name_field if c.isalpha())
        return letters[:1].upper() if letters else "C"
    two = name_field[:2].strip().upper()
    if two in TWO_LETTER_ELEMENTS:
        return two
    letters = "".join(c for c in name_field if c.isalpha())
    return letters[:1].upper() if letters else "C"


def read_pdb(path: Path):
    """ATOM/HETATM/TER ve CONECT satirlarini ayri ayri dondurur."""
    atom_lines, conect_lines = [], []
    n_models = 0
    for raw in path.read_text(errors="replace").splitlines():
        if raw.startswith("MODEL"):
            n_models += 1
            continue
        if raw.startswith(("ATOM", "HETATM", "TER")):
            atom_lines.append(_pad(raw))
        elif raw.startswith("CONECT"):
            conect_lines.append(_pad(raw))
    return atom_lines, conect_lines, n_models


def renumber(lines, start=1):
    """Serial numaralarini bastan sona sirali yeniden atar, eski->yeni map dondurur."""
    out, mapping = [], {}
    serial = start
    for line in lines:
        old = _serial(line)
        new_line = line[:6] + f"{serial:>5}" + line[11:]
        if line.startswith(("ATOM", "HETATM")) and old is not None:
            mapping[old] = serial
        serial += 1
        out.append(new_line)
    return out, mapping, serial


def remap_conect(conect_lines, mapping):
    """CONECT kayitlarindaki serial'leri yeni numaralara cevirir."""
    out = []
    for line in conect_lines:
        nums, ok = [], True
        for i in range(6, 31, 5):
            field = line[i:i + 5].strip()
            if not field:
                continue
            try:
                n = int(field)
            except ValueError:
                ok = False
                break
            if n not in mapping:
                ok = False
                break
            nums.append(mapping[n])
        if ok and len(nums) >= 2:
            out.append("CONECT" + "".join(f"{n:>5}" for n in nums))
    return out


def build_ligand_block(lig_atom_lines, start_serial, chain_id, resname, resseq=1):
    """
    Ligand ATOM/HETATM satirlarini kolon kolon yeniden yazar:
    record -> HETATM, resname -> LIG, chain -> Z, resseq -> 1, altloc -> bos.
    Atom adi, koordinat, occupancy/B-factor ve element KORUNUR.
    """
    out, mapping, guessed = [], {}, []
    serial = start_serial
    for line in lig_atom_lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        old = _serial(line)
        name = line[12:16]
        element = line[76:78].strip()
        if not element:
            element = guess_element(name)
            guessed.append((name.strip(), element))
        coords = line[30:54]
        if not coords.strip():
            raise ValueError(f"koordinat alani bos: {line[:30]!r}")
        occ_b = line[54:66]
        if not occ_b.strip():
            occ_b = "  1.00  0.00"

        new_line = (
            "HETATM"
            + f"{serial:>5}"
            + " "
            + name
            + " "                      # altloc
            + f"{resname:>3}"
            + " "
            + chain_id
            + f"{resseq:>4}"
            + "    "                   # icode + 3 bosluk
            + coords
            + occ_b
            + " " * 10                 # segid alani
            + f"{element.upper():>2}"
            + "  "                     # charge
        )
        if old is not None:
            mapping[old] = serial
        serial += 1
        out.append(new_line)
    return out, mapping, serial, guessed


def main():
    ap = argparse.ArgumentParser(
        description="Receptor + ligand PDB'lerini PLIP icin tek dosyada birlestirir")
    ap.add_argument("--receptor", required=True, help="Docking'de kullanilan receptor PDB")
    ap.add_argument("--ligand-dir", required=True, help="Ligand PDB klasoru")
    ap.add_argument("--out-dir", default="top500_complex_pdb", help="Kompleks PDB cikti klasoru")
    ap.add_argument("--resname", default=LIGAND_RESNAME, help="Ligand residue adi (varsayilan: LIG)")
    ap.add_argument("--chain-id", default=None, help="Ligand chain ID (varsayilan: bos olan ilki)")
    ap.add_argument("--limit", type=int, default=0, help="Sadece ilk N ligandi isle (pilot icin)")
    args = ap.parse_args()

    receptor_path = Path(args.receptor)
    if not receptor_path.is_file():
        sys.exit(f"[HATA] receptor bulunamadi: {receptor_path}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # --- receptor'u BIR KEZ hazirla ---
    rec_atoms, rec_conects, n_models = read_pdb(receptor_path)
    if not rec_atoms:
        sys.exit(f"[HATA] {receptor_path} icinde ATOM/HETATM satiri yok")
    if n_models > 1:
        print(f"[UYARI] receptor'de {n_models} MODEL var; hepsi tek modelde birlesecek")

    rec_lines, rec_map, next_serial = renumber(rec_atoms, start=1)
    rec_conect_lines = remap_conect(rec_conects, rec_map)

    used_chains = {ln[21] for ln in rec_lines if ln.startswith(("ATOM", "HETATM"))}
    if args.chain_id:
        chain_id = args.chain_id
        if chain_id in used_chains:
            sys.exit(f"[HATA] '{chain_id}' chain'i receptor'de zaten kullanilmis")
    else:
        free = [c for c in PREFERRED_CHAIN_IDS if c not in used_chains]
        if not free:
            sys.exit("[HATA] bos chain ID bulunamadi, --chain-id ile elle ver")
        chain_id = free[0]

    n_het = sum(1 for ln in rec_lines if ln.startswith("HETATM"))
    print(f"Receptor: {len(rec_lines)} satir, {n_het} HETATM, chain'ler={sorted(used_chains)}")
    print(f"Ligand chain ID = '{chain_id}', resname = '{args.resname}'")
    if n_het:
        het_names = sorted({ln[17:20].strip() for ln in rec_lines if ln.startswith("HETATM")})
        print(f"  receptor HETATM turleri: {het_names}")
        print("  -> PLIP bunlarin bir kismini AYRI ligand olarak raporlayabilir "
              f"(ozellikle metal iyonlari). XML'de '{args.resname}' binding site'ini sec.")

    receptor_block = "\n".join(ln.rstrip() for ln in rec_lines)

    # --- ligandlar ---
    ligand_files = sorted(Path(args.ligand_dir).glob("*.pdb"))
    if not ligand_files:
        sys.exit(f"[HATA] {args.ligand_dir} icinde .pdb dosyasi yok")
    if args.limit:
        ligand_files = ligand_files[:args.limit]
        print(f"[PILOT] sadece ilk {len(ligand_files)} ligand islenecek")

    n_ok = n_fail = 0
    no_conect, guessed_any = [], set()

    for lig_path in ligand_files:
        try:
            lig_atoms, lig_conects, _ = read_pdb(lig_path)
            lig_atoms = [ln for ln in lig_atoms if not ln.startswith("TER")]
            if not lig_atoms:
                raise ValueError("atom bulunamadi")

            lig_block, lig_map, _, guessed = build_ligand_block(
                lig_atoms, next_serial, chain_id, args.resname)
            lig_conect_lines = remap_conect(lig_conects, lig_map)

            if not lig_conect_lines:
                no_conect.append(lig_path.name)
            for nm, el in guessed:
                guessed_any.add((nm, el))

            body = [receptor_block]
            body.extend(ln.rstrip() for ln in lig_block)
            body.append("TER")
            body.extend(rec_conect_lines)
            body.extend(lig_conect_lines)
            body.append("END")

            out_path = out_dir / f"{lig_path.stem}_complex.pdb"
            out_path.write_text("\n".join(body) + "\n")
            n_ok += 1
        except Exception as e:
            print(f"[HATA] {lig_path.name}: {e}")
            n_fail += 1

    print(f"\n{n_ok} kompleks olusturuldu, {n_fail} basarisiz.")
    print(f"Cikti klasoru: {out_dir}")
    if no_conect:
        print(f"\n[UYARI] {len(no_conect)} ligandda CONECT kaydi YOK "
              f"(orn. {no_conect[:3]}). OpenBabel baglari mesafeden tahmin edecek; "
              "dogal urunlerde bag derecesi/aromatiklik hatasi riski var.")
        print("        Cozum: ligand PDB'lerini 'obabel -ipdbqt x.pdbqt -opdb -O x.pdb' "
              "ile uretirken CONECT'in yazildigini dogrula.")
    if guessed_any:
        print(f"\n[UYARI] {len(guessed_any)} atom adinda element kolonu (77-78) bostu, "
              "tahmin edildi:")
        for nm, el in sorted(guessed_any)[:15]:
            print(f"        {nm!r} -> {el}")
        print("        Halojen/kukurt iceren molekullerde bunu MUTLAKA gozle dogrula.")


if __name__ == "__main__":
    main()
