"""
Toplu SDF -> PDBQT donusumu (Meeko, rigid_macrocycles=True)
16 cekirdek icin multiprocessing.Pool ile paralel calisir.

Onceki elle-16-parcaya-bolme adimi burada gerekmiyor: Pool.imap_unordered
isleri dinamik olarak isci proseslere dagitiyor, bu yuzden bazi moleküller
digerlerinden yavas olsa bile yuk dengesi bozulmuyor.

Meeko surum notu: rigid_macrocycles parametresi >=0.4.0 icin gecerli.
Daha eski surumlerde (<=0.3.x) yerine macrocycle=False kullanilmali.
Kontrol icin: pip show meeko
"""

import os
import re
import multiprocessing as mp
from rdkit import Chem
from meeko import MoleculePreparation, PDBQTWriterLegacy

# ---- ayarlar ----
INPUT_SDF = "kutuphane_gypsum.sdf"     # ana Gypsum-DL ciktisi (tum kutuphane, tek dosya)
OUTPUT_DIR = "pdbqt_output"            # Vina-GPU --ligand_directory buraya isaret edecek
N_WORKERS = 16
LOG_FILE = "meeko_hatalar.log"
CHUNKSIZE = 8                          # her worker'in tek seferde aldigi molekul sayisi

os.makedirs(OUTPUT_DIR, exist_ok=True)


def safe_filename(name: str) -> str:
    """Dosya adinda sorun cikarabilecek karakterleri (bosluk, ozel karakterler) temizler."""
    name = name.strip() or "unnamed"
    return re.sub(r"[^\w\-.]", "_", name)


def convert_one(args):
    """Tek bir molekulu (molblock string olarak) PDBQT'ye cevirir.
    Molblock string olarak gonderiliyor cunku RDKit Mol nesnelerini
    process'ler arasi pickle'lamak yerine string daha guvenli/tutarli."""
    name, molblock = args
    out_path = os.path.join(OUTPUT_DIR, f"{safe_filename(name)}.pdbqt")

    try:
        mol = Chem.MolFromMolBlock(molblock, removeHs=False)
        if mol is None:
            return (name, False, "RDKit molblock'u parse edemedi (None mol)")

        preparator = MoleculePreparation(rigid_macrocycles=True)
        mol_setups = preparator.prepare(mol)

        if not mol_setups:
            return (name, False, "prepare() bos setup listesi dondurdu")

        setup = mol_setups[0]
        pdbqt_string, is_ok, err_msg = PDBQTWriterLegacy.write_string(setup)
        if not is_ok:
            return (name, False, f"PDBQT yazimi basarisiz: {err_msg}")

        with open(out_path, "w") as f:
            f.write(pdbqt_string)
        return (name, True, None)

    except Exception as e:
        return (name, False, f"beklenmeyen hata: {e}")


def main():
    tasks = []
    suppl = Chem.SDMolSupplier(INPUT_SDF, removeHs=False, sanitize=True)
    for idx, mol in enumerate(suppl):
        if mol is None:
            print(f"[UYARI] {idx}. molekul orijinal SDF'ten hic parse olmadi, atlaniyor")
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{idx}"
        molblock = Chem.MolToMolBlock(mol)
        tasks.append((name, molblock))

    print(f"Toplam {len(tasks)} molekul, {N_WORKERS} islemde paralel cevriliyor...")

    ok_count = 0
    fail_log = []

    with mp.Pool(N_WORKERS) as pool:
        for name, success, err in pool.imap_unordered(convert_one, tasks, chunksize=CHUNKSIZE):
            if success:
                ok_count += 1
            else:
                fail_log.append((name, err))

    print(f"Bitti: {ok_count}/{len(tasks)} basarili, {len(fail_log)} basarisiz")

    if fail_log:
        with open(LOG_FILE, "w") as f:
            for name, err in fail_log:
                f.write(f"{name}\t{err}\n")
        print(f"Basarisiz olanlar {LOG_FILE} dosyasina yazildi")


if __name__ == "__main__":
    main()
