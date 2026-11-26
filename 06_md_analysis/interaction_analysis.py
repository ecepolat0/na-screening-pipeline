#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
interaction_analysis.py  surum 4.3

Docked pozdaki protein-ligand etkilesimlerinin MD boyunca korunmasini olcer, kalinti
numaralarini referans kristal yapinin numaralandirmasina (or. N2) cevirir ve makaleye
uygun bir etkilesim sekli cizer.

Uc betigin birlesimidir:
    interaction_occupancy_docked.py (surum 3)   ->  "md" komutu
    residue_number_bridge.py (surum 1 ve 2)        ->  "ref" komutu ve md komutundaki --ref secenekleri

==========================================================================================
KULLANIM
==========================================================================================

1) KURULUM (bir kez)
    conda create -n prolif -c conda-forge python=3.11 prolif mdanalysis rdkit matplotlib pandas
    conda activate prolif

2) HER SEY TEK KOMUTLA: MD analizi + referans numaralari + makale sekli
    python3 interaction_analysis.py md -s prot_lig.pdb -f fit.xtc -l LIG \
        --docked docked_complex.pdb --begin 20 --step 10 \
        --ref 3TI4.pdb --ref-name N2 --short \
        --check R118 E119 D151 R152 R224 E276 R292 R371 Y406 \
        -o kompleks1

    --ref verilmezse her sey MD numaralariyla yazilir (eski interaction_occupancy_docked.py gibi).
    Komut adi yazilmazsa "md" varsayilir; eski komutlarin aynen calisir.

3) YALNIZCA SEKLI / NUMARALARI YENIDEN URET (MD'yi tekrar hesaplamadan, saniyeler surer)
    Sekil ayarlarini (genislik, renk, siralama ...) degistirmek icin MD'yi yeniden calistirma:
    python3 interaction_analysis.py ref --md prot_lig.pdb --ref 3TI4.pdb --ref-name N2 \
        --table kompleks1_occupancy.csv kompleks1_docked_comparison.csv \
        --time-series kompleks1_time_series.csv --figure --short -o kompleks1_v2

    Ayrintili secenek listesi:
        python3 interaction_analysis.py md -h
        python3 interaction_analysis.py ref -h

------------------------------------------------------------------------------------------
GIRDILERI HAZIRLAMA (md komutu)
------------------------------------------------------------------------------------------
-s  topoloji, trajektoriyle AYNI atomlar
      .tpr onerilir (yuk kontrolu yapilabilir). MDAnalysis tpr surumunu okuyamazsa
      ("tpx version 138 ... not support") bag bilgisiyle bir PDB yaz:
          gmx trjconv -s prot_lig.tpr -f fit.xtc -dump 0 -conect -o prot_lig.pdb    (grup: System)
      -conect onerilir. CONECT satiri olmayan PDB de calisir: betik baglari ilk analiz
      karesinden bir kez tahmin eder ve log'a uyari yazar (surum 4.1).
-f  PBC duzeltilmis trajektori (ligand ve protein butun, ligand proteinin yaninda):
          gmx trjconv -s md.tpr -f md.xtc -n index.ndx -o whole.xtc -pbc mol -center   (merkez: Protein, cikti: Protein_LIG)
          gmx trjconv -s prot_lig.tpr -f whole.xtc -o fit.xtc -fit rot+trans            (fit: Backbone, cikti: System)
      Atom sayisi kontrolu: gmx check -f fit.xtc  ve  gmx check -s prot_lig.tpr  ayni sayiyi vermeli.
-l  ligandin kalinti adi:  grep -A20 "\\[ molecules \\]" topol.top
--docked  PLIP'e verdigin docked kompleks PDB'si (protein + ligand) ya da MD'yi docked pozdan
      baslattiysan minimizasyondan ONCEKI .gro. Hidrojensiz / farkli numarali olabilir, eslenir.
--plip    (istege bagli) ayni docked dosya icin PLIP report.xml   (plip -f docked.pdb -x)
--begin   denge sonrasi baslangic (ns), RMSD platosundan. (Kalan kare / --step) >= 100 olmali.
--ref     RCSB'den indirilen HAM kristal PDB (curl -O https://files.rcsb.org/download/3TI4.pdb).
      Kendi hazirladigin/yeniden numaralandirdigin dosyayi verme.
--check referans numaralandirmasinda bekledigin aktif bolge kalintilari (tek harf + numara).
      Ekranda hepsinin yaninda OK yazmali; "!!" varsa hizalama kaymis demektir.

------------------------------------------------------------------------------------------
CIKTILAR (-o on ekiyle)
------------------------------------------------------------------------------------------
md komutu:
    *_occupancy.csv               gorulen tum etkilesimler: docked var/yok, iki olcut icin MD dolulugu
                                (--ref ile: kalinti_ref, <ad>_no, <ad>_kalinti sutunlari eklenir)
    *_docked_comparison.csv  docked pozdaki her etkilesimin MD'deki durumu + MD'de yeni olusanlar
    *_time_series.csv          kare kare var/yok tablosu (basliklar MD numarasiyla), korunma orani, Tanimoto
    *_interactions.pdf/.svg/.png/.tiff   makale sekli (solda docked, ortada zaman, sagda doluluk)
    *_residue_bridge.csv        (--ref ile) her MD kalintisinin referanstaki karsiligi
    *_docked_md_topology.pdb    ProLIF'in degerlendirdigi docked poz; PyMOL'de docked dosyanin ustune koy
    *_log.txt                   parametreler, olcutler, esleme ozeti, numara koprusu, TUM UYARILAR
ref komutu:
    *_residue_bridge.csv, *_<table>_ref.csv, *_<time_series>_ref.csv, (--figure ile) *_etkilesim.*

------------------------------------------------------------------------------------------
CALISTIRDIKTAN SONRA KONTROL ET
------------------------------------------------------------------------------------------
    1. *_log.txt icindeki UYARILAR listesi
    2. log'daki ligand SMILES'i ve net yuk dogru mu
    3. *_docked_md_topology.pdb docked dosyayla ust uste geliyor mu
    4. --check listesinin tumu OK mi; referans ozdesligi yuksek mi (ayni protein icin ~%95+)

------------------------------------------------------------------------------------------
SEKIL AYARLARI (iki komutta da)
------------------------------------------------------------------------------------------
    --short                  R292 (varsayilan ARG292)
    --label ref_md         R292 (R212): referans + MD numarasi
    --figure-width 8.5    tek sutun (varsayilan 17 cm = cift sutun)
    --figure-order kalinti    satirlari kalinti numarasina gore sirala (varsayilan doluluk)
    --figure-colour siyah      siyah-beyaz
    --figure-fontsize 8         yazi boyutu (varsayilan 7 pt, Arial)
    --figure-min-occupancy 5   sekle girecek en dusuk MD dolulugu (docked'dakiler her zaman girer)
    --figure-no-occupancy     sagdaki doluluk panelini cizme
    --figure-raw-name          ProLIF adlarini koru (HBAcceptor, Anionic ...)

------------------------------------------------------------------------------------------
NUMARALANDIRMA HAKKINDA
------------------------------------------------------------------------------------------
MD topolojisi kalintilari kendi numaralar (cogu zaman 1'den baslar). Kristal yapi ve literatur
ise tam proteindeki konumu (or. N2 numaralandirmasi: R118, R292, R371, Y406) kullanir. Fark
sabit degildir (insersiyon/delesyonlar yuzunden bolgeye gore degisir), bu yuzden numaralar
dizi hizalamasiyla eslenir. Farkli numaralandirmali yapilari (or. N1 numarali 6G01 ile N2
numarali 3TI4) karsilastirirken ikisini birden --ref olarak ver: kopru tablosunda her MD
kalintisinin iki adi yan yana yazilir.

------------------------------------------------------------------------------------------
OLCUTLER
------------------------------------------------------------------------------------------
Iki olcut seti ayni anda hesaplanir:
    prolif  ProLIF varsayilanlari (birincil; 'durum' sutunu buna gore)
    plip    PLIP'in esikleri ve hidrofobik atom tanimi (PLIP sonuclariyla yan yana koymak icin)
    --primary plip ile birincil olcut degistirilebilir.
Docked poz da MD kareleri de ayni aracla (ProLIF), ayni olcutlerle ve ayni kimyayla (MD
topolojisinin bag mertebeleri, yukleri, protonasyonu) degerlendirilir; "docked'da var / MD'de
yok" farki arac ya da tanim farkindan kaynaklanamaz.

--docked dosyasi iki sekilde okunur:
    birebir : atomlar MD sistemiyle ayni sayida ve ayni adlardaysa koordinatlar dogrudan kullanilir.
    esleme  : dosya farkliysa agir atomlar MD topolojisine eslenir (protein dizi hizalamasiyla,
              ligand bag grafigiyle); eksik hidrojenler MD'deki yerel geometriden kurulur.
"""
import argparse
import collections
import csv
import difflib
import os
import re
import string
import sys
import warnings
import xml.etree.ElementTree as ET

# MD analizi icin gereken agir kutuphaneler. "ref" komutu bunlar olmadan da calisir.
try:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)   # MDAnalysis.topology.tables uyarisi
        import numpy as np
        import pandas as pd
        import MDAnalysis as mda
        from MDAnalysis.lib.distances import capped_distance, distance_array
        warnings.filterwarnings("ignore", category=DeprecationWarning)   # MDAnalysis kendi filtresini ekliyor
        import prolif as plf
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
    _MD_IMPORT_ERROR = None
except ImportError as _e:   # pragma: no cover
    _MD_IMPORT_ERROR = _e


# ======================================================================================
# BOLUM 1: MD ETKILESIM ANALIZI (eski interaction_occupancy_docked.py surum 3)
# ======================================================================================

# --------------------------------------------------------------------------------------
# Olcutler
# --------------------------------------------------------------------------------------
BASE_TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic",
              "CationPi", "PiCation", "XBDonor", "XBAcceptor"]
if _MD_IMPORT_ERROR is None:   # PLIP esikli etkilesim siniflari (ProLIF gerektirir)
    _I = plf.interactions


    class HydrophobicPLIP(_I.Hydrophobic):
        # PLIP: yalnizca C/H komsusu olan karbonlar, <= 4.0 A (ProLIF varsayilani metil gruplarini saymaz)
        def __init__(self):
            super().__init__(hydrophobic="[#6;!$([#6]~[!#1;!#6])]", distance=4.0)


    class HBDonorPLIP(_I.HBDonor):
        def __init__(self):
            super().__init__(distance=4.1, DHA_angle=(100, 180))


    class HBAcceptorPLIP(_I.HBAcceptor):
        def __init__(self):
            super().__init__(distance=4.1, DHA_angle=(100, 180))


    class AnionicPLIP(_I.Anionic):
        def __init__(self):
            super().__init__(distance=5.5)


    class CationicPLIP(_I.Cationic):
        def __init__(self):
            super().__init__(distance=5.5)


    class CationPiPLIP(_I.CationPi):
        def __init__(self):
            super().__init__(distance=6.0)


    class PiCationPLIP(_I.PiCation):
        def __init__(self):
            super().__init__(distance=6.0)


    class PiStackingPLIP(_I.PiStacking):
        def __init__(self):
            super().__init__(ftf_kwargs={"distance": 5.5, "plane_angle": (0, 30)},
                             etf_kwargs={"distance": 5.5, "plane_angle": (60, 90)})


    class XBDonorPLIP(_I.XBDonor):
        def __init__(self):
            super().__init__(distance=4.0, AXD_angle=(135, 180), XAR_angle=(90, 150))


    class XBAcceptorPLIP(_I.XBAcceptor):
        def __init__(self):
            super().__init__(distance=4.0, AXD_angle=(135, 180), XAR_angle=(90, 150))


CRITERIA_TEXT = {
    "plip": [
        "Hidrofobik : yalnizca C/H komsulu karbonlar arasi <= 4.0 A",
        "H-bagi     : donor-akseptor <= 4.1 A, D-H...A acisi >= 100 derece",
        "Iyonik     : yuklu atomlar arasi <= 5.5 A (PLIP yuk merkezleri arasini olcer)",
        "Pi-istif   : halka merkezleri <= 5.5 A, duzlem acisi 0-30 (paralel) veya 60-90 (T)",
        "Pi-katyon  : katyon-halka merkezi <= 6.0 A",
        "Halojen    : <= 4.0 A, acilar 135-180 ve 90-150 derece",
    ],
    "prolif": [
        "Hidrofobik : ProLIF hidrofobik atom tanimi (metil ve halka CH2 haric) <= 4.5 A",
        "H-bagi     : donor-akseptor <= 3.5 A, D-H...A acisi 130-180 derece",
        "Iyonik     : yuklu atomlar arasi <= 4.5 A",
        "Pi-istif   : yuz-yuze <= 5.5 A (0-35 derece), kenar-yuz <= 6.5 A (50-90 derece)",
        "Pi-katyon  : <= 4.5 A, aci 0-30 derece",
        "Halojen    : <= 3.5 A, acilar 130-180 ve 80-140 derece",
    ],
}

# PLIP etiketi -> ProLIF temel tip(ler)i. ProLIF adlari ligandin bakis acisindandir.
PLIP_MAP = {
    "hydrophobic_interaction": ["Hydrophobic"],
    "hydrogen_bond": ["HBDonor", "HBAcceptor"],
    "salt_bridge": ["Anionic", "Cationic"],
    "pi_stack": ["PiStacking"],
    "pi_cation_interaction": ["PiCation", "CationPi"],
    "halogen_bond": ["XBDonor", "XBAcceptor"],
    "water_bridge": [],
    "metal_complex": [],
}

RES_ALIASES = {}
for _std, _alts in {
    "HIS": "HID HIE HIP HSD HSE HSP HIN HISD HISE HISH HISA HISB HIS1 HIS2",
    "CYS": "CYX CYM CYS2 CYSH",
    "ASP": "ASH ASPH ASPP",
    "GLU": "GLH GLUH GLUP",
    "LYS": "LYN LYSH",
}.items():
    for _a in _alts.split():
        RES_ALIASES[_a] = _std
STD_AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
SOLVENT_ION = set("HOH WAT SOL H2O TIP3 TIP4 TIP5 SPC NA CL K MG CA ZN MN FE CU SOD CLA POT NA+ CL- K+ SO4 PO4".split())
# kuvvet alanlari arasinda degisen agir atom adlari -> PDB adi
ATOM_ALIASES = {"OT1": "O", "OC1": "O", "O1": "O", "O'": "O", "OT2": "OXT", "OC2": "OXT", "O2": "OXT", "O''": "OXT"}

WARNINGS = []
LOG = []


def warn(msg):
    WARNINGS.append(msg)
    print(f"\nUYARI: {msg}", file=sys.stderr)


def info(msg=""):
    LOG.append(msg)
    print(msg)


def die(msg):
    sys.exit(f"\nHATA: {msg}")


def norm_res(name):
    n = name.strip().upper()
    n = RES_ALIASES.get(n, n)
    if len(n) == 4 and n[0] in "NC" and RES_ALIASES.get(n[1:], n[1:]) in STD_AA:
        n = RES_ALIASES.get(n[1:], n[1:])  # AMBER uc kalinti adlari (NALA, CGLY ...)
    return n


def canon_atom(resname, name):
    n = name.strip().upper()
    if resname == "ILE" and n == "CD":
        return "CD1"
    return ATOM_ALIASES.get(n, n)


def res_chain(res):
    if hasattr(res.atoms, "chainIDs"):
        return str(res.atoms[0].chainID).strip()
    return ""



# --------------------------------------------------------------------------------------
# Yukleme ve numaralandirma
# --------------------------------------------------------------------------------------
def load_universe(top, traj):
    """Topolojiyi yukler. .tpr ise PDB kalinti numaralarini da yakalar.

    MDAnalysis .tpr okurken kalinti numaralarini (resinfo.nr) atar ve 1'den baslayan sirali
    numara verir. Burada MDAnalysis'in kendi okuyucusu calisirken okunan tam sayilar izlenerek
    gercek numaralar alinir.
    """
    captured, state = {}, {"last": None}
    patched = False
    if top.lower().endswith(".tpr"):
        try:
            import MDAnalysis.topology.tpr.utils as tu
            o_res, o_mol = tu.do_resinfo, tu.do_moltype

            def resinfo(data, symtab, fver, nres):
                ints, orig = [], data.unpack_int

                def spy():
                    v = orig()
                    ints.append(v)
                    return v
                data.unpack_int = spy
                try:
                    names = o_res(data, symtab, fver, nres)
                finally:
                    del data.unpack_int
                state["last"] = ints[1::2] if len(ints) == 2 * nres else None
                return names

            def moltype(*a, **k):
                state["last"] = None
                mt = o_mol(*a, **k)
                name = mt.name.decode() if isinstance(mt.name, bytes) else str(mt.name)
                captured[name] = state["last"]
                return mt
            tu.do_resinfo, tu.do_moltype = resinfo, moltype
            patched = True
        except Exception:
            patched = False
    try:
        u = mda.Universe(top, traj)
    except Exception as e:
        die(f"dosyalar okunamadi: {e}\n      .tpr surumu desteklenmiyorsa:  gmx trjconv -s prot_lig.tpr -f fit.xtc "
            f"-dump 0 -o prot_lig.pdb   yazip -s olarak o PDB'yi ver.")
    finally:
        if patched:
            tu.do_resinfo, tu.do_moltype = o_res, o_mol

    if not hasattr(u.atoms, "elements"):
        warn("topolojide element bilgisi yok, atom adlarindan tahmin ediliyor (or. CA kalsiyum sanilabilir). "
             ".tpr kullan ya da element sutunu dolu bir PDB ver.")
        u.guess_TopologyAttrs(to_guess=["elements"])

    pdb_no, source = None, None
    if top.lower().endswith(".tpr"):
        try:
            nos = np.zeros(u.residues.n_residues, dtype=int)
            molnums, moltypes = u.residues.molnums, u.residues.moltypes
            for m in np.unique(molnums):
                idx = np.where(molnums == m)[0]
                nrs = captured.get(str(moltypes[idx[0]]))
                if nrs is None or len(nrs) != len(idx):
                    raise ValueError
                nos[idx] = nrs
            pdb_no, source = nos, "tpr (resinfo.nr)"
        except Exception:
            pdb_no = None
    if pdb_no is None:
        pdb_no = u.residues.resids.copy()
        if top.lower().endswith(".tpr"):
            source = "SIRALI (tpr'den PDB numaralari okunamadi)"
            warn("tpr'den PDB kalinti numaralari okunamadi; tablolardaki numaralar 1'den baslayan sirali numaralar. "
                 "Gercek numaralar icin --numbering ile gmx'in yazdigi bir PDB ver. (Docked eslemesi numaraya "
                 "bagli degildir, etkilenmez.)")
        else:
            source = "topoloji dosyasi"
    return u, pdb_no, source


def apply_numbering_pdb(u, pdb_no, path):
    ref = mda.Universe(path)
    if ref.atoms.n_atoms != u.atoms.n_atoms:
        die(f"--numbering dosyasinda {ref.atoms.n_atoms} atom var, topolojide {u.atoms.n_atoms}. Ayni sistemden uret: "
            f"gmx trjconv -s <tpr> -f <xtc> -dump 0 -o ref.pdb")
    same = np.mean(np.char.strip(ref.atoms.names.astype(str)) == np.char.strip(u.atoms.names.astype(str)))
    if same < 0.95:
        die(f"--numbering dosyasinin atom adlari topolojiyle uyusmuyor (%{100*same:.0f} ayni).")
    first = np.array([r.atoms[0].index for r in u.residues])
    chains = None
    if hasattr(ref.atoms, "chainIDs"):
        chains = np.array([str(c).strip() for c in ref.atoms.chainIDs[first]], dtype=object)
    return ref.atoms.resids[first].astype(int), chains


def build_residue_table(u, pdb_no, ref_chains, prot_all):
    """Her kalinti icin: ad, ProLIF'in gordugu numara, PDB numarasi, zincir harfi, gosterim etiketi."""
    res = u.residues
    n = res.n_residues
    is_prot = np.zeros(n, dtype=bool)
    is_prot[prot_all.residues.resindices] = True
    mda_chain = np.array([""] * n, dtype=object)
    if hasattr(u.atoms, "chainIDs"):
        mda_chain = np.array([str(r.atoms[0].chainID).strip() for r in res], dtype=object)
    if hasattr(res, "molnums"):
        mol = res.molnums
    else:
        mol = res.segindices
    # zincir harfi: once referans PDB, sonra tek harfli MDAnalysis zinciri, yoksa molekul sirasina gore A, B, ...
    letters = np.array([""] * n, dtype=object)
    prot_idx = np.where(is_prot)[0]
    if ref_chains is not None and all(len(c) == 1 for c in ref_chains[prot_idx]):
        letters = ref_chains.copy()
    elif all(len(c) == 1 for c in mda_chain[prot_idx]):
        letters = mda_chain.copy()
    else:
        order = list(dict.fromkeys(mol[prot_idx]))
        lut = {m: string.ascii_uppercase[i % 26] for i, m in enumerate(order)}
        for i in prot_idx:
            letters[i] = lut[mol[i]]
    multi = len(set(letters[prot_idx])) > 1
    tab = pd.DataFrame({
        "resindex": np.arange(n), "resname": res.resnames.astype(str), "seq_no": res.resids.astype(int),
        "pdb_no": np.asarray(pdb_no, dtype=int), "chain": letters, "mda_chain": mda_chain, "protein": is_prot,
    })
    tab["label"] = [f"{r}{no}" + (f".{c}" if multi and c else "")
                    for r, no, c in zip(tab["resname"], tab["pdb_no"], tab["chain"])]
    dup = tab[tab["protein"]].duplicated("label", keep=False)
    if dup.any():
        d = tab[tab["protein"]][dup]
        warn(f"{d['label'].nunique()} kalinti etiketi birden fazla kalintiya denk geliyor (or. {d['label'].iloc[0]}): "
             "zincirler ayni numaralari tasiyor ve zincir bilgisi yok. Etiketlere '~sira no' eklendi.")
        for i in d.index:
            tab.loc[i, "label"] = f"{tab.loc[i, 'label']}~{tab.loc[i, 'seq_no']}"
    return tab


# --------------------------------------------------------------------------------------
# Secim ve on kontroller
# --------------------------------------------------------------------------------------
def select_groups(u, a):
    prot_all = u.select_atoms("protein")
    if len(prot_all) == 0:
        die("topolojide protein bulunamadi.")
    sel = a.ligand_sel if a.ligand_sel else f"resname {a.ligand}"
    lig = u.select_atoms(sel)
    if len(lig) == 0:
        names = sorted(set(u.select_atoms("not protein").resnames))
        die(f"'{sel}' secimi bos. Protein disi kalintilar: {names}")
    if len(lig & prot_all):
        die("ligand secimi protein atomlari iceriyor.")
    if hasattr(u.atoms, "bonds") and len(lig.fragments) > 1:
        ids = [f"{r.resname} (sira no {r.resid})" for r in lig.residues]
        die(f"ligand secimi {len(lig.fragments)} ayri molekul iceriyor: {ids}. "
            f"Birini --ligand-sel ile sec (or. --ligand-sel 'resname {lig.residues[0].resname} and resid {lig.residues[0].resid}').")
    if not np.any(lig.elements == "H"):
        die("ligandda hidrojen yok. ProLIF acik hidrojen ister; .tpr ya da hidrojenli PDB kullan.")
    hfrac = float(np.mean(prot_all.elements == "H"))
    if hfrac < 0.35:
        die(f"protein atomlarinin yalnizca %{100*hfrac:.0f}'i hidrojen: polar olmayan hidrojenler eksik "
            "(birlesik-atom kuvvet alani ya da hidrojensiz PDB). Bu durumda bag mertebeleri ve yukler yanlis cikarilir.")
    return prot_all, lig


def ensure_bonds(u, prot_all, lig):
    """Topolojide bag yoksa (CONECT satirsiz PDB) protein + ligand icin baglari BIR KEZ tahmin eder.

    Bu adim olmadan MDAnalysis'in RDKit donusturucusu once ligandin baglarini tahmin eder; o andan
    sonra evrende 'bonds' ozelligi var sayildigi icin proteinin baglari HIC tahmin edilmez ve
    ProLIF her kalintiyi parcali gorur (FragmentedResidueError). Burada baglar ilk analiz
    karesinden, periyodik kutu dikkate alinarak tahmin edilir.
    """
    if hasattr(u.atoms, "bonds") and len(u.bonds):
        return False
    sel = prot_all | lig
    try:
        # S yaricapi 1.8 -> 2.0: varsayilanla S-S esigi 1.98 A, disulfur bagi ise ~2.05 A ve atlanir
        sel.guess_bonds(vdwradii={"S": 2.0})
    except Exception as e:
        die(f"topolojide bag bilgisi yok ve tahmin edilemedi ({e}). Bag bilgili bir PDB yaz:\n"
            "      gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect -o prot_lig.pdb   (grup: System)")
    # her kalinti kendi icinde tek parca mi?
    bad = []
    for r in prot_all.residues:
        idx = set(int(i) for i in r.atoms.indices)
        if len(idx) < 2:
            continue
        nb = collections.defaultdict(set)
        for i, j in r.atoms.intra_bonds.indices:
            nb[int(i)].add(int(j))
            nb[int(j)].add(int(i))
        start = next(iter(idx))
        seen, stack = {start}, [start]
        while stack:
            for k in nb[stack.pop()] - seen:
                seen.add(k)
                stack.append(k)
        if len(seen) != len(idx):
            bad.append(f"{r.resname}{r.resid}")
    sg = sel.select_atoms("element S")
    n_ss = sum(1 for b in sg.intra_bonds)
    info(f"Bag tahmini: {len(u.bonds)} bag, {n_ss} disulfur kopru")
    warn(f"topolojide bag bilgisi yok (CONECT satirsiz PDB); {len(u.bonds)} bag ilk analiz karesinin "
         "koordinatlarindan tahmin edildi. .tpr ya da 'gmx trjconv ... -conect' ile yazilmis PDB kullanmak daha guvenli.")
    if bad:
        die(f"bag tahmininden sonra {len(bad)} protein kalintisi hala parcali (or. {', '.join(bad[:6])}). Bu kalintilarda "
            "atomlar birbirinden kopuk: ya -s ile verilen dosyanin atom sirasi trajektoriyle uyusmuyor ya da yapi "
            "bozuk. -s dosyasini ayni trajektoriden uret:\n"
            "      gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect -o prot_lig.pdb   (grup: System)")
    return True


def pocket_selection(u, prot_all, lig, cutoff):
    prot = u.select_atoms(f"protein and byres around {cutoff} group ligand", ligand=lig)
    if len(prot) == 0:
        die("ligandin cevresinde protein atomu yok. PBC duzeltmesini check et (ligand baska bir kutu goruntusunde olabilir).")
    other = u.select_atoms("(around 5.0 group ligand) and not protein and not group ligand", ligand=lig)
    if len(other):
        cnt = collections.Counter(other.residues.resnames)
        warn("ligandin 5 A cevresinde protein sayilmayan kalintilar var ve analize GIRMIYOR: "
             + ", ".join(f"{k} x{v}" for k, v in cnt.most_common(8))
             + ". Kofaktor/iyon/su ya da standart disi adli bir amino asit olabilir.")
    return prot


def residue_label_map(u, sel, mol):
    """ProLIF kalinti etiketi -> MDAnalysis resindex (secimin atom indeksleri uzerinden)."""
    out = {}
    for rid, r in mol.residues.items():
        idx = sel.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        out[str(rid)] = int(u.atoms[idx].resindex)
    return out


MAX_DEG = {"H": 1, "C": 4, "N": 4, "O": 2, "S": 6, "P": 5, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 4, "Si": 4, "Se": 2}


def ligand_diagnosis(lig):
    """Ligandin bag grafigindeki tutarsizliklari listeler (bag mertebesi cikarimi basarisiz olunca)."""
    lines = []
    el = [str(e).strip().capitalize() for e in lig.elements]
    nm = [str(n).strip() for n in lig.names]
    pos = lig.positions
    loc = {int(ix): k for k, ix in enumerate(lig.indices)}
    nb = collections.defaultdict(set)
    if hasattr(lig, "bonds"):
        for i, j in lig.intra_bonds.indices:
            nb[loc[int(i)]].add(loc[int(j)])
            nb[loc[int(j)]].add(loc[int(i)])
    cnt = collections.Counter(el)
    lines.append("ligand elementleri: " + " ".join(f"{k}{v}" for k, v in sorted(cnt.items()))
                 + f"  ({len(lig)} atom, {sum(len(v) for v in nb.values()) // 2} bag)")
    unknown = [f"{nm[k]}={el[k]}" for k in range(len(el)) if el[k] not in MAX_DEG]
    if unknown:
        lines.append("beklenmeyen element (atom adindan yanlis tahmin edilmis olabilir): " + ", ".join(unknown[:10]))
    bad = []
    for k in range(len(el)):
        d, nh = len(nb[k]), sum(1 for x in nb[k] if el[x] == "H")
        mx = MAX_DEG.get(el[k])
        if d == 0 or (mx is not None and d > mx) or (el[k] == "C" and d < 2) or (el[k] == "O" and d == 0):
            bad.append(f"{nm[k]}({el[k]}): {d} bag ({nh} H) -> " + ", ".join(nm[x] for x in sorted(nb[k])))
    if bad:
        lines.append("bag sayisi beklenmeyen atomlar:")
        lines += ["    " + b for b in bad[:15]]
    # bagli sayilmamis ama cok yakin atom ciftleri (kacirilmis bag adayi)
    near = []
    for a in range(len(el)):
        for b in range(a + 1, len(el)):
            if b in nb[a]:
                continue
            dd = float(np.linalg.norm(pos[a] - pos[b]))
            lim = 1.35 if "H" in (el[a], el[b]) else 2.1
            if dd < lim:
                near.append(f"{nm[a]}({el[a]})-{nm[b]}({el[b]}) {dd:.2f} A")
    if near:
        lines.append("bag tanimlanmamis ama cok yakin atomlar (kacirilmis bag?): " + "; ".join(near[:10]))
    return lines


def chemistry_check(u, lig, prot, tab):
    """RDKit'in topolojiden cikardigi bag mertebesi/yuk dogru mu? Parsiyel yuk toplamiyla karsilastir."""
    frag_err = getattr(getattr(plf, "exceptions", None), "FragmentedResidueError", None) or ()
    try:
        lm = plf.Molecule.from_mda(lig)
    except Exception as e:
        diag = ligand_diagnosis(lig)
        die("ligand RDKit molekulune cevrilemedi (bag mertebesi/yuk cikarimi basarisiz: "
            f"{type(e).__name__}: {e}).\n      Bu genelde ligandin bag grafiginin eksik ya da yanlis oldugunu gosterir "
            "(kacirilmis bag, yanlis element, eksik hidrojen).\n      TESHIS:\n        " + "\n        ".join(diag)
            + "\n      COZUM: bag bilgisini topolojiden al:  gmx trjconv -s prot_lig.tpr -f fit.xtc -dump 0 -conect "
            "-o prot_lig.pdb  (grup: System)")
    try:
        pm = plf.Molecule.from_mda(prot)
    except frag_err as e:
        die("ProLIF bazi kalintilari parcali goruyor (FragmentedResidueError): bag bilgisi eksik ya da trajektoride "
            "kalintilar PBC yuzunden kirik.\n      -s olarak .tpr ya da 'gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect "
            f"-o prot_lig.pdb' ile yazilmis PDB ver.\n      ProLIF mesaji: {str(e)[:300]}")
    if len(pm.residues) != prot.residues.n_residues:
        die(f"ProLIF {prot.residues.n_residues} kalinti yerine {len(pm.residues)} kalinti goruyor: ayni ad+numara+zincire "
            "sahip kalintilar birlesmis. Topolojide zincir bilgisi olmali (.tpr kullan).")
    label2res = residue_label_map(u, prot, pm)

    diag = ligand_diagnosis(lig)
    if len(diag) > 1:
        warn("ligandin bag grafiginde tutarsizlik var; RDKit'in cikardigi yapi (asagidaki SMILES) yanlis olabilir:\n    "
             + "\n    ".join(diag[1:]))
    n_q = sum(1 for at in lm.GetAtoms() if at.GetFormalCharge())
    if n_q > 4:
        warn(f"ligandda {n_q} atom yuklu cikti; bag/element bilgisi bozuk olabilir. SMILES'i check et.")
    smiles = Chem.MolToSmiles(Chem.RemoveHs(lm))
    lig_formal = sum(at.GetFormalCharge() for at in lm.GetAtoms())
    n_arom = sum(1 for ring in lm.GetRingInfo().AtomRings() if all(lm.GetAtomWithIdx(i).GetIsAromatic() for i in ring))
    chem = {"lm": lm, "pm": pm}
    info(f"Ligand (ProLIF/RDKit'in gordugu): {smiles}")
    info(f"  net formal yuk {lig_formal:+d}, aromatik halka {n_arom}, agir atom {lm.GetNumHeavyAtoms()}")
    info("  -> Bu SMILES ligandinin beklenen yapisiyla ayni mi? Aromatik halkalar ve yukler dogru mu? Degilse "
         "pi-istifleme/iyonik sonuclar guvenilmez.")
    if hasattr(u.atoms, "charges"):
        q = float(lig.charges.sum())
        info(f"  topolojideki parsiyel yuk toplami {q:+.3f}")
        if abs(q - round(q)) > 0.05:
            warn(f"ligandin parsiyel yuk toplami tam sayi degil ({q:+.3f}); topolojide sorun olabilir.")
        elif round(q) != lig_formal:
            warn(f"ligandin net yuku uyusmuyor: topolojide {round(q):+d}, RDKit cikarimi {lig_formal:+d}. "
                 "Bag mertebeleri/yukler yanlis cikarilmis; iyonik ve H-bagi sonuclarina guvenme.")
        # cebin ic kismindaki kalintilar (secim sinirinda kesilen omurga yapay yuk uretir, onlar haric)
        near = u.select_atoms("protein and byres around 8.0 group ligand", ligand=lig).residues
        formal = collections.Counter()
        for at in pm.GetAtoms():
            if at.GetFormalCharge():
                formal[int(u.atoms[prot.indices[at.GetIntProp("_MDAnalysis_index")]].resindex)] += at.GetFormalCharge()
        bad = []
        for r in near:
            qq = float(r.atoms.charges.sum())
            if abs(qq - round(qq)) < 0.05 and round(qq) != formal.get(r.resindex, 0):
                bad.append(f"{tab.loc[r.resindex, 'label']} (topoloji {round(qq):+d}, cikarim {formal.get(r.resindex, 0):+d})")
        if bad:
            warn("ligandin 8 A cevresinde yuk cikarimi topolojiyle uyusmayan kalintilar: " + ", ".join(bad[:10])
                 + ". Bu kalintilarin iyonik/H-bagi sonuclari hatali olabilir.")
    else:
        warn("topolojide parsiyel yuk yok (PDB); yuk/bag mertebesi cikarimi dogrulanamadi. .tpr kullanirsan dogrulanir.")
    return label2res, chem


# --------------------------------------------------------------------------------------
# Kareler ve geometri kontrolu
# --------------------------------------------------------------------------------------
def frame_indices(u, begin_ns, end_ns, step):
    n = len(u.trajectory)
    t0 = u.trajectory[0].time
    dt = u.trajectory.dt if n > 1 else 1.0
    if dt <= 0:
        die("trajektoride zaman adimi sifir ya da negatif.")
    start = max(0, int(np.ceil((begin_ns * 1000.0 - t0) / dt - 1e-6)))
    stop = n if end_ns is None else min(n, int(np.floor((end_ns * 1000.0 - t0) / dt + 1e-6)) + 1)
    if start >= stop:
        die(f"secilen zaman araliginda kare yok (trajektori {t0/1000:.2f}-{(t0 + (n - 1) * dt)/1000:.2f} ns, {n} kare).")
    # acik indeks listesi: ProLIF paralel modda u.trajectory[0:n:1] dilimini bos donduruyor
    return list(range(start, stop, step))


def geometry_qc(u, idx, lig, prot, prot_all, begin_ns, end_ns):
    """Analiz edilen her karede: gercek zaman, kirik molekul, ligand-protein temasi."""
    lig_heavy = lig.select_atoms("not element H")
    prot_heavy = prot_all.select_atoms("not element H")
    in_pocket = np.isin(prot_heavy.indices, prot.indices)
    has_bonds = hasattr(u.atoms, "bonds")
    lig_b = lig.intra_bonds if has_bonds else None
    prot_b = prot.intra_bonds if has_bonds else None
    times, broken_l, broken_p, nocontact, outside = [], [], [], [], []
    for i in idx:
        ts = u.trajectory[i]
        times.append(ts.time)
        if has_bonds:
            if len(lig_b) and lig_b.values().max() > 2.5:
                broken_l.append(ts.time)
            if len(prot_b) and prot_b.values().max() > 2.5:
                broken_p.append(ts.time)
        d = distance_array(lig_heavy.positions, prot_heavy.positions)
        j = np.unravel_index(np.argmin(d), d.shape)
        if d[j] > 5.0:
            nocontact.append(ts.time)
        elif not in_pocket[j[1]]:
            outside.append(ts.time)
    times = np.array(times) / 1000.0
    n = len(idx)

    def ex(lst):
        return ", ".join(f"{t/1000:.1f}" for t in lst[:5]) + (" ..." if len(lst) > 5 else "") + " ns"
    if np.any(np.diff(times) <= 0):
        warn("kare zamanlari artan sirada degil (birlestirilmis trajektoride tekrar eden kareler olabilir). "
             "gmx trjcat ile -settime kullanarak duzelt; ilk/ikinci yari karsilastirmasi yanlis olur.")
    elif len(times) > 2 and not np.allclose(np.diff(times), np.diff(times)[0], rtol=1e-3, atol=1e-6):
        warn("kareler arasi zaman araligi sabit degil; doluluk yuzdeleri kare sayisina gore, sureye gore degil.")
    if times[0] < begin_ns - 1e-6 or (end_ns is not None and times[-1] > end_ns + 1e-6):
        warn(f"secilen kareler istenen zaman araliginin disina tasiyor ({times[0]:.2f}-{times[-1]:.2f} ns).")
    if broken_l:
        warn(f"{len(broken_l)}/{n} karede ligand PBC yuzunden parcalanmis (bag > 2.5 A): {ex(broken_l)}. "
             "Bu karelerde etkilesimler yanlis hesaplanir; trajektoriyi -pbc mol/whole ile yeniden duzelt.")
    if broken_p:
        warn(f"{len(broken_p)}/{n} karede cep kalintilari PBC yuzunden parcalanmis: {ex(broken_p)}. "
             "Trajektoriyi -pbc mol/whole ile yeniden duzelt.")
    if nocontact:
        warn(f"{len(nocontact)}/{n} karede ligandin proteine en yakin agir atomu 5 A'dan uzak: {ex(nocontact)}. "
             "Ya ligand ayrildi ya da baska bir kutu goruntusunde (PBC). Bu kareler doluluklari dusurur; "
             "trajektoriyi goruntuleyip hangisi oldugunu dogrula.")
    if outside:
        warn(f"{len(outside)}/{n} karede ligand, baslangictaki {len(prot.residues)} kalintilik cep seciminin disindaki "
             f"kalintilara degiyor: {ex(outside)}. Bu temaslar hesaba girmedi; --cutoff degerini buyut.")
    if n < 100:
        warn(f"yalnizca {n} kare analiz ediliyor; yuzdeler kaba olur. --step degerini kucult.")
    return times, {"kirik_ligand": len(broken_l), "kirik_protein": len(broken_p),
                   "temassiz": len(nocontact), "cep_disi": len(outside)}


# --------------------------------------------------------------------------------------
# Docked poz: MD topolojisine yerlestirme
# --------------------------------------------------------------------------------------
def kabsch(P, Q):
    """P'yi Q'ya tasiyan donme: x' = (x - Pc) @ R.T + Qc"""
    Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0])
    return Vt.T @ D @ U.T, Pc, Qc


def kabsch_batch(P, Q):
    """K kare icin birden: P (K,n,3) -> Q (n,3). x' = R @ (x - Pc) + Qc"""
    Pc, Qc = P.mean(axis=1), Q.mean(axis=0)
    H = np.einsum("kni,nj->kij", P - Pc[:, None, :], Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    V, Ut = np.transpose(Vt, (0, 2, 1)), np.transpose(U, (0, 2, 1))
    D = np.tile(np.eye(3), (len(P), 1, 1))
    D[:, 2, 2] = np.where(np.linalg.det(V @ Ut) < 0, -1.0, 1.0)
    return V @ D @ Ut, Pc, Qc


def reference_stack(u, idx, k=25):
    """Hidrojen geometrisi icin analiz araligina yayilmis en cok k kare; ilki ilk analiz karesidir."""
    pick = sorted(set(np.linspace(0, len(idx) - 1, min(k, len(idx))).round().astype(int)))
    st = np.empty((len(pick), len(u.atoms), 3), dtype=np.float32)
    for j, i in enumerate(pick):
        st[j] = u.trajectory[idx[i]].positions
    u.trajectory[idx[0]]
    return st


def load_docked(path):
    try:
        d = mda.Universe(path)
    except Exception as e:
        die(f"--docked dosyasi okunamadi: {e}")
    if len(d.trajectory) > 1:
        warn(f"--docked dosyasinda {len(d.trajectory)} model var; yalnizca ilki kullanildi. "
             "PLIP'e verdigin poz baska bir modelse onu ayri bir dosyaya yaz.")
    return d


def docked_elements(d):
    ok = hasattr(d.atoms, "elements") and all(str(e).strip() for e in d.atoms.elements)
    if not ok:
        warn("--docked dosyasinda element sutunu bos; elementler atom adlarindan tahmin edildi "
             "(or. 'CL1' klor, 'CA' kalsiyum sayilabilir). Ligand eslemesi basarisiz olursa element sutununu doldur.")
        d.guess_TopologyAttrs(to_guess=["elements"], force_guess=["elements"])
    return np.array([str(e).strip().capitalize() for e in d.atoms.elements], dtype=object)


def docked_selection(d, a, lig_names, d_el):
    dprot = d.select_atoms("protein")
    if len(dprot) == 0:
        die("--docked dosyasinda protein bulunamadi. Bu dosya protein + ligand iceren kompleks olmali.")
    if a.docked_ligand_sel:
        dlig = d.select_atoms(a.docked_ligand_sel)
        if len(dlig) == 0:
            die(f"--docked-ligand-sel '{a.docked_ligand_sel}' secimi bos.")
    else:
        dlig = d.select_atoms("not protein and resname " + " ".join(sorted(lig_names)))
        if len(dlig) == 0:
            cands = [r for r in d.select_atoms("not protein").residues
                     if r.resname.strip().upper() not in SOLVENT_ION and np.sum(d_el[r.atoms.indices] != "H") >= 5]
            if len(cands) == 1:
                dlig = cands[0].atoms
                info(f"Docked dosyada ligand: {cands[0].resname} {cands[0].resid} (adi MD'dekinden farkli, tek aday)")
            else:
                die("--docked dosyasinda ligand bulunamadi ya da birden fazla aday var: "
                    + (", ".join(f"{r.resname} {r.resid}" for r in cands) or "aday yok")
                    + ". --docked-ligand-sel ile sec (or. --docked-ligand-sel 'resname UNL').")
    if len(dlig & dprot):
        die("docked ligand secimi protein atomlari iceriyor.")
    if dlig.residues.n_residues > 1:
        die("docked ligand secimi birden fazla kalinti iceriyor: "
            + ", ".join(f"{r.resname} {r.resid}" for r in dlig.residues[:6])
            + ". --docked-ligand-sel ile tek bir ligandi sec.")
    return dprot, dlig


def neighbor_lists(u, sel):
    if not hasattr(u.atoms, "bonds"):
        try:
            sel.guess_bonds()
        except Exception as e:
            die(f"topolojide bag bilgisi yok ve tahmin edilemedi ({e}). Esleme modu icin .tpr kullan.")
    nbr = collections.defaultdict(list)
    for i, j in sel.intra_bonds.indices:
        nbr[int(i)].append(int(j))
        nbr[int(j)].append(int(i))
    return nbr


def align_residues(md_res, dk_res):
    """Numaralardan bagimsiz kalinti eslemesi: iki dizinin (kalinti adlari) hizalanmasi."""
    a = [norm_res(r.resname) for r in md_res]
    b = [norm_res(r.resname) for r in dk_res]
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    pairs = []
    for blk in sm.get_matching_blocks():
        if blk.size >= min(3, len(a), len(b)):   # tek tuk tesadufi eslesmeleri alma
            pairs += [(blk.a + k, blk.b + k) for k in range(blk.size)]
    return pairs


def map_ligand(lig, lm, dlig, d_el, dpos, dk_children, ref_sup):
    """MD ligand agir atomu -> docked atom. Atom adlarina degil bag grafigine dayanir."""
    md_local = [at.GetIdx() for at in lm.GetAtoms() if at.GetAtomicNum() > 1]
    md_global = [int(lig.indices[lm.GetAtomWithIdx(i).GetIntProp("_MDAnalysis_index")]) for i in md_local]
    pos = {i: k for k, i in enumerate(md_local)}
    md_nh = [sum(1 for nb in lm.GetAtomWithIdx(i).GetNeighbors() if nb.GetAtomicNum() == 1) for i in md_local]
    q = Chem.RWMol()
    for i in md_local:
        q.AddAtom(Chem.Atom(lm.GetAtomWithIdx(i).GetAtomicNum()))
    for b in lm.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in pos and j in pos:
            q.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)

    dk_heavy = [int(i) for i in dlig.indices if d_el[i] != "H"]
    f_md = collections.Counter(a.GetSymbol() for a in q.GetAtoms())
    f_dk = collections.Counter(d_el[i] for i in dk_heavy)
    if f_md != f_dk:
        def fmt(c):
            return " ".join(f"{k}{v}" for k, v in sorted(c.items()))
        die(f"docked ligand MD'deki ligandla ayni molekul degil (agir atomlar: MD {fmt(f_md)}; docked {fmt(f_dk)}). "
            "Element sutunu bos/yanlis olabilir ya da --docked-ligand-sel baska bir molekulu seciyor.")
    t = Chem.RWMol()
    try:
        for i in dk_heavy:
            t.AddAtom(Chem.Atom(str(d_el[i])))
    except Exception as e:
        die(f"docked ligandda taninmayan element ({e}).")
    conf = Chem.Conformer(len(dk_heavy))
    for k, i in enumerate(dk_heavy):
        conf.SetAtomPosition(k, [float(x) for x in dpos[i]])
    t.AddConformer(conf)
    rdDetermineBonds.DetermineConnectivity(t)
    for m in (q, t):
        m.UpdatePropertyCache(strict=False)
    matches = t.GetSubstructMatches(q.GetMol(), uniquify=False, maxMatches=5000) \
        if t.GetNumBonds() == q.GetNumBonds() else ()
    if not matches:
        die(f"docked ligandin bag grafigi MD ligandiyla eslesmiyor (MD'de {q.GetNumBonds()} agir atom bagi, docked "
            f"koordinatlarindan {t.GetNumBonds()} bag cikti). Docked ligand farkli bir molekul/tautomer olabilir "
            "ya da koordinatlari bozuk.")
    has_h = any(dk_children.get(i) for i in dk_heavy)
    polar = [k for k, i in enumerate(md_local) if lm.GetAtomWithIdx(i).GetSymbol() in ("N", "O", "S")]
    ref = ref_sup(md_global)
    best, best_key = None, None
    for m in matches:
        hm = sum(abs(md_nh[k] - len(dk_children.get(dk_heavy[m[k]], ()))) for k in polar) if has_h else 0
        rms = float(np.sqrt(np.mean(np.sum((ref - dpos[[dk_heavy[x] for x in m]]) ** 2, axis=1))))
        key = (hm, rms)
        if best_key is None or key < best_key:
            best, best_key = m, key
    if has_h and best_key[0]:
        warn(f"docked dosyadaki ligand hidrojenleri MD'deki protonasyonla {best_key[0]} polar atomda uyusmuyor "
             "(farkli tautomer/protonasyon). Bu atomlarda docked hidrojenleri yerine MD'nin protonasyonu kullanildi.")
    return {md_global[k]: dk_heavy[best[k]] for k in range(len(md_local))}, len(matches)


def map_docked(u, d, a, prot_all, lig, tab, chem, ref_xyz, stack, xyz, el, out):
    """Esleme modu: docked agir atom koordinatlarini MD topolojisine tasir, eksik hidrojenleri kurar."""
    is_h = el == "H"
    d_el = docked_elements(d)
    d_h = d_el == "H"
    dpos = d.atoms.positions.astype(float)
    lig_names = {str(x).strip().upper() for x in lig.residues.resnames}
    dprot, dlig = docked_selection(d, a, lig_names, d_el)
    sel = prot_all | lig
    nbr = neighbor_lists(u, sel)
    names_md = np.array([str(x) for x in u.atoms.names], dtype=object)
    names_dk = np.array([str(x) for x in d.atoms.names], dtype=object)

    # 1) protein kalintilari ve agir atomlari
    md_res, dk_res = list(prot_all.residues), list(dprot.residues)
    pairs = align_residues(md_res, dk_res)
    if len(pairs) < 0.5 * min(len(md_res), len(dk_res)):
        die(f"docked dosyadaki protein MD'deki proteinle hizalanamadi ({len(md_res)} / {len(dk_res)} kalintidan yalnizca "
            f"{len(pairs)} tanesi eslesti). Ayni protein mi? Zincir sirasi ayni mi?")
    heavy = {}
    missing = collections.defaultdict(list)
    for i, j in pairs:
        mr, dr = md_res[i], dk_res[j]
        rn = norm_res(mr.resname)
        byname = {}
        for k in dr.atoms.indices:
            if not d_h[k]:
                byname.setdefault(canon_atom(rn, names_dk[k]), int(k))
        for k in mr.atoms.indices:
            if is_h[k]:
                continue
            m = byname.get(canon_atom(rn, names_md[k]))
            if m is None:
                missing[int(mr.resindex)].append(names_md[k])
            else:
                heavy[int(k)] = m
        out["resmap"][(int(dr.resid), res_chain(dr))] = int(mr.resindex)
    n_res_unmatched = len(md_res) - len(pairs)

    # 2) MD referans karesini docked cerceveye oturt (yalnizca ligand eslemesindeki esitlikleri bozmak ve RMSD icin)
    dlig_heavy = [int(i) for i in dlig.indices if not d_h[i]]
    cen = dpos[dlig_heavy].mean(axis=0)
    ca = [(k, m) for k, m in heavy.items() if names_md[k].strip() == "CA"]
    near = [(k, m) for k, m in ca if np.linalg.norm(dpos[m] - cen) <= 15.0]
    use = near if len(near) >= 4 else ca
    if len(use) < 3:
        die("docked ve MD yapilarini ust uste oturtmak icin yeterli CA atomu eslesmedi.")
    R, Pc, Qc = kabsch(ref_xyz[[k for k, _ in use]], dpos[[m for _, m in use]])

    def ref_sup(idx):
        return (ref_xyz[idx] - Pc) @ R.T + Qc

    # 3) docked dosyadaki hidrojenlerin bagli oldugu agir atomlar
    both = (dprot | dlig).indices
    h_idx, hv_idx = both[d_h[both]], both[~d_h[both]]
    children = collections.defaultdict(list)
    if len(h_idx):
        pr, dist = capped_distance(dpos[h_idx], dpos[hv_idx], 1.4, return_distances=True)
        nearest = {}
        for (i, j), dd in zip(pr, dist):
            if i not in nearest or dd < nearest[i][1]:
                nearest[i] = (j, dd)
        for i, (j, _) in nearest.items():
            children[int(hv_idx[j])].append(int(h_idx[i]))

    # 4) ligand agir atomlari
    lig_map, n_sym = map_ligand(lig, chem["lm"], dlig, d_el, dpos, children, ref_sup)
    heavy.update(lig_map)
    for k, m in heavy.items():
        xyz[k] = dpos[m]

    # 5) eslemeyi bag uzunluklariyla dogrula
    bad_res = set()
    lig_set = set(int(i) for i in lig.indices)
    for k in list(heavy):
        for nb in nbr[k]:
            if nb > k and nb in heavy:
                if abs(np.linalg.norm(xyz[k] - xyz[nb]) - np.linalg.norm(ref_xyz[k] - ref_xyz[nb])) > 0.5:
                    if k in lig_set or nb in lig_set:
                        die(f"ligand eslemesi tutarsiz: {names_md[k]}-{names_md[nb]} bagi docked koordinatlarda "
                            f"{np.linalg.norm(xyz[k] - xyz[nb]):.2f} A. Docked ligandin geometrisi bozuk olabilir.")
                    bad_res.update((int(u.atoms[k].resindex), int(u.atoms[nb].resindex)))
    if bad_res:
        warn(f"{len(bad_res)} protein kalintisinda docked bag uzunluklari MD'dekinden > 0.5 A farkli (zincir kopuklugu, "
             "eksik kalinti komsulugu ya da yanlis esleme): "
             + ", ".join(tab.loc[r, "label"] for r in sorted(bad_res)[:10]) + ". Bu kalintilar docked pozda degerlendirilmedi.")
        for r in bad_res:
            xyz[u.residues[r].atoms.indices] = np.nan

    # 6) hidrojenler: dosyada ayni sayida varsa oradan, yoksa MD'deki yerel geometriden.
    #    Donemeyen hidrojenler (amid N-H, halka C-H/N-H, CH2 ...) referans karelerin ORTALAMASINDAN kurulur:
    #    tek bir karedeki isil sapma tasinmaz ve sonuc secilen ilk kareye bagli kalmaz.
    n_file = n_built = n_badfit = 0
    rot_groups = []
    for A in sel.indices:
        A = int(A)
        if is_h[A] or not np.isfinite(xyz[A, 0]):
            continue
        hs = [x for x in nbr[A] if is_h[x]]
        if not hs:
            continue
        dk_hs = children.get(heavy[A], [])
        if len(dk_hs) == len(hs):
            xyz[hs] = dpos[dk_hs]
            n_file += len(hs)
            continue
        hv = [x for x in nbr[A] if not is_h[x] and np.isfinite(xyz[x, 0])]
        anchors = [A] + hv
        if len(anchors) < 3:
            for p in list(anchors[1:]):
                anchors += [x for x in nbr[p] if not is_h[x] and x not in anchors and np.isfinite(xyz[x, 0])]
        Pk, Q = stack[:, anchors, :].astype(float), xyz[anchors]
        Hk = stack[:, hs, :].astype(float)
        if len(anchors) == 1:
            new = Hk - Pk[:, :1, :] + Q[0]
            good = np.ones(len(stack), dtype=bool)
        else:
            Rk, Pb, Qb = kabsch_batch(Pk, Q)          # (ref_sup'un kullandigi R/Pc/Qc ile karismasin)
            fit = np.einsum("kij,knj->kni", Rk, Pk - Pb[:, None, :]) + Qb
            good = np.sqrt(np.mean(np.sum((fit - Q) ** 2, axis=-1), axis=-1)) <= 0.3
            new = np.einsum("kij,knj->kni", Rk, Hk - Pb[:, None, :]) + Qb + (Q[0] - fit[:, 0])[:, None, :]
        if not good.any():
            n_badfit += 1
            good[0] = True
        v = (new - xyz[A])[good]                      # (kare, nH, 3): A'dan hidrojenlere vektorler
        blen = np.linalg.norm(v, axis=-1).mean(axis=0)
        planar_nh2 = False
        if el[A] == "N" and len(hv) == 1 and len(hs) == 2:
            a0, h1, h2 = (stack[:, x, :].astype(float) - stack[:, A, :] for x in (hv[0], hs[0], hs[1]))

            def ang(x, y):
                c = np.sum(x * y, axis=-1) / (np.linalg.norm(x, axis=-1) * np.linalg.norm(y, axis=-1))
                return np.degrees(np.arccos(np.clip(c, -1, 1)))
            planar_nh2 = float(np.mean(ang(a0, h1) + ang(a0, h2) + ang(h1, h2))) >= 345.0
            if planar_nh2:                                # 180 derece donmus kareleri ilk kareyle ayni siraya getir
                swap = (np.linalg.norm(v - v[0], axis=-1).sum(axis=-1)
                        > np.linalg.norm(v[:, ::-1] - v[0], axis=-1).sum(axis=-1))
                v[swap] = v[swap][:, ::-1]
        if len(hv) >= 2 or planar_nh2:
            vm = v.mean(axis=0)
            nrm = np.linalg.norm(vm, axis=-1)
            vm = v[0] if np.any(nrm < 0.5) else vm / nrm[:, None] * blen[:, None]
        else:
            vm = v[0]
            if len(hv) == 1 and ((el[A] in ("O", "S") and len(hs) == 1) or (el[A] == "N" and len(hs) in (2, 3))):
                rot_groups.append((A, hv[0], hs))        # serbest donen polar hidrojenler: -OH, -SH, -NH3+, sp3 -NH2
        xyz[hs] = xyz[A] + vm
        n_built += len(hs)
    if n_badfit:
        warn(f"{n_badfit} atomda docked yerel geometri MD'dekinden belirgin farkli (hicbir referans karede uyum < 0.3 A "
             "degil); bu atomlarin kurulan hidrojenleri yaklasik. Trajektoride kirik molekul (PBC) olmadigindan emin ol.")

    info(f"Docked poz: ESLEME modu ({a.docked})")
    info(f"  protein: {len(pairs)}/{len(md_res)} MD kalintisi dizi hizalamasiyla eslesti"
         + (f"; {n_res_unmatched} MD kalintisi docked dosyada yok ya da farkli" if n_res_unmatched else ""))
    if missing:
        ex = [f"{tab.loc[r, 'label']} ({','.join(v)})" for r, v in list(missing.items())[:6]]
        info(f"  {len(missing)} kalintida docked dosyada bulunmayan agir atom var: " + "; ".join(ex)
             + (" ..." if len(missing) > 6 else ""))
    info(f"  ligand: {len(lig_map)} agir atom bag grafigiyle eslesti"
         + (f" ({n_sym} esdeger esleme arasindan secildi)" if n_sym > 1 else ""))
    info(f"  hidrojenler: {n_file} tanesi docked dosyadan, {n_built} tanesi MD'deki yerel geometriden kuruldu "
         f"({len(stack)} referans kare)")
    out["mode"] = "esleme"
    out["rot_groups"] = rot_groups
    out["n_built"] = n_built
    lig_heavy = [k for k in lig_map]
    out["lig_rmsd"] = float(np.sqrt(np.mean(np.sum((ref_sup(lig_heavy) - xyz[lig_heavy]) ** 2, axis=1))))
    return out


def best_rotamer(xyz, A, P, hs, b):
    """A'ya bagli hidrojenleri P-A ekseni etrafinda cevirip b akseptorune en iyi A-H...b acisini veren konumu bulur."""
    axis = xyz[A] - xyz[P]
    axis /= np.linalg.norm(axis)
    v0 = xyz[hs] - xyz[A]
    best_score, best_pos = -1.0, xyz[hs].copy()
    for th in range(0, 360, 10):
        c, s = np.cos(np.deg2rad(th)), np.sin(np.deg2rad(th))
        H = xyz[A] + v0 * c + np.cross(axis, v0) * s + np.outer(v0 @ axis, axis) * (1 - c)
        ha, hb = xyz[A] - H, b - H
        cosang = np.sum(ha * hb, axis=1) / (np.linalg.norm(ha, axis=1) * np.linalg.norm(hb, axis=1))
        score = float(np.degrees(np.arccos(np.clip(cosang, -1, 1))).max())
        if score > best_score + 1e-6:
            best_score, best_pos = score, H
    return best_pos


def prepare_docked(u, a, prot_all, lig, tab, chem, crit_list, idx):
    """Docked pozu MD topolojisine yerlestirir ve ProLIF parmak izini hesaplar."""
    d = load_docked(a.docked)
    ref_xyz = u.atoms.positions.astype(float).copy()       # ilk analiz karesi
    xyz = np.full((len(u.atoms), 3), np.nan)
    el = np.array([str(e).strip().capitalize() for e in u.atoms.elements], dtype=object)
    is_h = el == "H"
    sel = prot_all | lig
    out = {"resmap": {}, "rot_groups": [], "n_built": 0, "lig_rmsd": None, "n_scanned": 0, "path": a.docked}

    # birebir mod yalnizca atom adlari TAMAMEN ayniysa ve ligand bag uzunluklari tutuyorsa (yoksa esleme)
    ag = None
    for cand in (u.atoms, sel):
        if len(cand) == d.atoms.n_atoms and np.array_equal(np.char.strip(d.atoms.names.astype(str)),
                                                           np.char.strip(cand.names.astype(str))):
            trial = np.full((len(u.atoms), 3), np.nan)
            trial[cand.indices] = d.atoms.positions
            ok = True
            if hasattr(u.atoms, "bonds") and len(lig.intra_bonds):
                bi = lig.intra_bonds.indices
                dd = np.linalg.norm(trial[bi[:, 0]] - trial[bi[:, 1]], axis=1)
                dr = np.linalg.norm(ref_xyz[bi[:, 0]] - ref_xyz[bi[:, 1]], axis=1)
                ok = bool(np.all(np.abs(dd - dr) <= 0.5))
            if ok:
                ag, xyz = cand, trial
                break
    if ag is not None:
        out["mode"] = "birebir"
        if d.residues.n_residues == ag.residues.n_residues:
            for dr, mr in zip(d.residues, ag.residues):
                if tab.loc[mr.resindex, "protein"]:
                    out["resmap"][(int(dr.resid), res_chain(dr))] = int(mr.resindex)
        info(f"Docked poz: BIREBIR modu ({a.docked}): atomlar MD "
             + ("sistemiyle" if ag is u.atoms else "protein+ligand secimiyle")
             + " ayni; koordinatlar ve hidrojenler dosyadan oldugu gibi alindi")
    else:
        map_docked(u, d, a, prot_all, lig, tab, chem, ref_xyz, reference_stack(u, idx), xyz, el, out)

    if not np.all(np.isfinite(xyz[lig.indices])):
        die("ligandin bazi atomlarina docked koordinat atanamadi.")

    # docked pozda degerlendirilebilen cep: tum atomlari yerlesmis ve liganda --cutoff icindeki kalintilar
    p_idx = prot_all.indices
    finite = np.isfinite(xyz[p_idx]).all(axis=1)
    resix = prot_all.resindices
    lig_heavy = lig.indices[~is_h[lig.indices]]
    dmin = np.full(len(p_idx), np.inf)
    dmin[finite] = distance_array(xyz[p_idx][finite], xyz[lig_heavy]).min(axis=1)
    per = pd.DataFrame({"res": resix, "ok": finite, "d": dmin}).groupby("res").agg(ok=("ok", "all"), d=("d", "min"))
    eval_res = set(per.index[per["ok"] & (per["d"] <= a.cutoff)])
    known_far = set(per.index[per["ok"] & (per["d"] > a.cutoff)])
    partial_near = sorted(per.index[~per["ok"] & (per["d"] <= 8.0)])
    out["known_res"] = eval_res | known_far
    if not eval_res:
        die("docked pozda ligandin cevresinde degerlendirilebilen protein kalintisi yok.")
    if float(per["d"].min()) > 5.0:
        warn(f"docked pozda ligandin proteine en yakin agir atomu {float(per['d'].min()):.1f} A uzakta; "
             "dosyadaki ligand bu proteinin cebinde degil gibi gorunuyor.")
    if partial_near:
        warn(f"docked pozda ligandin 8 A cevresindeki {len(partial_near)} kalinti eksik atomlar yuzunden "
             "DEGERLENDIRILEMEDI: " + ", ".join(tab.loc[r, "label"] for r in partial_near[:12])
             + ". Bu kalintilarin docked sutunu 'bilinmiyor' yazilir. Docking alicisinda bu kalintilar eksikse "
             "PLIP de onlari eksik gormustur.")
    if out["mode"] == "esleme":
        near_ok = per.index[per["ok"] & (per["d"] <= 8.0)]
        info(f"  ligandin 8 A cevresinde {len(near_ok)} kalinti eksiksiz eslesti, {len(partial_near)} kalinti eslesemedi")
        info(f"  docked poz ile MD'nin ilk analiz karesi arasinda ligand agir atom RMSD: {out['lig_rmsd']:.2f} A "
             "(cep CA atomlari ustune oturtularak)")

    usable = np.zeros(len(u.atoms), dtype=bool)
    usable[lig.indices] = True
    usable[p_idx[np.isin(resix, list(eval_res))]] = True
    prot_d = u.atoms[p_idx[np.isin(resix, list(eval_res))]]
    lig_set = set(int(i) for i in lig.indices)

    def place(x):
        u.atoms.positions = np.where(np.isfinite(x), x, ref_xyz).astype(np.float32)

    place(xyz)
    pm_d = plf.Molecule.from_mda(prot_d)
    if len(pm_d.residues) != prot_d.residues.n_residues:
        die("docked cep seciminde ayni etiketli kalintilar birlesti; topolojide zincir bilgisi olmali.")
    lab_d = residue_label_map(u, prot_d, pm_d)

    # Yonu dosyada tanimli olmayan (yeniden kurulan) serbest donen polar hidrojenler: her yakin akseptor icin
    # o akseptore en uygun rotamer ayrica denenir; herhangi birinde gorulen etkilesim 'docked'da var' sayilir.
    variants, scanned = [], []
    if out["rot_groups"] and not a.oh_fixed:
        lm = chem["lm"]
        acc_lig = np.array([int(lig.indices[lm.GetAtomWithIdx(m[0]).GetIntProp("_MDAnalysis_index")])
                            for m in lm.GetSubstructMatches(_I.HBAcceptor().lig_pattern)], dtype=int)
        acc_prot = np.array([int(prot_d.indices[pm_d.GetAtomWithIdx(m[0]).GetIntProp("_MDAnalysis_index")])
                             for m in pm_d.GetSubstructMatches(_I.HBDonor().prot_pattern)], dtype=int)
        opts = []
        for A, P, hs in out["rot_groups"]:
            partners = acc_prot if A in lig_set else acc_lig
            if not usable[A] or not len(partners):
                continue
            dist = np.linalg.norm(xyz[partners] - xyz[A], axis=1)
            near = partners[dist <= 4.1][np.argsort(dist[dist <= 4.1])]
            if len(near):
                opts.append((A, hs, [best_rotamer(xyz, A, P, hs, xyz[b]) for b in near]))
        for k in range(max((len(o[2]) for o in opts), default=0)):
            x = xyz.copy()
            for A, hs, pos in opts:
                x[hs] = pos[min(k, len(pos) - 1)]
            variants.append(x)
        scanned = [A for A, _, _ in opts]
        out["n_scanned"] = len(scanned)
        if scanned:
            names = [f"{'ligand' if A in lig_set else tab.loc[u.atoms[A].resindex, 'label']} {u.atoms[A].name}" for A in scanned]
            info(f"  rotamer taramasi: liganda/proteine 4.1 A icinde akseptoru olan {len(scanned)} -OH/-SH/-NH3+/-NH2 grubu "
                 f"icin hidrojen yonleri denendi ({len(variants)} ek durum): {', '.join(names[:12])}"
                 + (" ..." if len(names) > 12 else ""))

    fp = plf.Fingerprint(crit_list, vicinity_cutoff=7.0)
    seen = {}

    def evaluate(x, base):
        place(x)
        lmol, pmol = plf.Molecule.from_mda(lig), plf.Molecule.from_mda(prot_d)
        for (_, pres), inter in fp.generate(lmol, pmol, metadata=True).items():
            ri = lab_d[str(pres)]
            for kind, metas in inter.items():
                crit = "plip" if kind.endswith("PLIP") else "prolif"
                key = (ri, kind[:-4] if crit == "plip" else kind, crit)
                e = seen.setdefault(key, {"base": False, "pairs": set()})
                e["base"] |= base
                if key[1] in ("HBDonor", "HBAcceptor"):
                    for m in metas:
                        li = [i for i in m["parent_indices"]["ligand"] if lmol.GetAtomWithIdx(i).GetAtomicNum() > 1]
                        pi = [i for i in m["parent_indices"]["protein"] if pmol.GetAtomWithIdx(i).GetAtomicNum() > 1]
                        e["pairs"].add((int(lig.indices[lmol.GetAtomWithIdx(li[0]).GetIntProp("_MDAnalysis_index")]),
                                        int(prot_d.indices[pmol.GetAtomWithIdx(pi[0]).GetIntProp("_MDAnalysis_index")])))

    evaluate(xyz, True)
    for x in variants:
        evaluate(x, False)
    out["seen"] = seen
    # ayni iki agir atom arasinda iki yonde de H-bagi: hidroksil-hidroksil cifti, docked pozda yon belirsiz
    out["ambig"] = {(r, c) for (r, t, c), e in seen.items()
                    if t == "HBDonor" and (r, "HBAcceptor", c) in seen and e["pairs"] & seen[(r, "HBAcceptor", c)]["pairs"]}
    added = sorted({f"{tab.loc[r, 'label']} {t}" for (r, t, c), e in seen.items() if not e["base"]})
    if added:
        info("  yalnizca rotamer taramasiyla gorulen docked etkilesimler: " + ", ".join(added))

    place(variants[0] if variants else xyz)
    path = f"{a.out}_docked_md_topology.pdb"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        (prot_d | lig).write(path)
    out["pdb"] = path
    for crit in ("prolif", "plip"):
        if any(c.endswith("PLIP") == (crit == "plip") for c in crit_list):
            info(f"  docked pozda {sum(1 for k in seen if k[2] == crit)} etkilesim ('{crit}' olcutleri)")
    return out


# --------------------------------------------------------------------------------------
# Parmak izi
# --------------------------------------------------------------------------------------
def interaction_list(criteria):
    out = []
    if criteria in ("both", "plip"):
        out += [t + "PLIP" for t in BASE_TYPES]
    if criteria in ("both", "prolif"):
        out += list(BASE_TYPES)
    return out


def run_fingerprint(traj, lig, prot, crit_list, jobs, label2res, n_expected):
    fp = plf.Fingerprint(crit_list, vicinity_cutoff=7.0)
    fp.run(traj, lig, prot, n_jobs=jobs, progress=False)
    df = fp.to_dataframe()
    if df.empty:
        die("MD'de hic etkilesim bulunamadi. Ligand secimini ve PBC duzeltmesini check et.")
    if len(df) != n_expected:
        die(f"{n_expected} kare istendi, {len(df)} kare islendi. --jobs 1 ile tekrar dene.")
    df = df.T.groupby(level=["protein", "interaction"]).any().T.astype(bool)
    cols = []
    for lab, kind in df.columns:
        if str(lab) not in label2res:
            die(f"ProLIF etiketi '{lab}' kalinti tablosunda yok (beklenmeyen durum).")
        crit = "plip" if kind.endswith("PLIP") else "prolif"
        cols.append((label2res[str(lab)], kind[:-4] if crit == "plip" else kind, crit))
    df.columns = pd.MultiIndex.from_tuples(cols, names=["resindex", "tip", "olcut"])
    return df


def occupancy_table(df, tab, crits, primary, extra_keys):
    n = len(df)
    half = n // 2
    keys = sorted({(r, t) for r, t, _ in df.columns} | set(extra_keys))
    rows = []
    for r, t in keys:
        row = {"resindex": r, "kalinti": tab.loc[r, "label"], "kalinti_adi": tab.loc[r, "resname"],
               "kalinti_no": int(tab.loc[r, "pdb_no"]), "zincir": tab.loc[r, "chain"], "etkilesim": t}
        for crit in crits:
            row[f"doluluk_{crit}_%"] = 100.0 * df[(r, t, crit)].mean() if (r, t, crit) in df.columns else 0.0
        col = df[(r, t, primary)] if (r, t, primary) in df.columns else pd.Series(np.zeros(n, dtype=bool))
        row["ilk_yari_%"] = 100.0 * col.iloc[:half].mean() if half else np.nan
        row["ikinci_yari_%"] = 100.0 * col.iloc[half:].mean()
        rows.append(row)
    occ = pd.DataFrame(rows)
    return occ.sort_values(f"doluluk_{primary}_%", ascending=False).reset_index(drop=True)


def add_docked_columns(occ, dock, crits, primary, threshold):
    pcol = f"doluluk_{primary}_%"
    seen, ambig = dock["seen"], dock["ambig"]
    for crit in crits:
        occ[f"docked_{crit}"] = ["bilinmiyor" if r not in dock["known_res"]
                                 else ("evet" if (r, t, crit) in seen else "hayir")
                                 for r, t in zip(occ["resindex"], occ["etkilesim"])]
    occ_of = {(r, t): o for r, t, o in zip(occ["resindex"], occ["etkilesim"], occ[pcol])}
    HB = ("HBDonor", "HBAcceptor")
    status, notes = [], []
    other = [c for c in crits if c != primary]
    for r, t, o, dk in zip(occ["resindex"], occ["etkilesim"], occ[pcol], occ[f"docked_{primary}"]):
        note = []
        if t in HB and (r, primary) in ambig:
            o = max(occ_of.get((r, x), 0.0) for x in HB)
            note.append("ligand ve kalinti hidroksilleri arasinda H-bagi: docked pozda yon belirsiz (iki satir tek bag); "
                        "durum iki yonun MD dolulugunun yuksek olanina gore")
        elif dk == "evet" and not seen[(r, t, primary)]["base"]:
            note.append("docked pozda hidrojen yonu tanimsiz: uygun rotamer varsayilarak 'var' sayildi")
        if dk == "bilinmiyor":
            st = "docked'da degerlendirilemedi"
        elif dk == "evet":
            st = "korunuyor" if o >= threshold else ("zayif/gecici" if o >= 10 else "kayboluyor")
        else:
            st = "MD'de yeni" if o >= threshold else ("MD'de gecici" if o >= 10 else "")
        if other and dk != "bilinmiyor":
            odk = "evet" if (r, t, other[0]) in seen else "hayir"
            if odk != dk:
                note.append(f"docked pozda yalnizca '{primary if dk == 'evet' else other[0]}' olcutleriyle var")
        status.append(st)
        notes.append("; ".join(note))
    occ["durum"] = status
    occ["not"] = notes
    return occ


def docked_similarity(df, dock, primary):
    """Her karede: docked etkilesimlerin korunan orani ve Tanimoto benzerligi (birincil olcut).
    Yonu belirsiz hidroksil-hidroksil H-baglari tek etkilesim sayilir."""
    def k(r, t):
        return (r, "HB") if (t in ("HBDonor", "HBAcceptor") and (r, primary) in dock["ambig"]) else (r, t)
    dk = {k(r, t) for r, t, c in dock["seen"] if c == primary}
    merged = collections.OrderedDict()
    for r, t, c in df.columns:
        if c == primary:
            col = df[(r, t, c)].to_numpy()
            merged[k(r, t)] = merged[k(r, t)] | col if k(r, t) in merged else col
    if not merged:
        return None, None, len(dk)
    arr = np.column_stack(list(merged.values()))
    in_d = np.array([key in dk for key in merged])
    inter = arr[:, in_d].sum(axis=1)
    union = arr.sum(axis=1) + len(dk) - inter
    tan = np.where(union > 0, inter / np.maximum(union, 1), np.nan)
    rec = inter / len(dk) if dk else np.full(len(arr), np.nan)
    return rec, tan, len(dk)


# --------------------------------------------------------------------------------------
# PLIP (istege bagli capraz check)
# --------------------------------------------------------------------------------------
def read_plip(xml_path, want, lig_names):
    root = ET.parse(xml_path).getroot()
    sites = []
    for s in root.findall(".//bindingsite"):
        ident = {c.tag: (c.text or "").strip() for c in s.find("identifiers")} if s.find("identifiers") is not None else {}
        inter = []
        for el in s.iter():
            if el.tag in PLIP_MAP and el.find("resnr") is not None:
                inter.append(el)
        sites.append({"hetid": ident.get("hetid", ""), "chain": ident.get("chain", ""),
                      "position": ident.get("position", ""), "smiles": ident.get("smiles", ""), "inter": inter})
    if not sites:
        die("PLIP XML dosyasinda <bindingsite> yok. Dogru dosya mi (report.xml)?")

    def tag(s):
        return f"{s['hetid']}:{s['chain']}:{s['position']}"
    fake = [s for s in sites if norm_res(s["hetid"]) in STD_AA or s["hetid"].upper() in ("ACE", "NME", "NMA", "NH2")]
    if fake:
        cnt = collections.Counter(s["hetid"] for s in fake)
        warn("PLIP " + ", ".join(f"{v} adet {k}" for k, v in cnt.items()) + " kalintisini LIGAND saymis (standart disi ad). "
             "Bu kalintilar PLIP'te protein olarak degerlendirilmedi; ligandin onlarla etkilesimleri PLIP raporunda YOK.")
    if want:
        parts = want.split(":")
        pick = [s for s in sites if s["hetid"] == parts[0]
                and (len(parts) < 2 or s["chain"] == parts[1]) and (len(parts) < 3 or s["position"] == parts[2])]
    else:
        pick = [s for s in sites if s["hetid"].upper() in lig_names]
        if not pick:
            real = [s for s in sites if s not in fake and s["inter"]]
            if len(real) == 1:
                pick = real
                info(f"PLIP'te ligand adi MD'dekinden farkli ({real[0]['hetid']}); tek aday oldugu icin secildi")
    if len(pick) != 1:
        die(("PLIP raporunda secime uyan baglanma bolgesi yok." if not pick else
             f"PLIP raporunda secime uyan {len(pick)} baglanma bolgesi var.")
            + " --plip-hetid ile birini sec. Rapordakiler: " + ", ".join(f"{tag(s)} ({len(s['inter'])} etkilesim)" for s in sites))
    site = pick[0]
    found = []
    for el in site["inter"]:
        def flag(name):
            return (el.findtext(name) or "").strip().lower()
        kinds = list(PLIP_MAP[el.tag])
        if el.tag == "hydrogen_bond" and flag("protisdon"):
            kinds = ["HBAcceptor"] if flag("protisdon") == "true" else ["HBDonor"]
        elif el.tag == "salt_bridge" and flag("protispos"):
            kinds = ["Anionic"] if flag("protispos") == "true" else ["Cationic"]
        elif el.tag == "pi_cation_interaction" and flag("protcharged"):
            kinds = ["PiCation"] if flag("protcharged") == "true" else ["CationPi"]
        found.append({"no": int(el.findtext("resnr")), "name": (el.findtext("restype") or "").strip(),
                      "chain": (el.findtext("reschain") or "").strip(), "plip_tip": el.tag, "tipler": tuple(kinds)})
    if not found:
        die(f"PLIP baglanma bolgesi {tag(site)} icinde etkilesim yok.")
    plip = pd.DataFrame(found).drop_duplicates().reset_index(drop=True)
    return plip, tag(site)


def plip_keys(plip, dock, tab):
    """PLIP etkilesimlerini docked dosyanin kalinti numaralari uzerinden MD kalintilarina baglar."""
    resmap = dock["resmap"]
    by_no = collections.defaultdict(set)
    for (no, _), ri in resmap.items():
        by_no[no].add(ri)
    keys, skipped, miss = [], [], []
    for r in plip.itertuples():
        ri = resmap.get((r.no, r.chain))
        if ri is not None and norm_res(tab.loc[ri, "resname"]) != norm_res(r.name):
            ri = None
        if ri is None:
            c = [x for x in by_no.get(r.no, ()) if norm_res(tab.loc[x, "resname"]) == norm_res(r.name)]
            ri = c[0] if len(c) == 1 else None
        if ri is None:
            miss.append(f"{r.name}{r.no}{r.chain}")
        elif not r.tipler:
            skipped.append(f"{tab.loc[ri, 'label']} {r.plip_tip}")
        else:
            keys.append((ri, r.tipler))
    if len(miss) > 0.1 * len(plip):
        warn(f"PLIP raporundaki {len(plip)} etkilesimden {len(miss)} tanesinin kalintisi --docked dosyasinda ayni numara "
             f"ve adla bulunamadi (or. {', '.join(miss[:5])}). PLIP raporu bu docked dosyadan uretilmemis gorunuyor; "
             "PLIP sutunu eklenmedi. --docked olarak PLIP'e verdigin PDB'yi ver.")
        return None
    if miss:
        warn("PLIP'teki su kalintilar docked dosyayla eslesmedi ve PLIP sutununa girmedi: " + ", ".join(miss))
    if skipped:
        info("PLIP'in su kopruleri/metal etkilesimleri ProLIF tarafinda hesaplanmiyor: " + "; ".join(skipped))
    return keys


# ======================================================================================
# BOLUM 2: NUMARA KOPRUSU VE MAKALE SEKLI (eski residue_number_bridge.py surum 1-2)
# ======================================================================================

# -----------------------------------------------------------------------------
# amino asit adlari (Amber/CHARMM protonasyon varyantlari dahil)
# -----------------------------------------------------------------------------
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O",
    # protonasyon / disulfur varyantlari
    "HIE": "H", "HID": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "GLH": "E", "ASH": "D", "LYN": "K", "CYX": "C", "CYM": "C", "ARN": "R",
    # sik gorulen modifiye kalintilar
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "CSO": "C", "KCX": "K",
}
ONE2THREE = {v: k for k, v in list(AA3.items())[:20]}

# -----------------------------------------------------------------------------
# BLOSUM62
# -----------------------------------------------------------------------------
_B62_ORDER = "ARNDCQEGHILKMFPSTWYVBZX*"
_B62_ROWS = """
 4-1-2-2 0-1-1 0-2-1-1-1-1-2-1 1 0-3-2 0-2-1 0-4
-1 5 0-2-3 1 0-2 0-3-2 2-1-3-2-1-1-3-2-3-1 0-1-4
-2 0 6 1-3 0 0 0 1-3-3 0-2-3-2 1 0-4-2-3 3 0-1-4
-2-2 1 6-3 0 2-1-1-3-4-1-3-3-1 0-1-4-3-3 4 1-1-4
 0-3-3-3 9-3-4-3-3-1-1-3-1-2-3-1-1-2-2-1-3-3-2-4
-1 1 0 0-3 5 2-2 0-3-2 1 0-3-1 0-1-2-1-2 0 3-1-4
-1 0 0 2-4 2 5-2 0-3-3 1-2-3-1 0-1-3-2-2 1 4-1-4
 0-2 0-1-3-2-2 6-2-4-4-2-3-3-2 0-2-2-3-3-1-2-1-4
-2 0 1-1-3 0 0-2 8-3-3-1-2-1-2-1-2-2 2-3 0 0-1-4
-1-3-3-3-1-3-3-4-3 4 2-3 1 0-3-2-1-3-1 3-3-3-1-4
-1-2-3-4-1-2-3-4-3 2 4-2 2 0-3-2-1-2-1 1-4-3-1-4
-1 2 0-1-3 1 1-2-1-3-2 5-1-3-1 0-1-3-2-2 0 1-1-4
-1-1-2-3-1 0-2-3-2 1 2-1 5 0-2-1-1-1-1 1-3-1-1-4
-2-3-3-3-2-3-3-3-1 0 0-3 0 6-4-2-2 1 3-1-3-3-1-4
-1-2-2-1-3-1-1-2-2-3-3-1-2-4 7-1-1-4-3-2-2-1-2-4
 1-1 1 0-1 0 0 0-1-2-2 0-1-2-1 4 1-3-2-2 0 0 0-4
 0-1 0-1-1-1-1-2-2-1-1-1-1-2-1 1 5-2-2 0-1-1 0-4
-3-3-4-4-2-2-3-2-2-3-2-3-1 1-4-3-2 11 2-3-4-3-2-4
-2-2-2-3-2-1-2-3 2-1-1-2-1 3-3-2-2 2 7-1-3-2-1-4
 0-3-3-3-1-2-2-3-3 3 1-2 1-1-2-2 0-3-1 4-3-2-1-4
-2-1 3 4-3 0 1-1 0-3-4 0-3-3-2 0-1-4-3-3 4 1-1-4
-1 0 0 1-3 3 4-2 0-3-3 1-1-3-1 0-1-3-2-2 1 4-1-4
 0-1-1-1-2-1-1-1-1-1-1-1-1-1-2 0 0-2-1-1-1-1-1-4
-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4 1
"""


def _build_b62():
    m = {}
    rows = [r for r in _B62_ROWS.strip("\n").split("\n") if r.strip()]
    for i, row in enumerate(rows):
        vals = re.findall(r"-?\d+", row)
        for j, v in enumerate(vals):
            m[(_B62_ORDER[i], _B62_ORDER[j])] = int(v)
    return m


B62 = _build_b62()


def score(a, b):
    return B62.get((a, b), B62.get((a, "X"), -1))


# -----------------------------------------------------------------------------
# PDB okuma
# -----------------------------------------------------------------------------
class Res(object):
    __slots__ = ("name", "one", "num", "icode", "chain")

    def __init__(self, name, num, icode, chain):
        self.name = name
        self.one = AA3.get(name, "X")
        self.num = num
        self.icode = icode
        self.chain = chain

    @property
    def label(self):
        return "%s%d%s" % (self.name, self.num, self.icode.strip())

    @property
    def numstr(self):
        return "%d%s" % (self.num, self.icode.strip())


def read_pdb_chains(path):
    """CA atomlarindan zincir -> [Res] cikarir. ATOM ve MSE gibi HETATM'leri alir."""
    chains = {}
    seen = set()
    first_model_done = False
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "ENDMDL":
                first_model_done = True
                continue
            if first_model_done:
                continue
            if rec not in ("ATOM  ", "HETATM"):
                continue
            name = line[17:20].strip().upper()
            if name not in AA3:
                continue
            atom = line[12:16].strip()
            if atom != "CA":
                continue
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            ch = line[21].strip() or "_"
            try:
                num = int(line[22:26])
            except ValueError:
                continue
            icode = line[26]
            key = (ch, num, icode)
            if key in seen:
                continue
            seen.add(key)
            chains.setdefault(ch, []).append(Res(name, num, icode, ch))
    if not chains:
        sys.exit("HATA: %s icinde CA atomu olan amino asit bulunamadi." % path)
    return chains


# -----------------------------------------------------------------------------
# Gotoh global hizalama (affin bosluk)
# -----------------------------------------------------------------------------
def align(sa, sb, gap_open=-11, gap_ext=-1):
    """sa, sb: tek harf dizileri. Doner: [(i, j)] eslesen indeks ciftleri."""
    n, m = len(sa), len(sb)
    NEG = float("-inf")
    # M: eslesme ile biten, X: sa'da bosluk, Y: sb'de bosluk
    prevM = [NEG] * (m + 1)
    prevX = [NEG] * (m + 1)
    prevY = [NEG] * (m + 1)
    prevM[0] = 0.0
    for j in range(1, m + 1):
        prevX[j] = gap_open + gap_ext * (j - 1)
    ptr = [bytearray(m + 1) for _ in range(n + 1)]  # 3 durum 2'ser bit
    for j in range(1, m + 1):
        ptr[0][j] = 0b010101  # hepsi X'ten
    for i in range(1, n + 1):
        curM = [NEG] * (m + 1)
        curX = [NEG] * (m + 1)
        curY = [NEG] * (m + 1)
        curY[0] = gap_open + gap_ext * (i - 1)
        row = ptr[i]
        row[0] = 0b101010  # hepsi Y'den
        ai = sa[i - 1]
        for j in range(1, m + 1):
            s = score(ai, sb[j - 1])
            # M
            best, src = prevM[j - 1], 0
            if prevX[j - 1] > best:
                best, src = prevX[j - 1], 1
            if prevY[j - 1] > best:
                best, src = prevY[j - 1], 2
            curM[j] = best + s
            code = src
            # X : sa'da bosluk -> j ilerler
            o, e = curM[j - 1] + gap_open, curX[j - 1] + gap_ext
            o2 = curY[j - 1] + gap_open
            best, src = o, 0
            if e > best:
                best, src = e, 1
            if o2 > best:
                best, src = o2, 2
            curX[j] = best
            code |= src << 2
            # Y : sb'de bosluk -> i ilerler
            o, e = prevM[j] + gap_open, prevY[j] + gap_ext
            o2 = prevX[j] + gap_open
            best, src = o, 0
            if o2 > best:
                best, src = o2, 1
            if e > best:
                best, src = e, 2
            curY[j] = best
            code |= src << 4
            row[j] = code
        prevM, prevX, prevY = curM, curX, curY
    # geri izleme
    i, j = n, m
    state = max(((prevM[m], 0), (prevX[m], 1), (prevY[m], 2)))[1]
    best_score = max(prevM[m], prevX[m], prevY[m])
    pairs = []
    while i > 0 or j > 0:
        code = ptr[i][j]
        if state == 0:
            src = code & 0b11
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
            state = src
        elif state == 1:
            src = (code >> 2) & 0b11
            j -= 1
            state = 0 if src == 0 else (1 if src == 1 else 2)
        else:
            src = (code >> 4) & 0b11
            i -= 1
            state = 0 if src == 0 else (1 if src == 1 else 2)
        if i < 0 or j < 0:
            break
    pairs.reverse()
    return pairs, best_score


# -----------------------------------------------------------------------------
# zincir secimi + koprü kurma
# -----------------------------------------------------------------------------
def best_chain_map(md_res, ref_chains, forced=None):
    """Referansin hangi zinciri MD ile en iyi hizalaniyorsa onu secer."""
    sa = "".join(r.one for r in md_res)
    best = None
    cands = [forced] if forced else sorted(ref_chains)
    for ch in cands:
        if ch not in ref_chains:
            sys.exit("HATA: referansta '%s' zinciri yok. Var olanlar: %s"
                     % (ch, ", ".join(sorted(ref_chains))))
        rr = ref_chains[ch]
        sb = "".join(r.one for r in rr)
        pairs, sc = align(sa, sb)
        if best is None or sc > best[0]:
            best = (sc, ch, rr, pairs)
    return best


def pair_stats(md_res, ref_res, pairs):
    ident = sum(1 for i, j in pairs if md_res[i].one == ref_res[j].one)
    return ident, len(pairs)


# -----------------------------------------------------------------------------
# etiketleme
# -----------------------------------------------------------------------------
def _nm(resname, num, short):
    """ARG224 ya da R224."""
    rn = resname.upper()
    if short:
        return "%s%s" % (AA3.get(rn, "X"), num)
    return "%s%s" % (rn, num)


class Bridge(dict):
    """{md_no: (ref_no, ref_adi, ayni_aa_mi)}. chain: koprunun kuruldugu MD zinciri
    (MD'de tek zincir varsa None: o zaman zincir harfine bakilmaz)."""
    chain = None


def bget(bridge, num, chain=None):
    """Kopruden kalintinin karsiligi; baska bir zincirin kalintisiysa None."""
    if num is None or bridge is None:
        return None
    bc = getattr(bridge, "chain", None)
    if bc and chain and chain not in ("_", bc):
        return None
    return bridge.get(num)


ROW_RE = re.compile(r"^([A-Za-z]{2,4})(\d+)(?:\.([A-Za-z0-9]))?(?:~\d+)?$")


def row_residue(r):
    """Tablo satirindan (kalinti adi, MD numarasi, zincir). kalinti_no / kalinti_adi / zincir
    sutunlari varsa onlar, yoksa 'ARG212' ya da 'ARG212.A' bicimli 'kalinti' sutunu kullanilir."""
    txt = str(r.get("kalinti") or "").strip()
    mt = ROW_RE.match(txt)
    num = None
    if str(r.get("kalinti_no") or "").strip():
        try:
            num = int(float(r["kalinti_no"]))
        except ValueError:
            num = None
    rn = str(r.get("kalinti_adi") or "").strip().upper()
    ch = str(r.get("zincir") or "").strip()
    if mt:
        rn = rn or mt.group(1).upper()
        if num is None:
            num = int(mt.group(2))
        ch = ch or (mt.group(3) or "")
    if not rn:
        rn = txt[:3].upper()
    return rn, num, ch


def make_labeler(bridge, style, short):
    """md_no + md_resname (+ zincir) -> gosterim etiketi. Karsiligi yoksa MD etiketini dondurur."""
    def lab(md_num, md_resname, md_chain=None):
        g = bget(bridge, md_num, md_chain)
        md_txt = _nm(md_resname, md_num, short)
        if getattr(bridge, "chain", None) and md_chain:   # cok zincirli sistem: zinciri koru
            md_txt += ".%s" % md_chain
        if not g:
            return md_txt
        ref_txt = _nm(g[1], g[0], short)
        if style == "ref":
            return ref_txt
        if style == "ref_md":
            return "%s (%s)" % (ref_txt, md_txt)
        return "%s (%s)" % (md_txt, ref_txt)
    lab.bridge = bridge
    return lab


HDR_RE = re.compile(r"^([A-Za-z]{2,4})(\d+)(?:\.([A-Za-z0-9]))?(?:~\d+)?\|(.+)$")


def rewrite_timeseries(path, lab, out):
    """Sutun basliklarindaki 'ARG144|Hydrophobic|prolif' kismini ref numarasiyla yeniden yazar."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        rows = list(rd)
    if not rows:
        print("atlandi (bos): %s" % path)
        return None
    hdr = rows[0]
    new, changed, miss = [], 0, []
    for h in hdr:
        mt = HDR_RE.match(h.strip())
        if not mt:
            new.append(h)
            continue
        rn, num, ch, rest = mt.group(1).upper(), int(mt.group(2)), mt.group(3), mt.group(4)
        txt = lab(num, rn, ch)
        new.append("%s|%s" % (txt, rest))
        if bget(getattr(lab, "bridge", None), num, ch):
            changed += 1
        else:
            miss.append(h)
    rows[0] = new
    base = os.path.splitext(os.path.basename(path))[0]
    dst = "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)
    note = ", %d sutun karsiliksiz" % len(miss) if miss else ""
    print("yazildi: %s  (%d sutun yeniden adlandirildi%s)" % (dst, changed, note))
    if miss:
        print("   karsiliksiz: %s" % ", ".join(miss[:8]))
    return dst


# ProLIF tip adlari -> makale dili
TYPE_NAME = {
    "Anionic": "Salt bridge", "Cationic": "Salt bridge",
    "HBAcceptor": "H-bond", "HBDonor": "H-bond",
    "Hydrophobic": "Hydrophobic", "VdWContact": "vdW contact",
    "PiStacking": "π-stacking", "FaceToFace": "π-stacking (F2F)",
    "EdgeToFace": "π-stacking (E2F)", "PiCation": "π–cation",
    "CationPi": "cation–π", "XBAcceptor": "Halogen bond", "XBDonor": "Halogen bond",
    "MetalAcceptor": "Metal", "MetalDonor": "Metal", "WaterBridge": "Water bridge",
}
# ayni kalintida iki H-bag yonu varsa ayirt etmek icin
TYPE_DIR = {"HBAcceptor": " (ligand acc.)", "HBDonor": " (ligand don.)",
           "Anionic": " (ligand −)", "Cationic": " (ligand +)",
           "XBAcceptor": " (ligand acc.)", "XBDonor": " (ligand don.)"}
# renk koru dostu (Okabe-Ito) renkler
TYPE_COLOUR = {
    "Salt bridge": "#D55E00", "H-bond": "#0072B2", "Hydrophobic": "#E69F00",
    "vdW contact": "#999999", "π-stacking": "#009E73", "π-stacking (F2F)": "#009E73",
    "π-stacking (E2F)": "#009E73", "π–cation": "#CC79A7", "cation–π": "#CC79A7",
    "Halogen bond": "#56B4E9", "Metal": "#F0E442", "Water bridge": "#56B4E9",
}


def plot_barcode(ts_path, occ_path, lab, out, primary, min_occ,
                 width_cm=17.0, color_mode="tip", order="doluluk", dpi=600,
                 font="Arial", fontsize=7.0, show_occ=True, raw_names=False, md_only_sep=True):
    """Zaman serisi + doluluk tablosundan makaleye uygun barkod sekli (ref etiketleriyle)."""
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager
        from matplotlib.colors import to_rgb
        from matplotlib.patches import Patch, Rectangle
    except ImportError as e:
        print("figure atlandi: %s (matplotlib/numpy gerekli)" % e)
        return

    with open(ts_path, newline="", encoding="utf-8-sig") as fh:
        ts = list(csv.DictReader(fh))
    with open(occ_path, newline="", encoding="utf-8-sig") as fh:
        occ = list(csv.DictReader(fh))
    if not ts or not occ:
        print("figure atlandi: bos table")
        return

    pcol, dcol = "doluluk_%s_%%" % primary, "docked_%s" % primary
    if pcol not in occ[0]:
        print("figure atlandi: '%s' sutunu doluluk tablosunda yok" % pcol)
        return
    has_docked = dcol in occ[0]

    def fnum(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return 0.0

    resnum = row_residue

    keep = [r for r in occ
            if fnum(r[pcol]) >= min_occ or (has_docked and r.get(dcol) == "evet")]
    if not keep:
        keep = occ[:10]
    in_dock = (lambda r: r.get(dcol) == "evet") if has_docked else (lambda r: True)
    if order == "kalinti":
        keep.sort(key=lambda r: (not in_dock(r), resnum(r)[1] or 0, -fnum(r[pcol])))
    else:
        keep.sort(key=lambda r: (not in_dock(r), -fnum(r[pcol])))

    # --- yazi tipi
    fams = [f.name for f in font_manager.fontManager.ttflist]
    fam = font if font in fams else next((f for f in ("Arial", "Helvetica", "Liberation Sans",
                                                       "DejaVu Sans") if f in fams), "sans-serif")
    if fam != font:
        print("not: '%s' yazi tipi bulunamadi, '%s' kullanildi" % (font, fam))
    plt.rcParams.update({"font.family": fam, "font.size": fontsize, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6})

    times = np.array([fnum(r["zaman_ns"]) for r in ts])
    tscols = ts[0].keys()
    vecs, res_lbl, tips, occs, dock = [], [], [], [], []
    for r in keep:
        rn, num, ch = resnum(r)
        # once tablodaki kalinti etiketiyle (ARG212 / ARG212.A), sonra ad+numarayla ara
        key = "%s|%s|%s" % (r.get("kalinti", "").strip(), r["etkilesim"], primary)
        if key not in tscols:
            key2 = "%s%d|%s|%s" % (rn, num, r["etkilesim"], primary) if num is not None else None
            key = key2 if key2 in tscols else None
        vecs.append(np.array([str(x[key]).strip().lower() == "true" for x in ts], dtype=bool)
                    if key else np.zeros(len(ts), dtype=bool))
        res_lbl.append(lab(num, rn, ch) if num is not None else r.get("kalinti", "?"))
        tips.append(r["etkilesim"])
        occs.append(fnum(r[pcol]))
        dock.append(r.get(dcol, "bilinmiyor") if has_docked else None)

    # gorunen tip adi; ayni kalintida ayni ada dusen iki tip varsa yon ekle
    disp = [t if raw_names else TYPE_NAME.get(t, t) for t in tips]
    seen = {}
    for i, (rl, d) in enumerate(zip(res_lbl, disp)):
        seen.setdefault((rl, d), []).append(i)
    for idx in seen.values():
        if len(idx) > 1:
            for i in idx:
                disp[i] += TYPE_DIR.get(tips[i], "")
    base_disp = [TYPE_NAME.get(t, t) for t in tips]

    def colour(i):
        if color_mode == "siyah":
            return (0.0, 0.0, 0.0)
        return to_rgb(TYPE_COLOUR.get(base_disp[i], "#444444"))

    nr = len(vecs)
    nt = len(times)
    img = np.ones((nr, nt, 3))
    for i, v in enumerate(vecs):
        img[i, v] = colour(i)
    dt = float(np.median(np.diff(times))) if nt > 1 else 1.0
    x0, x1 = times[0] - dt / 2, times[-1] + dt / 2

    # --- yerlesim
    cm = 1 / 2.54
    row_h = 0.42  # cm / satir
    height = max(4.0, row_h * nr + 2.6)
    ratios, axes_names = [], []
    if has_docked:
        ratios.append(1.0)
        axes_names.append("dock")
    ratios.append(30.0)
    axes_names.append("md")
    if show_occ:
        ratios += [1.6, 5.0]          # bosluk + doluluk cubugu
        axes_names += ["gap", "occ"]
    fig, axs = plt.subplots(1, len(ratios), figsize=(width_cm * cm, height * cm), sharey=True,
                            gridspec_kw={"width_ratios": ratios, "wspace": 0.04})
    axs = np.atleast_1d(axs)
    A = dict(zip(axes_names, axs))
    if "gap" in A:
        A["gap"].set_axis_off()
        axs = np.array([a_ for n_, a_ in zip(axes_names, axs) if n_ != "gap"])
    ax = A["md"]

    ax.imshow(img, aspect="auto", interpolation="nearest", extent=(x0, x1, nr, 0))
    ax.set_xlim(x0, x1)
    ax.set_ylim(nr, 0)
    ax.set_xlabel("Time (ns)")
    for y in range(1, nr):
        ax.axhline(y, color="#DDDDDD", lw=0.4)

    # gruplar arasi ayirici: docked'ta olanlar / yalnizca MD'de olanlar
    n_dk = sum(1 for d in dock if d == "evet") if has_docked else 0
    if has_docked and md_only_sep and 0 < n_dk < nr:
        for a_ in axs:
            a_.axhline(n_dk, color="black", lw=0.9)

    # docked sutunu
    if has_docked:
        axd = A["dock"]
        axd.set_xlim(0, 1)
        for i, d in enumerate(dock):
            if d == "evet":
                axd.add_patch(Rectangle((0.12, i + 0.12), 0.76, 0.76, color=colour(i), lw=0))
            elif d not in ("hayir",):
                axd.text(0.5, i + 0.5, "?", ha="center", va="center", fontsize=fontsize - 1,
                         color="#777777")
        axd.set_xticks([0.5])
        axd.set_xticklabels(["Docked"], rotation=90)
        axd.xaxis.set_ticks_position("top")
        axd.tick_params(axis="x", length=0, pad=2)
        for y in range(1, nr):
            axd.axhline(y, color="#DDDDDD", lw=0.4)
        ax.text(0.5, 1.02, "MD", transform=ax.transAxes, ha="center", va="bottom")
        lab_ax = axd
        for a_ in axs[1:]:
            a_.tick_params(axis="y", length=0)
    else:
        lab_ax = ax

    # doluluk cubugu
    if show_occ:
        axo = A["occ"]
        cols = [colour(i) for i in range(nr)]
        axo.barh(np.arange(nr) + 0.5, occs, height=0.62, color=cols, lw=0)
        for i, o in enumerate(occs):
            axo.text(min(o, 100) + 3, i + 0.5, "%.0f" % o, va="center", ha="left",
                     fontsize=fontsize - 0.5)
        axo.set_xlim(0, 130)
        axo.set_xticks([0, 50, 100] if width_cm >= 12 else [0, 100])
        axo.set_xlabel("Occupancy (%)")
        axo.spines["right"].set_visible(False)
        axo.spines["top"].set_visible(False)

    lab_ax.set_yticks(np.arange(nr) + 0.5)
    lab_ax.set_yticklabels(["%s  %s" % (r_, d_) for r_, d_ in zip(res_lbl, disp)])
    lab_ax.tick_params(axis="y", length=0)

    # gosterge (yalnizca kullanilan tipler)
    if color_mode != "siyah":
        used = []
        for d in base_disp:
            if d not in used:
                used.append(d)
        handles = [Patch(facecolor=TYPE_COLOUR.get(d, "#444444"), label=d) for d in used]
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
                  ncol=len(handles), frameon=False, handlelength=1.0, handleheight=0.8,
                  columnspacing=1.2, borderaxespad=0.2)

    fn = "%s_etkilesim" % out
    fig.savefig(fn + ".pdf", bbox_inches="tight")
    fig.savefig(fn + ".svg", bbox_inches="tight")
    fig.savefig(fn + ".png", dpi=dpi, bbox_inches="tight")
    try:
        fig.savefig(fn + ".tiff", dpi=dpi, bbox_inches="tight",
                    pil_kwargs={"compression": "tiff_lzw"})
        ext = "pdf / .svg / .png / .tiff"
    except Exception:
        ext = "pdf / .svg / .png"
    plt.close(fig)
    print("yazildi: %s.%s  (%d satir, %.1f x %.1f cm, %d dpi)" % (fn, ext, nr, width_cm, height, dpi))


def enrich_table(path, bridges, names, out, lab=None, dst=None):
    """Tabloya referans numarasi sutunlari ekler. dst verilmezse <out>_<table>_ref.csv yazar."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        print("atlandi (bos): %s" % path)
        return
    cols = list(rows[0].keys())
    miss = 0
    for r in rows:
        aa, num, ch = row_residue(r)
        if lab is not None:
            r["kalinti_ref"] = lab(num, aa, ch) if num is not None else r.get("kalinti", "")
        for nm in names:
            g = bget(bridges[nm], num, ch)
            if g:
                r["%s_no" % nm] = g[0]
                r["%s_kalinti" % nm] = "%s%s" % (g[1], g[0])
            else:
                r["%s_no" % nm] = ""
                r["%s_kalinti" % nm] = ""
                miss += 1
    newcols = cols[:]
    extra = (["kalinti_ref"] if lab is not None else []) + \
        [c for nm in names for c in ("%s_no" % nm, "%s_kalinti" % nm)]
    newcols += [c for c in extra if c not in newcols]
    base = os.path.splitext(os.path.basename(path))[0]
    dst = dst or "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=newcols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("yazildi: %s  (%d satir%s)"
          % (dst, len(rows), ", %d karsiliksiz hucre" % miss if miss else ""))
    return dst


# ======================================================================================
# BOLUM 3: GUNLUK DOSYASI
# ======================================================================================
def write_log(a, path, crits, primary, extra, dock):
    lines = ["interaction_analysis.py surum 4.3", f"command: {' '.join(sys.argv)}",
             f"ProLIF {plf.__version__}, MDAnalysis {mda.__version__}, RDKit {Chem.rdBase.rdkitVersion}", ""]
    lines += LOG + [""]
    for crit in crits:
        lines.append(f"Olcut seti '{crit}'" + (" (birincil: 'durum' sutunu buna gore)" if crit == primary else "") + ":")
        lines += ["  " + t for t in CRITERIA_TEXT[crit]]
    lines += ["", f"Durum: docked'da var ve MD dolulugu >= %{a.threshold:.0f} korunuyor, %10-{a.threshold:.0f} zayif/gecici, "
              f"< %10 kayboluyor; docked'da yok ve >= %{a.threshold:.0f} MD'de yeni", ""]
    lines += extra + [""]
    lines.append(f"UYARILAR ({len(WARNINGS)}):")
    lines += [f"  {i + 1}. {w}" for i, w in enumerate(WARNINGS)] or ["  yok"]
    lines += ["", "SINIRLAR (betigin duzeltmedigi, yorumda dikkate alinmasi gerekenler):"]
    if dock is not None:
        lines += [
            "  - Docked poz MD topolojisinin kimyasiyla degerlendirilir (bag mertebeleri, yukler, protonasyon).",
            "    Docking farkli bir protonasyon/tautomerle yapildiysa docked sutunu docking programinin gordugunu",
            "    degil, 'ayni atom konumlari MD'deki kimyayla ne verir' sorusunu yanitlar. Karsilastirma icin dogru olan budur.",
        ]
        if dock["mode"] == "esleme" and dock["n_built"]:
            lines += [
                "  - Docked dosyada bulunmayan hidrojenler MD'deki yerel geometriden kuruldu. Donemeyen hidrojenler",
                "    (amid N-H, halka N-H/C-H ...) agir atomlarla belirlenir; analiz araligina yayilmis referans karelerin",
                "    ortalamasi kullanildigi icin tek bir karenin isil sapmasini tasimaz.",
            ]
            if a.oh_fixed:
                lines += ["  - --oh-fixed: serbest donen -OH/-SH/-NH3+/-NH2 hidrojenlerinin yonu ilk analiz karesinden alindi.",
                          "    Bu yon docked pozla ilgisizdir; bu gruplarin docked H-baglari eksik cikabilir."]
            else:
                lines += [
                    "  - Serbest donen -OH/-SH/-NH3+/-NH2 hidrojenlerinin yonu hidrojensiz bir docked dosyada tanimli degildir.",
                    "    Bu gruplar icin 'uygun bir rotamer varsa H-bagi var' kabulu yapildi (iyimser ust sinir); boyle satirlar",
                    "    'not' sutununda isaretlidir. Ligand ve kalinti hidroksilleri arasindaki bag iki yonde de (HBDonor ve",
                    "    HBAcceptor) 'var' gorunur; gercekte tek bagdir ve durum iki yonun yuksek dolulugundan hesaplanir.",
                    "    PLIP de hidrojensiz girdide hidrojenleri kendisi ekler; onun sectigi yon de keyfidir.",
                ]
        elif dock["mode"] == "birebir":
            lines += ["  - Birebir modda hidrojen konumlari dosyadaki gibidir; pdb2gmx/ligand araclarinin koydugu -OH",
                      "    hidrojen yonleri keyfi olabilir, docked sutunundaki hidroksil H-baglarini buna gore yorumla."]
        lines += ["  - Docked poz tek bir yapidir: bir etkilesim esigin hemen disinda kalmissa 'docked'da yok' cikar ama",
                  "    MD'de yuksek dolulukla gorulebilir. 'MD'de yeni' etkilesimleri docked mesafeleriyle birlikte yorumla."]
    lines += ["  - Karsilastirma kalinti duzeyindedir: ayni kalintiyla farkli ligand atomu ya da omurga/yan zincir",
              "    degisimi 'korunuyor' sayilir.",
              "  - Su kopruleri ve metal koordinasyonu hesaplanmaz.",
              "  - Protein olarak taninmayan kalintilar (kofaktor, standart disi amino asit) analize girmez.",
              "  - 'plip' olcut seti PLIP'in esiklerini ve hidrofobik atom tanimini kullanir ama PLIP'in aynisi degildir:",
              "    PLIP tuz koprusu kuran gruplar arasinda ayrica H-bagi bildirmez, pi-istifleyen halkalar arasindaki",
              "    hidrofobik temaslari siler ve bazi gruplari protonasyona bakmadan yuklu sayar. --plip verilirse",
              "    'PLIP_raporunda' sutunu ayni docked yapida iki aracin nerede ayristigini gosterir."]
    open(path, "w").write("\n".join(lines) + "\n")


# ======================================================================================
# NUMARA KOPRUSU: cekirdek adimlar (md ve ref komutlari ortak kullanir)
# ======================================================================================
def ref_names(a):
    names = a.ref_name or [os.path.splitext(os.path.basename(x))[0] for x in a.ref]
    if len(names) != len(a.ref):
        sys.exit("HATA: --ref-name sayisi --ref sayisiyla ayni olmali.")
    if len(set(names)) != len(names):
        sys.exit("HATA: --ref-name adlari birbirinden farkli olmali.")
    refch = a.ref_chain or [None] * len(a.ref)
    if len(refch) != len(a.ref):
        sys.exit("HATA: --ref-chain sayisi --ref sayisiyla ayni olmali.")
    return names, refch


def pick_md_chain(md_chains, forced, src_name, say=print):
    if forced:
        if forced not in md_chains:
            sys.exit("HATA: MD'de '%s' zinciri yok. Var olanlar: %s"
                     % (forced, ", ".join(sorted(md_chains))))
        md_res = md_chains[forced]
    else:
        md_res = max(md_chains.values(), key=len)
    md_res = sorted(md_res, key=lambda r: (r.num, r.icode))
    say("MD : %s  ->  %d kalinti, numara araligi %d-%d, zincir '%s'"
        % (src_name, len(md_res), md_res[0].num, md_res[-1].num, md_res[0].chain))
    if len(md_chains) > 1:
        say("     (uyari: %d zincir var, '%s' kullanildi; --md-chain ile degistir)"
            % (len(md_chains), md_res[0].chain))
    return md_res


def build_bridges(md_res, ref_paths, names, refch, min_identity, say=print, md_chain=None):
    """Her referans icin {md_no: (ref_no, ref_adi, ayni_aa_mi)} sozlugu kurar."""
    bridges, report = {}, []
    for path, nm, fch in zip(ref_paths, names, refch):
        if not os.path.isfile(path):
            sys.exit("HATA: referans dosyasi bulunamadi: %s" % path)
        rc = read_pdb_chains(path)
        sc, ch, ref_res, pairs = best_chain_map(md_res, rc, fch)
        ident, npair = pair_stats(md_res, ref_res, pairs)
        pct = 100.0 * ident / npair if npair else 0.0
        mp, shifts = Bridge(), {}
        mp.chain = md_chain
        for i, j in pairs:
            m, r = md_res[i], ref_res[j]
            mp[m.num] = (r.numstr, r.name, m.one == r.one)
            if not r.icode.strip():
                shifts[r.num - m.num] = shifts.get(r.num - m.num, 0) + 1
        bridges[nm] = mp
        top = sorted(shifts.items(), key=lambda kv: -kv[1])[:4]
        shift_txt = ", ".join("%+d (%d kalinti)" % (k, v) for k, v in top)
        say("REF: %-10s %s  zincir '%s'  %d/%d eslesme, ozdeslik %%%.1f"
            % (nm, os.path.basename(path), ch, npair, len(ref_res), pct))
        say("     kayma dagilimi: %s" % (shift_txt or "-"))
        if pct < min_identity:
            say("     !! UYARI: ozdeslik dusuk, bu hizalamaya guvenme. Yapisal hizalama kullan.")
        if len(shifts) > 1:
            say("     not: kayma sabit degil -> sabit bir offset ile donusturmek YANLIS olurdu.")
        report.append((nm, pct, npair))
    return bridges, report


def write_bridge_table(md_res, bridges, names, path, say=print):
    cols = ["md_no", "md_kalinti"]
    for nm in names:
        cols += ["%s_no" % nm, "%s_kalinti" % nm, "%s_ayni_aa" % nm]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for m in md_res:
            row = [m.num, m.name]
            for nm in names:
                g = bridges[nm].get(m.num)
                row += [g[0], g[1], "evet" if g[2] else "hayir"] if g else ["", "", ""]
            w.writerow(row)
    say("yazildi: %s" % path)


def run_check(md_res, bridges, names, check, check_ref, say=print):
    """Referans numaralandirmasinda beklenen kalintilarin MD'deki karsiligini denetler. Sorunlu satir sayisini dondurur."""
    knm = check_ref or names[0]
    if knm not in bridges:
        sys.exit("HATA: --check-ref '%s' referanslar arasinda yok." % knm)
    rev = {}
    for mnum, (rnum, rname, same) in bridges[knm].items():
        rev[rnum] = (mnum, rname, same)
    md_by_num = {r.num: r for r in md_res}
    say("")
    say("AKTIF BOLGE KONTROL LISTESI (%s numaralandirmasi)" % knm)
    bad = 0
    for tok in check:
        mt = re.match(r"^([A-Za-z])(\d+[A-Za-z]?)$", tok.strip())
        if not mt:
            say("  %-7s  ? bicim taninmadi (ornek: R118)" % tok)
            bad += 1
            continue
        exp_one, rnum = mt.group(1).upper(), mt.group(2)
        hit = rev.get(rnum)
        if not hit:
            say("  !! %-7s -> MD'de karsiligi YOK (hizalamada bosluk)" % tok)
            bad += 1
            continue
        mnum, rname, _ = hit
        mres = md_by_num[mnum]
        ok_ref = AA3.get(rname, "X") == exp_one
        ok_md = mres.one == exp_one
        flag = "OK " if (ok_ref and ok_md) else "!! "
        if not (ok_ref and ok_md):
            bad += 1
        extra = ""
        if not ok_ref:
            extra += "  [referansta %s var, %s beklendi]" % (rname, ONE2THREE.get(exp_one, exp_one))
        if ok_ref and not ok_md:
            extra += "  [MD'de %s -> mutasyon mu?]" % mres.name
        say("  %s%-7s -> MD %s%d%s" % (flag, tok, mres.name, mres.num, extra))
    if bad:
        say("  %d satirda sorun var. Hizalamayi ya da --check listesini gozden gecir." % bad)
    else:
        say("  hepsi tutuyor; hizalama aktif bolgede guvenilir.")
    return bad


def figure_kwargs(a):
    return dict(width_cm=a.figure_width, color_mode=a.figure_colour, order=a.figure_order,
                dpi=a.figure_dpi, font=a.figure_font, fontsize=a.figure_fontsize,
                show_occ=not a.figure_no_occupancy, raw_names=a.figure_raw_name)


# ======================================================================================
# KOMUT: ref  (mevcut tablolardan numara koprusu + figure)
# ======================================================================================
def cmd_ref(a):
    names, refch = ref_names(a)
    md_chains = read_pdb_chains(a.md)
    md_res = pick_md_chain(md_chains, a.md_chain, os.path.basename(a.md))
    one = md_res[0].chain if len(md_chains) > 1 else None
    bridges, _ = build_bridges(md_res, a.ref, names, refch, a.min_identity, md_chain=one)
    print("")
    write_bridge_table(md_res, bridges, names, "%s_residue_bridge.csv" % a.out)
    if a.check:
        run_check(md_res, bridges, names, a.check, a.check_ref)

    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("HATA: --main-ref '%s' referanslar arasinda yok." % anm)
    lab = make_labeler(bridges[anm], a.label, a.short)
    if len(names) > 1 or a.label != "ref" or a.short:
        print("\netiketler '%s' referansina gore, bicim '%s'%s"
              % (anm, a.label, ", tek harfli" if a.short else ""))

    for t in a.table:
        enrich_table(t, bridges, names, a.out, lab)
    for t in a.time_series:
        rewrite_timeseries(t, lab, a.out)

    if a.figure:
        if not a.time_series:
            print("figure atlandi: --time-series verilmedi")
        elif not a.table:
            print("figure atlandi: doluluk tablosu (--table) verilmedi")
        else:
            src = next((t for t in a.table if "doluluk" in os.path.basename(t).lower()), a.table[0])
            # figure MD numarali ORIJINAL tablolardan cizilir; etiketler lab ile ceviriliyor
            plot_barcode(a.time_series[0], src, lab, a.out, a.figure_primary, a.figure_min_occupancy,
                         **figure_kwargs(a))


# ======================================================================================
# KOMUT: md  (tam MD analizi; --ref verilirse numara koprusu ve ref etiketli figure)
# ======================================================================================
def md_chains_from_tab(tab):
    """MD kalinti tablosundan (tablolardaki numaralarla) zincir -> [Res]."""
    chains = {}
    for r in tab[tab["protein"]].itertuples():
        ch = str(r.chain) or "_"
        chains.setdefault(ch, []).append(Res(norm_res(r.resname), int(r.pdb_no), " ", ch))
    return chains


def md_bridge_step(a, tab, out_files):
    """--ref verildiyse kopru kurar, tablolara ref sutunlarini ekler, etiketleyiciyi dondurur."""
    if not a.ref:
        return make_labeler({}, "ref", a.short)
    names, refch = ref_names(a)
    info("")
    info("NUMARA KOPRUSU")
    md_chains = md_chains_from_tab(tab)
    md_res = pick_md_chain(md_chains, a.md_chain, "MD topolojisi", say=info)
    one = md_res[0].chain if len(md_chains) > 1 else None
    bridges, report = build_bridges(md_res, a.ref, names, refch, a.min_identity, say=info, md_chain=one)
    for nm, pct, _ in report:
        if pct < a.min_identity:
            warn("referans '%s' ile dizi ozdesligi dusuk (%%%.0f); numara cevirisi guvenilmez." % (nm, pct))
    write_bridge_table(md_res, bridges, names, "%s_residue_bridge.csv" % a.out, say=info)
    if a.check:
        bad = run_check(md_res, bridges, names, a.check, a.check_ref, say=info)
        if bad:
            warn("--check listesinde %d kalinti tutmadi; referans numaralari aktif bolgede kaymis olabilir. "
                 "%s_residue_bridge.csv dosyasini incele." % (bad, a.out))
    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("HATA: --main-ref '%s' referanslar arasinda yok." % anm)
    info("Etiketler '%s' numaralandirmasina gore yazildi (bicim '%s'%s)."
         % (anm, a.label, ", tek harfli" if a.short else ""))
    lab = make_labeler(bridges[anm], a.label, a.short)
    for path in out_files:
        if os.path.isfile(path):
            enrich_table(path, bridges, names, a.out, lab, dst=path)
    return lab


def cmd_md(a):
    if _MD_IMPORT_ERROR is not None:
        sys.exit("HATA: md komutu icin MDAnalysis, ProLIF, RDKit, numpy ve pandas gerekli (%s).\n"
                 "      conda activate prolif   ya da   pip install prolif MDAnalysis rdkit matplotlib pandas"
                 % _MD_IMPORT_ERROR)
    if a.criteria != "both":
        a.primary = a.criteria
    if a.plip and not a.docked:
        sys.exit("HATA: --plip yalnizca --docked ile birlikte kullanilir (PLIP raporu docked dosyanin numaralariyla eslenir)")
    if a.ref:
        for pth in a.ref:
            if not os.path.isfile(pth):
                sys.exit("HATA: referans dosyasi bulunamadi: %s" % pth)
    u, pdb_no, src = load_universe(a.top, a.traj)
    ref_chains = None
    if a.numbering:
        pdb_no, ref_chains = apply_numbering_pdb(u, pdb_no, a.numbering)
        src = f"referans PDB ({a.numbering})"
    prot_all, lig = select_groups(u, a)
    tab = build_residue_table(u, pdb_no, ref_chains, prot_all)
    crits = ["prolif", "plip"] if a.criteria == "both" else [a.criteria]
    primary = a.primary
    crit_list = interaction_list(a.criteria)

    idx = frame_indices(u, a.begin, a.end, a.step)
    u.trajectory[idx[0]]
    ensure_bonds(u, prot_all, lig)
    prot = pocket_selection(u, prot_all, lig, a.cutoff)
    pr = tab[tab["protein"]]
    info(f"Sistem: {len(u.atoms)} atom, {len(u.trajectory)} kare; protein {prot_all.residues.n_residues} kalinti "
         f"({pr['label'].iloc[0]} ... {pr['label'].iloc[-1]}), cep secimi {prot.residues.n_residues} kalinti")
    info(f"Kalinti numaralari: {src}" + (f"; ProLIF ic numaralari sirali ({pr['seq_no'].iloc[0]}-{pr['seq_no'].iloc[-1]})"
                                        if not np.array_equal(pr["seq_no"], pr["pdb_no"]) else ""))
    label2res, chem = chemistry_check(u, lig, prot, tab)
    times_ns, qc = geometry_qc(u, idx, lig, prot, prot_all, a.begin, a.end)
    info(f"Analiz edilen kare: {len(idx)}  ({times_ns[0]:.2f}-{times_ns[-1]:.2f} ns)")

    dock = None
    if a.docked:
        u.trajectory[idx[0]]
        dock = prepare_docked(u, a, prot_all, lig, tab, chem, crit_list, idx)
        u.trajectory[idx[0]]    # docked koordinatlari birak, trajektoriye don
    else:
        warn("--docked verilmedi: yalnizca MD doluluklari hesaplaniyor, docked pozla karsilastirma yok.")

    df = run_fingerprint(u.trajectory[idx], lig, prot, crit_list, a.jobs, label2res, len(idx))
    pcol = f"doluluk_{primary}_%"
    extra = [f"Geometri kontrolu: kirik ligand {qc['kirik_ligand']}, kirik protein {qc['kirik_protein']}, "
             f"temassiz {qc['temassiz']}, cep disi {qc['cep_disi']} kare (toplam {len(idx)})"]

    extra_keys = set()
    pkeys = None
    if dock is not None:
        extra_keys |= {(r, t) for r, t, _ in dock["seen"]}
        if a.plip:
            lig_names = {str(x).upper() for x in lig.residues.resnames}
            plip, site_tag = read_plip(a.plip, a.plip_hetid, lig_names)
            info(f"PLIP raporu: baglanma bolgesi {site_tag}, {len(plip)} farkli etkilesim")
            pkeys = plip_keys(plip, dock, tab)
            if pkeys is not None:
                have = {(r, t) for r, t, _ in df.columns} | extra_keys
                for ri, kinds in pkeys:
                    if not any((ri, t) in have for t in kinds):
                        extra_keys.add((ri, kinds[0]))
    occ = occupancy_table(df, tab, crits, primary, extra_keys)

    ts = pd.DataFrame({f"{tab.loc[r, 'label']}|{t}|{c}": df[(r, t, c)].to_numpy() for r, t, c in df.columns})
    ts.insert(0, "zaman_ns", times_ns)
    ts.insert(0, "kare", idx)

    if dock is not None:
        occ = add_docked_columns(occ, dock, crits, primary, a.threshold)
        if pkeys is not None:
            pset = {(ri, t) for ri, kinds in pkeys for t in kinds}
            occ.insert(list(occ.columns).index("durum"), "PLIP_raporunda",
                       ["evet" if (r, t) in pset else "hayir" for r, t in zip(occ["resindex"], occ["etkilesim"])])
            salt = {ri for ri, kinds in pkeys if set(kinds) & {"Anionic", "Cationic"}}
            for i in occ.index:
                if (occ.loc[i, "resindex"] in salt and occ.loc[i, "etkilesim"] in ("HBDonor", "HBAcceptor")
                        and occ.loc[i, "PLIP_raporunda"] == "hayir"):
                    occ.loc[i, "not"] = "; ".join(x for x in (occ.loc[i, "not"], "PLIP bu H-bagini tuz koprusunun "
                                                              "parcasi sayar, ayrica yazmaz") if x)
        rec, tan, n_dk = docked_similarity(df, dock, primary)
        if rec is not None:
            ts.insert(2, "tanimoto_docked", np.round(tan, 3))
            ts.insert(2, "docked_korunan_oran", np.round(rec, 3))
        dcol = f"docked_{primary}"
        in_d = occ[dcol] == "evet"
        new = (occ[dcol] == "hayir") & (occ[pcol] >= a.threshold)
        other_d = pd.Series(False, index=occ.index)
        for c in crits:
            other_d |= occ[f"docked_{c}"] == "evet"
        if "PLIP_raporunda" in occ.columns:
            other_d |= occ["PLIP_raporunda"] == "evet"
        unk = (occ[dcol] == "bilinmiyor") & (occ[pcol] >= 10)
        cmp_df = occ[in_d | new | other_d | unk].copy()
        cmp_df["_o"] = np.where(cmp_df[dcol] == "evet", 0, np.where(cmp_df[pcol] >= a.threshold, 1, 2))
        cmp_df = cmp_df.sort_values(["_o", pcol], ascending=[True, False]).drop(columns=["_o"])
        show_cols = (["kalinti", "etkilesim"] + [f"docked_{c}" for c in crits]
                     + (["PLIP_raporunda"] if "PLIP_raporunda" in occ.columns else [])
                     + [f"doluluk_{c}_%" for c in crits] + ["ilk_yari_%", "ikinci_yari_%", "durum"])
        cmp_df[show_cols + ["not"]].to_csv(f"{a.out}_docked_comparison.csv", index=False, float_format="%.1f")

        print(f"\nDocked pozdaki etkilesimlerin MD'deki durumu (birincil olcut: {primary}):")
        print(cmp_df[cmp_df[dcol] == "evet"][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        if new.any():
            print(f"\nDocked pozda olmayan ama MD'de >= %{a.threshold:.0f} gorulen etkilesimler:")
            print(occ[new][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        if unk.any():
            print("\nDocked pozda degerlendirilemeyen kalintilarla MD'de >= %10 gorulen etkilesimler:")
            print(occ[unk][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        for _, r in cmp_df.iterrows():
            if r["not"]:
                print(f"  * {r['kalinti']} {r['etkilesim']}: {r['not']}")
        # yonu belirsiz hidroksil-hidroksil bagi iki satirdir ama tek etkilesimdir
        one = in_d & ~pd.Series([(r, primary) in dock["ambig"] and t == "HBAcceptor"
                                 for r, t in zip(occ["resindex"], occ["etkilesim"])], index=occ.index)
        counts = occ.loc[one, "durum"].value_counts()
        summ = (f"Docked pozdaki {int(one.sum())} etkilesim ('{primary}'): "
                + (", ".join(f"{k} {v}" for k, v in counts.items()) or "yok")
                + f"; MD'de yeni {int(new.sum())}")
        if rec is not None and n_dk:
            half = len(rec) // 2
            summ += (f". Kare basina korunan docked etkilesim orani: ortalama %{100 * np.mean(rec):.0f} "
                     f"(ilk yari %{100 * np.mean(rec[:half]) if half else float('nan'):.0f}, ikinci yari "
                     f"%{100 * np.mean(rec[half:]):.0f}); docked parmak iziyle Tanimoto ortalama {np.nanmean(tan):.2f}")
        info("")
        info(summ)
        if pkeys is not None:
            dk_any = {(r, t) for r, t, c in dock["seen"] if c == "plip"} if "plip" in crits else \
                {(r, t) for r, t, c in dock["seen"]}
            pl_hit = sum(1 for ri, kinds in pkeys if any((ri, t) in dk_any for t in kinds))
            s2 = (f"PLIP capraz kontrolu (ayni docked yapi): PLIP'in {len(pkeys)} etkilesiminden {pl_hit} tanesini "
                  f"ProLIF de goruyor ('{'plip' if 'plip' in crits else primary}' olcutleri)")
            info(s2)
    else:
        print("\nEn sik etkilesimler:")
        print(occ.head(15)[["kalinti", "etkilesim"] + [f"doluluk_{c}_%" for c in crits]
                           + ["ilk_yari_%", "ikinci_yari_%"]].to_string(index=False, float_format=lambda x: f"{x:.1f}"))

    ts.to_csv(f"{a.out}_time_series.csv", index=False)
    occ.drop(columns=["resindex"]).to_csv(f"{a.out}_occupancy.csv", index=False, float_format="%.1f")

    out_files = [f"{a.out}_occupancy.csv"] + ([f"{a.out}_docked_comparison.csv"] if dock is not None else [])
    lab = md_bridge_step(a, tab, out_files)
    print("")
    plot_barcode(f"{a.out}_time_series.csv", f"{a.out}_occupancy.csv", lab, a.out, primary,
                 a.figure_min_occupancy, **figure_kwargs(a))
    write_log(a, f"{a.out}_log.txt", crits, primary, extra, dock)
    print(f"\nYazildi: {a.out}_occupancy.csv, {a.out}_time_series.csv, {a.out}_interactions.pdf/.svg/.png/.tiff, "
          f"{a.out}_log.txt"
          + (f", {a.out}_docked_comparison.csv, {dock['pdb']}" if dock is not None else "")
          + (f", {a.out}_residue_bridge.csv" if a.ref else ""))
    if WARNINGS:
        print(f"\n{len(WARNINGS)} UYARI var; sonuclari kullanmadan once {a.out}_log.txt dosyasindaki listeyi oku.")
    else:
        print("\nUyari yok.")


# ======================================================================================
# Argumanlar
# ======================================================================================
def _fig_parent():
    p = argparse.ArgumentParser(add_help=False)
    g = p.add_argument_group("figure ve etiketler")
    g.add_argument("--label", choices=["ref", "ref_md", "md_ref"], default="ref",
                   help="label bicimi: ref=ARG292, ref_md=ARG292 (ARG212), md_ref=ARG212 (ARG292). "
                        "--ref yoksa her zaman MD numarasi")
    g.add_argument("--short", action="store_true", help="tek harfli gosterim (ARG292 yerine R292)")
    g.add_argument("--figure-min-occupancy", type=float, default=10.0,
                   help="sekle alinacak en dusuk doluluk %% (docked'da olanlar her halukarda girer; varsayilan 10)")
    g.add_argument("--figure-width", type=float, default=17.0,
                   help="figure genisligi cm (tek sutun ~8.5, cift sutun ~17; varsayilan 17)")
    g.add_argument("--figure-colour", choices=["tip", "siyah"], default="tip",
                   help="tip=etkilesim tipine gore renkli (varsayilan), siyah=siyah-beyaz")
    g.add_argument("--figure-order", choices=["doluluk", "kalinti"], default="doluluk",
                   help="satir sirasi: doluluga gore (varsayilan) ya da kalinti numarasina gore")
    g.add_argument("--figure-dpi", type=int, default=600, help="PNG/TIFF cozunurlugu (varsayilan 600)")
    g.add_argument("--figure-font", default="Arial", help="yazi tipi (varsayilan Arial)")
    g.add_argument("--figure-fontsize", type=float, default=7.0, help="yazi boyutu pt (varsayilan 7)")
    g.add_argument("--figure-no-occupancy", action="store_true", help="sagdaki doluluk cubugunu cizme")
    g.add_argument("--figure-raw-name", action="store_true",
                   help="ProLIF tip adlarini oldugu gibi yaz (HBAcceptor, Anionic ...)")
    return p


def _ref_parent(required):
    p = argparse.ArgumentParser(add_help=False)
    g = p.add_argument_group("referans numaralandirmasi")
    g.add_argument("--ref", nargs="+", required=required, default=[] if not required else None,
                   help="referans kristal PDB(ler), RCSB'den indirilen ham dosya" +
                        ("" if required else " (verilmezse MD numaralari kullanilir)"))
    g.add_argument("--ref-name", nargs="+", default=None,
                   help="her referans icin short ad, or. N2 (varsayilan: dosya adi)")
    g.add_argument("--ref-chain", nargs="+", default=None,
                   help="her referans icin zincir (varsayilan: en iyi hizalanan)")
    g.add_argument("--md-chain", default=None, help="MD'de kullanilacak protein zinciri (varsayilan: en uzun)")
    g.add_argument("--check", nargs="*", default=[],
                   help="referans numaralandirmasinda beklenen kalintilar, or. R118 D151 R292 R371 Y406")
    g.add_argument("--check-ref", default=None, help="--check hangi referansa gore (varsayilan: ilk)")
    g.add_argument("--main-ref", default=None,
                   help="etiketler ve 'kalinti_ref' sutunu icin referans (varsayilan: ilk)")
    g.add_argument("--min-identity", type=float, default=25.0,
                   help="bu yuzdenin altinda hizalama guvenilmez sayilir (varsayilan 25)")
    return p


def build_parser():
    top = argparse.ArgumentParser(prog="interaction_analysis.py", description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = top.add_subparsers(dest="command", metavar="{md,ref}")

    m = sub.add_parser("md", parents=[_ref_parent(False), _fig_parent()],
                       help="MD analizi (+ istege bagli referans numaralari ve makale sekli)",
                       description="Trajektoriden etkilesim doluluklarini hesaplar, docked pozla karsilastirir; "
                                   "--ref verilirse numaralari referans yapiya cevirir; makale seklini cizer.")
    g = m.add_argument_group("MD girdileri")
    g.add_argument("-s", "--top", required=True, help="topoloji: .tpr (onerilir) veya bag bilgili (-conect) .pdb")
    g.add_argument("-f", "--traj", required=True, help="trajektori (.xtc), PBC duzeltilmis, topolojiyle ayni atomlar")
    lg = g.add_mutually_exclusive_group(required=True)
    lg.add_argument("-l", "--ligand", help="ligandin MD'deki kalinti adi (or. LIG, UNL, MOL)")
    lg.add_argument("--ligand-sel", help="ligand icin MDAnalysis secimi (or. 'resname LIG and resid 301')")
    g.add_argument("--numbering", default=None,
                   help="kalinti numaralari/zincirleri icin PDB (topolojiyle ayni atomlar); .tpr icin gerekmez")
    g = m.add_argument_group("docked poz ve PLIP")
    g.add_argument("--docked", default=None,
                   help="docked kompleks (protein + ligand): PLIP'e verilen PDB ya da MD'nin baslangic yapisi")
    g.add_argument("--docked-ligand-sel", default=None,
                   help="docked dosyada ligand secimi (or. 'resname UNL'); verilmezse otomatik bulunur")
    g.add_argument("--oh-fixed", action="store_true",
                   help="docked pozda serbest donen -OH/-SH/-NH3+ hidrojenleri icin rotamer taramasi yapma (onerilmez)")
    g.add_argument("--plip", default=None, help="(istege bagli) --docked dosyasi icin PLIP report.xml")
    g.add_argument("--plip-hetid", default=None, help="PLIP raporundaki baglanma bolgesi: HETID veya HETID:ZINCIR:NUMARA")
    g = m.add_argument_group("analiz")
    g.add_argument("--begin", type=float, default=0.0, help="analiz baslangici, ns")
    g.add_argument("--end", type=float, default=None, help="analiz bitisi, ns")
    g.add_argument("--step", type=int, default=10, help="her N karede bir analiz et (varsayilan 10)")
    g.add_argument("--cutoff", type=float, default=20.0, help="ligand cevresinde alinacak protein yaricapi, A")
    g.add_argument("--threshold", type=float, default=30.0, help="'korunuyor' esigi, %% (varsayilan 30)")
    g.add_argument("--criteria", choices=["both", "plip", "prolif"], default="both",
                   help="hangi olcut seti hesaplansin (varsayilan: ikisi de)")
    g.add_argument("--primary", choices=["prolif", "plip"], default="prolif",
                   help="'durum' sutunu ve figure icin birincil olcut (varsayilan: prolif)")
    g.add_argument("--jobs", type=int, default=None, help="islemci sayisi (varsayilan: otomatik)")
    m.add_argument("-o", "--out", default="etkilesim", help="cikti on eki")

    r = sub.add_parser("ref", parents=[_ref_parent(True), _fig_parent()],
                       help="mevcut tablolardan numara koprusu ve figure (MD'yi yeniden hesaplamaz)",
                       description="md komutunun yazdigi tablolari referans numaralandirmasina cevirir ve "
                                   "sekli yeniden cizer. Yalnizca Python + matplotlib gerekir.")
    g = r.add_argument_group("girdiler")
    g.add_argument("--md", required=True,
                   help="MD sisteminin PDB'si; numaralari tablolardakiyle AYNI olmali (md komutuna -s ile verdigin PDB)")
    g.add_argument("--table", nargs="*", default=[],
                   help="ref numarasi eklenecek CSV tablolari (*_occupancy.csv, *_docked_comparison.csv)")
    g.add_argument("--time-series", nargs="*", default=[], help="*_time_series.csv (figure icin gerekli)")
    g.add_argument("--figure", action="store_true", help="sekli ciz (--time-series ve doluluk tablosu gerekir)")
    g.add_argument("--figure-primary", choices=["prolif", "plip"], default="prolif",
                   help="sekilde kullanilacak olcut seti (varsayilan: prolif)")
    r.add_argument("-o", "--out", default="kopru", help="cikti on eki")
    return top


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    if not argv:
        parser.print_help()
        sys.exit(0)
    # command adi yazilmadiysa eski interaction_occupancy_docked.py kullanimi: md
    if argv[0] not in ("md", "ref", "-h", "--help"):
        argv = ["md"] + argv
    a = parser.parse_args(argv)
    if a.command == "ref":
        cmd_ref(a)
    else:
        cmd_md(a)


if __name__ == "__main__":
    main()
