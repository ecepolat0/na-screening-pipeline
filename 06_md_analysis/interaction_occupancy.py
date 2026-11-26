#!/usr/bin/env python3
"""
MD boyunca protein-ligand etkilesim dolulugu ve PLIP ile karsilastirma (surum 2).

Kurulum:
    pip install prolif MDAnalysis rdkit matplotlib pandas

Onerilen is akisi:
    1) PLIP'e verilecek kareyi bu betikle yaz (numaralar, zincirler, HETATM, HIS adlari duzgun olur):
         python interaction_occupancy.py -s prot_lig.tpr -f fit.xtc -l LIG --write-frame 85.0 -o kompleks1
    2) O PDB uzerinde PLIP calistir:
         plip -f kompleks1_frame.pdb -x -o plip_out
    3) Karsilastir:
         python interaction_occupancy.py -s prot_lig.tpr -f fit.xtc -l LIG --begin 20 --step 10 \
             --plip plip_out/kompleks1_kare_report.xml --plip-pdb kompleks1_frame.pdb -o kompleks1

Iki olcut seti ayni anda hesaplanir:
    plip    PLIP'in esikleri ve hidrofobik atom tanimi (PLIP baglari bununla izlenir)
    prolif  ProLIF varsayilanlari (daha siki H-bagi/iyonik olcutleri)

Ciktilar (-o on ekiyle):
    *_plip_comparison.csv  PLIP'teki her etkilesimin MD'deki durumu
    *_occupancy.csv             MD'de gorulen tum etkilesimler, iki olcut icin doluluk yuzdesi
    *_time_series.csv        kare kare var/yok tablosu
    *_interactions.pdf / .png    zaman boyunca etkilesim seridi
    *_log.txt                 kullanilan parametreler, olcutler, kontroller ve tum uyarilar

Betik neleri kendisi duzeltir, neleri duzeltemez:  *_log.txt dosyasinin sonundaki
"SINIRLAR" bolumune bak.
"""
import argparse
import collections
import string
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
import prolif as plf
from rdkit import Chem

# --------------------------------------------------------------------------------------
# Olcutler
# --------------------------------------------------------------------------------------
BASE_TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic",
              "CationPi", "PiCation", "XBDonor", "XBAcceptor"]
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


# --------------------------------------------------------------------------------------
# Arguman
# --------------------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-s", "--top", required=True, help="topoloji: .tpr (onerilir) veya hidrojenli .pdb")
    p.add_argument("-f", "--traj", required=True, help="trajektori (.xtc), PBC duzeltilmis, topolojiyle ayni atomlar")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("-l", "--ligand", help="ligandin kalinti adi (or. LIG, UNL, MOL)")
    g.add_argument("--ligand-sel", help="ligand icin MDAnalysis secimi (or. 'resname LIG and resid 301')")
    p.add_argument("--begin", type=float, default=0.0, help="analiz baslangici, ns")
    p.add_argument("--end", type=float, default=None, help="analiz bitisi, ns")
    p.add_argument("--step", type=int, default=10, help="her N karede bir analiz et")
    p.add_argument("--cutoff", type=float, default=20.0, help="ligand cevresinde alinacak protein yaricapi, A")
    p.add_argument("--threshold", type=float, default=30.0, help="'korunuyor' esigi, %%")
    p.add_argument("--criteria", choices=["both", "plip", "prolif"], default="both",
                   help="hangi olcut seti hesaplansin (varsayilan: ikisi de)")
    p.add_argument("--numbering", default=None,
                   help="kalinti numaralari/zincirleri icin referans PDB (topolojiyle ayni atomlar); "
                        ".tpr icin gerekmez, numaralar tpr'den okunur")
    p.add_argument("--plip", default=None, help="PLIP report.xml")
    p.add_argument("--plip-hetid", default=None,
                   help="PLIP raporundaki baglanma bolgesi: HETID veya HETID:ZINCIR:NUMARA")
    p.add_argument("--plip-pdb", default=None,
                   help="PLIP'e verilen yapi (MD'den alinmis kare). Verilirse ayni yapida ProLIF'in "
                        "PLIP baglarini gorup gormedigi sinanir (tanim farki kontrolu)")
    p.add_argument("--offset", type=int, default=0, help="MD kalinti no = PLIP kalinti no + offset")
    p.add_argument("--write-frame", type=float, default=None, metavar="NS",
                   help="verilen zamana en yakin kareyi PLIP'e uygun PDB olarak yaz ve cik")
    p.add_argument("-o", "--out", default="etkilesim", help="cikti on eki")
    p.add_argument("--jobs", type=int, default=None, help="islemci sayisi (varsayilan: otomatik)")
    return p.parse_args()


# --------------------------------------------------------------------------------------
# Yukleme ve numaralandirma
# --------------------------------------------------------------------------------------
def load_universe(top, traj):
    """Topolojiyi yukler. .tpr ise PDB kalinti numaralarini da yakalar.

    MDAnalysis .tpr okurken kalinti numaralarini (resinfo.nr) atar ve 1'den baslayan sirali
    numara verir; bu yuzden PLIP/PDB numaralariyla eslesmez. Burada MDAnalysis'in kendi
    okuyucusu calisirken okunan tam sayilar izlenerek gercek numaralar alinir.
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
            warn("tpr'den PDB kalinti numaralari okunamadi; numaralar 1'den baslayan sirali numaralar. "
                 "PLIP ile eslesmesi icin --numbering ile gmx'in yazdigi bir PDB ver.")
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
             "zincirler ayni numaralari tasiyor ve zincir bilgisi yok. Etiketlere '~sira no' eklendi; "
             "PLIP eslesmesi bu kalintilarda liganda yakinliga gore yapilacak.")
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


def chemistry_check(u, lig, prot, tab):
    """RDKit'in topolojiden cikardigi bag mertebesi/yuk dogru mu? Parsiyel yuk toplamiyla karsilastir."""
    lm = plf.Molecule.from_mda(lig)
    pm = plf.Molecule.from_mda(prot)
    if len(pm.residues) != prot.residues.n_residues:
        die(f"ProLIF {prot.residues.n_residues} kalinti yerine {len(pm.residues)} kalinti goruyor: ayni ad+numara+zincire "
            "sahip kalintilar birlesmis. Topolojide zincir bilgisi olmali (.tpr kullan).")
    label2res = {}
    for rid, r in pm.residues.items():
        idx = prot.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        label2res[str(rid)] = int(u.atoms[idx].resindex)

    smiles = Chem.MolToSmiles(Chem.RemoveHs(lm))
    lig_formal = sum(at.GetFormalCharge() for at in lm.GetAtoms())
    n_arom = sum(1 for ring in lm.GetRingInfo().AtomRings() if all(lm.GetAtomWithIdx(i).GetIsAromatic() for i in ring))
    cat, ani = _I.Cationic().lig_pattern, _I.Cationic().prot_pattern
    chem = {"lm": lm, "pm": pm, "cat": cat, "ani": ani,
            "lig_cation": lm.HasSubstructMatch(cat), "lig_anion": lm.HasSubstructMatch(ani)}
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
        chem["charge_checked"] = True
    else:
        warn("topolojide parsiyel yuk yok (PDB); yuk/bag mertebesi cikarimi dogrulanamadi. .tpr kullanirsan dogrulanir.")
        chem["charge_checked"] = False
    return label2res, chem, {"smiles": smiles, "formal": lig_formal, "n_arom": n_arom}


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
# Parmak izi
# --------------------------------------------------------------------------------------
def interaction_list(criteria):
    out = []
    if criteria in ("both", "plip"):
        out += [t + "PLIP" for t in BASE_TYPES]
    if criteria in ("both", "prolif"):
        out += list(BASE_TYPES)
    return out


def run_fingerprint(traj, lig, prot, criteria, jobs, label2res, n_expected):
    fp = plf.Fingerprint(interaction_list(criteria), vicinity_cutoff=7.0)
    fp.run(traj, lig, prot, n_jobs=jobs, progress=False)
    df = fp.to_dataframe()
    if df.empty:
        die("hic etkilesim bulunamadi. Ligand secimini ve PBC duzeltmesini check et.")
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


def occupancy_table(df, tab, primary):
    n = len(df)
    half = n // 2
    keys = sorted({(r, t) for r, t, _ in df.columns})
    rows = []
    for r, t in keys:
        row = {"resindex": r, "kalinti": tab.loc[r, "label"], "kalinti_adi": tab.loc[r, "resname"],
               "kalinti_no": int(tab.loc[r, "pdb_no"]), "zincir": tab.loc[r, "chain"], "etkilesim": t}
        for crit in ("plip", "prolif"):
            if (r, t, crit) in df.columns:
                row[f"doluluk_{crit}_%"] = 100.0 * df[(r, t, crit)].mean()
            elif crit in set(df.columns.get_level_values("olcut")):
                row[f"doluluk_{crit}_%"] = 0.0
        col = df[(r, t, primary)] if (r, t, primary) in df.columns else pd.Series(np.zeros(n, dtype=bool))
        row["ilk_yari_%"] = 100.0 * col.iloc[:half].mean() if half else np.nan
        row["ikinci_yari_%"] = 100.0 * col.iloc[half:].mean()
        rows.append(row)
    occ = pd.DataFrame(rows)
    return occ.sort_values(f"doluluk_{primary}_%", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------------------
# PLIP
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
        bsres = []
        for b in s.findall(".//bs_residue"):
            txt = (b.text or "").strip()
            k = len(txt)
            while k > 0 and not (txt[k - 1].isdigit()):
                k -= 1
            try:
                bsres.append((int(txt[:k]), txt[k:], b.attrib.get("aa", "")))
            except ValueError:
                pass
        sites.append({"hetid": ident.get("hetid", ""), "chain": ident.get("chain", ""),
                      "position": ident.get("position", ""), "smiles": ident.get("smiles", ""),
                      "inter": inter, "bsres": bsres})
    if not sites:
        die("PLIP XML dosyasinda <bindingsite> yok. Dogru dosya mi (report.xml)?")

    def tag(s):
        return f"{s['hetid']}:{s['chain']}:{s['position']}"
    fake = [s for s in sites if norm_res(s["hetid"]) in STD_AA or s["hetid"].upper() in ("ACE", "NME", "NMA", "NH2")]
    if fake:
        cnt = collections.Counter(s["hetid"] for s in fake)
        warn("PLIP " + ", ".join(f"{v} adet {k}" for k, v in cnt.items()) + " kalintisini LIGAND saymis (standart disi ad). "
             "Bu kalintilar PLIP'te protein olarak degerlendirilmedi; ligandin onlarla etkilesimleri PLIP raporunda YOK. "
             "PLIP'i --write-frame ile yazilan PDB uzerinde yeniden calistir.")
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
                info(f"PLIP baglanma bolgesi: {tag(real[0])} (adi ligand adindan farkli, tek aday oldugu icin secildi)")
    if len(pick) != 1:
        die(("PLIP raporunda secime uyan baglanma bolgesi yok." if not pick else
             f"PLIP raporunda secime uyan {len(pick)} baglanma bolgesi var.")
            + " --plip-hetid ile birini sec. Rapordakiler: " + ", ".join(f"{tag(s)} ({len(s['inter'])} etkilesim)" for s in sites))
    site = pick[0]
    others = [s for s in sites if s is not site and s not in fake and s["inter"]]
    if others:
        info("PLIP raporundaki diger baglanma bolgeleri yok sayildi: " + ", ".join(tag(s) for s in others))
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
    plip = pd.DataFrame(found)
    plip["n_temas"] = plip.groupby(["no", "name", "chain", "plip_tip", "tipler"])["no"].transform("size")
    plip = plip.drop_duplicates().reset_index(drop=True)
    return plip, site, tag(site)


def make_matcher(tab, offset, lig, u):
    prot = tab[tab["protein"]]
    by_no = collections.defaultdict(list)
    for r in prot.itertuples():
        by_no[r.pdb_no].append(r)
    lig_pos = lig.positions.copy()

    def match(no, name, chain):
        cands = by_no.get(no + offset, [])
        exact = [c for c in cands if norm_res(c.resname) == norm_res(name)]
        if not exact:
            return None
        if len(exact) > 1 and chain:
            byc = [c for c in exact if chain in (c.chain, c.mda_chain)]
            if byc:
                exact = byc
        if len(exact) > 1:
            d = [distance_array(u.residues[c.resindex].atoms.positions, lig_pos).min() for c in exact]
            exact = [exact[int(np.argmin(d))]]
            warn(f"PLIP kalintisi {name}{no}{chain} MD'de birden fazla kalintiya uyuyor; liganda en yakin olan secildi.")
        return int(exact[0].resindex)
    return match, by_no


def verify_numbering(plip, site, tab, offset, match, by_no):
    """PLIP'teki kalinti adlari MD'de ayni numarada mi? Degilse sessizce 'kayboluyor' demek yerine dur."""
    check = {(n, c, a) for n, c, a in site["bsres"]} | {(r.no, r.chain, r.name) for r in plip.itertuples()}
    check = [(n, c, a) for n, c, a in check if a]
    ok = sum(1 for n, c, a in check if any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + offset, [])))
    frac = ok / max(1, len(check))
    info(f"Numara kontrolu: PLIP'teki {len(check)} kalintidan {ok} tanesi MD'de ayni numarada ayni adla bulundu.")
    if frac >= 0.9:
        if ok < len(check):
            miss = [f"{a}{n}{c}" for n, c, a in check
                    if not any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + offset, []))]
            warn("PLIP'teki su kalintilar MD'de ayni numarada bulunamadi: " + ", ".join(sorted(miss)[:10]))
        return
    best, best_ok = None, 0
    for d in range(-3000, 3001):
        k = sum(1 for n, c, a in check if any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + d, [])))
        if k > best_ok:
            best, best_ok = d, k
    msg = (f"PLIP ile MD kalinti numaralari uyusmuyor: {len(check)} kalintidan yalnizca {ok} tanesi eslesti. "
           "Bu haliyle her PLIP bagi yanlis kalintiya bakilarak 'kayboluyor' cikardi.")
    if best is not None and best_ok >= 0.9 * len(check):
        msg += f"\n      --offset {best} ile {best_ok}/{len(check)} eslesiyor; bununla tekrar calistir."
    else:
        msg += ("\n      Tek bir kaydirma da uymuyor (en iyisi " + (f"--offset {best}: {best_ok}/{len(check)}" if best is not None else "yok")
                + "). PLIP'i --write-frame ile yazilan PDB uzerinde calistir ya da --numbering ile ayni sistemin PDB'sini ver.")
    die(msg)


def baseline_frame(u, a, lig, prot, prot_all, label2res):
    """PLIP'in analiz ettigi yapida ayni olcutlerle ProLIF ne goruyor?"""
    try:
        ref = mda.Universe(a.plip_pdb)
    except Exception as e:
        warn(f"--plip-pdb okunamadi ({e}); tanim farki kontrolu yapilmadi.")
        return None
    ag = None
    for cand in (u.atoms, prot_all | lig):
        if len(cand) == ref.atoms.n_atoms:
            ag = cand
            break
    if ag is None:
        warn(f"--plip-pdb icinde {ref.atoms.n_atoms} atom var; topolojiyle (tum sistem {u.atoms.n_atoms}, protein+ligand "
             f"{len(prot_all | lig)}) uyusmuyor. Bu, MD'den alinmis bir kare degil (or. docking pozu); "
             "tanim farki kontrolu yapilamadi.")
        return None
    same = np.mean(np.char.strip(ref.atoms.names.astype(str)) == np.char.strip(ag.names.astype(str)))
    if same < 0.95:
        warn(f"--plip-pdb atom adlari topolojiyle uyusmuyor (%{100*same:.0f} ayni); tanim farki kontrolu yapilmadi.")
        return None
    from MDAnalysis.coordinates.memory import MemoryReader
    ub = mda.Merge(ag)
    ub.load_new(ref.atoms.positions[None, :, :].copy(), format=MemoryReader)
    pos = {int(i): k for k, i in enumerate(ag.indices)}
    lig_b = ub.atoms[[pos[int(i)] for i in lig.indices]]
    prot_b = ub.atoms[[pos[int(i)] for i in prot.indices]]
    # Merge kalinti/atom sirasini korur; etiketler ana evrendekiyle ayni
    lab_b = {}
    pm = plf.Molecule.from_mda(prot_b)
    for rid, r in pm.residues.items():
        k = prot_b.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        lab_b[str(rid)] = int(u.atoms[int(ag.indices[k])].resindex)
    fp = plf.Fingerprint(interaction_list(a.criteria), vicinity_cutoff=7.0)
    fp.run(ub.trajectory[[0]], lig_b, prot_b, n_jobs=1, progress=False)
    df = fp.to_dataframe()
    seen = set()
    if not df.empty:
        df = df.T.groupby(level=["protein", "interaction"]).any().T
        for (lab, kind), v in df.iloc[0].items():
            if v:
                crit = "plip" if kind.endswith("PLIP") else "prolif"
                seen.add((lab_b[str(lab)], kind[:-4] if crit == "plip" else kind, crit))
    return seen


def compare_with_plip(plip, occ, tab, match, threshold, primary, chem, baseline, u, prot):
    pcol = f"doluluk_{primary}_%"
    other_crit = "prolif" if primary == "plip" else "plip"
    ocol = f"doluluk_{other_crit}_%"
    out, keys = [], set()
    res_formal_cache = {}

    def residue_has(resindex, pattern):
        key = (resindex, id(pattern))
        if key not in res_formal_cache:
            hit = False
            for rid, r in chem["pm"].residues.items():
                idx = prot.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
                if int(u.atoms[idx].resindex) == resindex:
                    hit = r.HasSubstructMatch(pattern)
                    break
            res_formal_cache[key] = hit
        return res_formal_cache[key]

    for r in plip.itertuples():
        row = {"PLIP_kalinti": f"{r.name}{r.no}{r.chain}", "PLIP_tip": r.plip_tip, "PLIP_temas_sayisi": r.n_temas,
               "MD_kalinti": "", "MD_etkilesim": "", pcol: np.nan}
        if ocol in occ.columns:
            row[ocol] = np.nan
        row.update({"ilk_yari_%": np.nan, "ikinci_yari_%": np.nan, "PLIP_yapisinda_goruluyor": "",
                    "ayni_kalintida_diger": "", "durum": "", "not": ""})
        ri = match(r.no, r.name, r.chain)
        if ri is None:
            row["durum"] = "ESLESMEDI"
            row["not"] = "MD'de bu numarada bu adla kalinti yok; numaralandirmayi check et"
            out.append(row)
            continue
        row["MD_kalinti"] = tab.loc[ri, "label"]
        if not r.tipler:
            row["durum"] = "hesaplanmadi (su/metal)"
            out.append(row)
            continue
        for t in r.tipler:
            keys.add((ri, t))
        sub = occ[occ["resindex"] == ri]
        hit = sub[sub["etkilesim"].isin(r.tipler)].sort_values(pcol, ascending=False)
        other = sub[~sub["etkilesim"].isin(r.tipler)]
        row["ayni_kalintida_diger"] = "; ".join(f"{k} {o:.0f}%" for k, o in zip(other["etkilesim"], other[pcol]) if o >= 10)
        if hit.empty:
            best_t, occv = r.tipler[0], 0.0
            row.update({pcol: 0.0, "ilk_yari_%": 0.0, "ikinci_yari_%": 0.0})
            if ocol in occ.columns:
                row[ocol] = 0.0
        else:
            b = hit.iloc[0]
            best_t, occv = b["etkilesim"], float(b[pcol])
            row.update({"MD_etkilesim": best_t, pcol: occv, "ilk_yari_%": b["ilk_yari_%"], "ikinci_yari_%": b["ikinci_yari_%"]})
            if ocol in occ.columns:
                row[ocol] = float(hit[ocol].max())
        row["durum"] = "korunuyor" if occv >= threshold else ("zayif/gecici" if occv >= 10 else "kayboluyor")
        notes = []
        # PLIP'in yuk varsayimi MD topolojisinde karsilik buluyor mu?
        if r.plip_tip in ("salt_bridge", "pi_cation_interaction") and occv < threshold:
            need = []
            for t in r.tipler:
                if t in ("Cationic", "CationPi"):
                    need.append(("ligandda katyon", chem["lig_cation"]))
                if t == "Anionic":
                    need.append(("ligandda anyon", chem["lig_anion"]))
                if t == "Cationic":
                    need.append(("kalintida anyon", residue_has(ri, chem["ani"])))
                if t in ("Anionic", "PiCation"):
                    need.append(("kalintida katyon", residue_has(ri, chem["cat"])))
            missing = [n for n, okk in need if not okk]
            if missing and len(missing) == len(need) or any(not okk for _, okk in need):
                notes.append("MD topolojisinde " + " ve ".join(sorted(set(missing))) + " yok: PLIP bu grubu yuklu VARSAYIYOR "
                             "(or. tersiyer amin, histidin, karboksilik asit), MD'deki protonasyon farkli")
                if occv < 10:
                    row["durum"] = "tanim farki (yuk)"
        if baseline is not None:
            seen = any((ri, t, primary) in baseline for t in r.tipler)
            row["PLIP_yapisinda_goruluyor"] = "evet" if seen else "hayir"
            if not seen:
                notes.append("ProLIF bu etkilesimi PLIP'in analiz ettigi yapida da gormuyor: iki aracin tanim farki")
                if row["durum"] in ("kayboluyor", "zayif/gecici"):
                    row["durum"] = "tanim farki"
        if ocol in occ.columns and primary == "plip" and row["durum"] == "korunuyor" and row[ocol] < 10:
            notes.append("yalnizca PLIP'in genis olcutuyle var; siki olcutle (ProLIF) neredeyse hic yok: zayif temas")
        row["not"] = "; ".join(notes)
        out.append(row)
    return pd.DataFrame(out), keys


# --------------------------------------------------------------------------------------
# Cikti
# --------------------------------------------------------------------------------------
def plot_barcode(df, times_ns, occ, tab, out, primary, min_occ=10.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pcol = f"doluluk_{primary}_%"
    keep = occ[occ[pcol] >= min_occ]
    if keep.empty:
        keep = occ.head(10)
    rows, labels = [], []
    for r in keep.itertuples():
        key = (r.resindex, r.etkilesim, primary)
        if key in df.columns:
            rows.append(df[key].to_numpy())
            labels.append(f"{r.kalinti}  {r.etkilesim}  ({getattr(r, '_' + str(list(occ.columns).index(pcol) + 1)):.0f}%)")
    data = np.array(rows, dtype=float)
    cm = 1 / 2.54
    fig, ax = plt.subplots(figsize=(16 * cm, max(4, 0.55 * len(rows) + 2) * cm))
    # kareler esit aralikli olmayabilir: her kareyi kendi zamanina ciz
    edges = np.concatenate([[times_ns[0]], (times_ns[1:] + times_ns[:-1]) / 2, [times_ns[-1]]]) if len(times_ns) > 1 \
        else np.array([times_ns[0] - 0.5, times_ns[0] + 0.5])
    ax.pcolormesh(edges, np.arange(len(rows) + 1), data, cmap="Greys", vmin=0, vmax=1, shading="flat")
    ax.set_ylim(len(rows), 0)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("Time (ns)", fontsize=8)
    ax.tick_params(axis="x", labelsize=7)
    for y in range(1, len(rows)):
        ax.axhline(y, color="white", lw=0.5)
    fig.tight_layout()
    fig.savefig(f"{out}_interactions.pdf")
    fig.savefig(f"{out}_interactions.png", dpi=300)
    plt.close(fig)


def write_plip_pdb(u, a, lig, prot_all, tab):
    """Verilen zamana en yakin kareyi PLIP'in dogru okuyacagi bicimde yazar."""
    n = len(u.trajectory)
    t0, dt = u.trajectory[0].time, (u.trajectory.dt if n > 1 else 1.0)
    i = int(np.clip(round((a.write_frame * 1000.0 - t0) / dt), 0, n - 1))
    ts = u.trajectory[i]
    sel = prot_all | lig
    dropped = len(u.atoms) - len(sel)
    new = mda.Merge(sel)
    old_res = [u.residues[r] for r in sel.residues.resindices]
    lig_res = set(lig.residues.resindices)
    prot_letters = set(tab.loc[tab["protein"], "chain"]) - {""}
    lig_letter = next(c for c in "LXYZWVUTSRQPONMKJIHGFEDCBA" if c not in prot_letters)
    resnames, resids, chain_res, rec_res = [], [], [], []
    for r in old_res:
        row = tab.loc[r.resindex]
        if r.resindex in lig_res:
            resnames.append(row["resname"][:3])
            resids.append(int(row["pdb_no"]) % 10000)
            chain_res.append(lig_letter)
            rec_res.append("HETATM")
        else:
            resnames.append(norm_res(row["resname"]) if norm_res(row["resname"]) in STD_AA else row["resname"])
            resids.append(int(row["pdb_no"]))
            chain_res.append(row["chain"] or "A")
            rec_res.append("ATOM")
    new.residues.resnames = np.array(resnames, dtype=object)
    new.residues.resids = np.array(resids)
    per_atom = new.atoms.resindices
    if hasattr(new.atoms, "chainIDs"):
        new.atoms.chainIDs = np.array(chain_res, dtype=object)[per_atom]
    else:
        new.add_TopologyAttr("chainIDs", np.array(chain_res, dtype=object)[per_atom])
    if hasattr(new.atoms, "record_types"):
        new.atoms.record_types = np.array(rec_res, dtype=object)[per_atom]
    else:
        new.add_TopologyAttr("record_types", np.array(rec_res, dtype=object)[per_atom])
    new.dimensions = ts.dimensions
    path = f"{a.out}_frame.pdb"
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        new.atoms.write(path, bonds=None)
    renamed = sorted({row for row in tab.loc[tab["protein"], "resname"] if norm_res(row) != row and norm_res(row) in STD_AA})
    print(f"Yazildi: {path}  (kare {i}, t = {ts.time/1000:.2f} ns, {len(sel)} atom)")
    print(f"  ligand: HETATM, zincir {lig_letter}; protein numaralari PDB numaralari"
          + (f"; yeniden adlandirilan kalintilar: {', '.join(renamed)} -> standart ad" if renamed else ""))
    if dropped:
        print(f"  UYARI: protein ve ligand disindaki {dropped} atom (su/iyon/kofaktor) yazilmadi; "
              "PLIP su koprusu ve metal etkilesimi gostermez.")
    print(f"Simdi:  plip -f {path} -x -o plip_out   ve sonra  --plip plip_out/..._report.xml --plip-pdb {path}")


def write_log(a, path, extra):
    lines = ["interaction_occupancy.py surum 2", f"command: {' '.join(sys.argv)}",
             f"ProLIF {plf.__version__}, MDAnalysis {mda.__version__}, RDKit {Chem.rdBase.rdkitVersion}", ""]
    lines += LOG + [""]
    for crit in ("plip", "prolif"):
        if a.criteria in ("both", crit):
            lines.append(f"Olcut seti '{crit}':")
            lines += ["  " + t for t in CRITERIA_TEXT[crit]]
    lines += ["", f"Korunma esigi: >= %{a.threshold:.0f} korunuyor, %10-{a.threshold:.0f} zayif/gecici, < %10 kayboluyor", ""]
    lines += extra + [""]
    lines.append(f"UYARILAR ({len(WARNINGS)}):")
    lines += [f"  {i + 1}. {w}" for i, w in enumerate(WARNINGS)] or ["  yok"]
    lines += ["", "SINIRLAR (betigin duzeltmedigi, yorumda dikkate alinmasi gerekenler):",
              "  - 'plip' olcut seti PLIP'in esiklerini ve hidrofobik atom tanimini kullanir ama PLIP'in aynisi degildir:",
              "    PLIP tuz koprusu kuran gruplar arasinda ayrica H-bagi bildirmez, pi-istifleyen halkalar arasindaki",
              "    hidrofobik temaslari siler, tuz koprusunde yuk merkezleri arasini olcer ve bazi gruplari (tersiyer amin,",
              "    histidin, karboksilik asit) protonasyona bakmadan yuklu sayar. H-bagi donor/akseptor atom tanimlari da farklidir.",
              "    Bu yuzden --plip-pdb ile 'PLIP_yapisinda_goruluyor' sutununu uretmek en guvenilir kontroldur.",
              "  - Karsilastirma kalinti duzeyindedir: ayni kalintiyla farkli ligand atomu ya da omurga/yan zincir",
              "    degisimi 'korunuyor' sayilir.",
              "  - Su kopruleri ve metal koordinasyonu hesaplanmaz.",
              "  - Protein olarak taninmayan kalintilar (kofaktor, standart disi amino asit) analize girmez.",
              "  - PLIP ile MD'nin protonasyon durumu farkliysa (PLIP hidrojen ekler) H-bagi yonleri farkli cikabilir."]
    open(path, "w").write("\n".join(lines) + "\n")


# --------------------------------------------------------------------------------------
def main():
    a = parse_args()
    u, pdb_no, src = load_universe(a.top, a.traj)
    ref_chains = None
    if a.numbering:
        pdb_no, ref_chains = apply_numbering_pdb(u, pdb_no, a.numbering)
        src = f"referans PDB ({a.numbering})"
    prot_all, lig = select_groups(u, a)
    tab = build_residue_table(u, pdb_no, ref_chains, prot_all)

    if a.write_frame is not None:
        write_plip_pdb(u, a, lig, prot_all, tab)
        return

    idx = frame_indices(u, a.begin, a.end, a.step)
    u.trajectory[idx[0]]
    prot = pocket_selection(u, prot_all, lig, a.cutoff)
    pr = tab[tab["protein"]]
    info(f"Sistem: {len(u.atoms)} atom, {len(u.trajectory)} kare; protein {prot_all.residues.n_residues} kalinti "
         f"({pr['label'].iloc[0]} ... {pr['label'].iloc[-1]}), cep secimi {prot.residues.n_residues} kalinti")
    info(f"Kalinti numaralari: {src}" + (f"; ProLIF ic numaralari sirali ({pr['seq_no'].iloc[0]}-{pr['seq_no'].iloc[-1]})"
                                        if not np.array_equal(pr["seq_no"], pr["pdb_no"]) else ""))
    label2res, chem, liginfo = chemistry_check(u, lig, prot, tab)
    times_ns, qc = geometry_qc(u, idx, lig, prot, prot_all, a.begin, a.end)
    info(f"Analiz edilen kare: {len(idx)}  ({times_ns[0]:.2f}-{times_ns[-1]:.2f} ns)")

    primary = "plip" if a.criteria in ("both", "plip") else "prolif"
    df = run_fingerprint(u.trajectory[idx], lig, prot, a.criteria, a.jobs, label2res, len(idx))
    occ = occupancy_table(df, tab, primary)
    pcol = f"doluluk_{primary}_%"
    extra = [f"Geometri kontrolu: kirik ligand {qc['kirik_ligand']}, kirik protein {qc['kirik_protein']}, "
             f"temassiz {qc['temassiz']}, cep disi {qc['cep_disi']} kare (toplam {len(idx)})"]

    ts = pd.DataFrame({f"{tab.loc[r, 'label']}|{t}|{c}": df[(r, t, c)].to_numpy() for r, t, c in df.columns})
    ts.insert(0, "zaman_ns", times_ns)
    ts.insert(0, "kare", idx)
    ts.to_csv(f"{a.out}_time_series.csv", index=False)

    occ["PLIP_te_var"] = ""
    if a.plip:
        lig_names = {str(x).upper() for x in lig.residues.resnames}
        plip, site, site_tag = read_plip(a.plip, a.plip_hetid, lig_names)
        info(f"PLIP baglanma bolgesi: {site_tag}, {len(plip)} farkli etkilesim")
        if site["smiles"]:
            pm_ = Chem.MolFromSmiles(site["smiles"], sanitize=False)
            if pm_ is not None and pm_.GetNumHeavyAtoms() != chem["lm"].GetNumHeavyAtoms():
                warn(f"PLIP'teki ligand {pm_.GetNumHeavyAtoms()} agir atomlu, MD'deki {chem['lm'].GetNumHeavyAtoms()}: "
                     "ayni molekul olmayabilir ya da PLIP ligandi farkli tanimlamis.")
        match, by_no = make_matcher(tab, a.offset, lig, u)
        verify_numbering(plip, site, tab, a.offset, match, by_no)
        baseline = baseline_frame(u, a, lig, prot, prot_all, label2res) if a.plip_pdb else None
        if not a.plip_pdb:
            warn("--plip-pdb verilmedi: PLIP'in analiz ettigi yapida ProLIF'in ayni baglari gorup gormedigi sinanmadi. "
                 "'kayboluyor' sonuclarinin bir kismi iki aracin tanim farkindan kaynaklaniyor olabilir.")
        cmp_df, keys = compare_with_plip(plip, occ, tab, match, a.threshold, primary, chem, baseline, u, prot)
        cmp_df.to_csv(f"{a.out}_plip_comparison.csv", index=False, float_format="%.1f")
        occ["PLIP_te_var"] = ["evet" if (r, t) in keys else "hayir" for r, t in zip(occ["resindex"], occ["etkilesim"])]
        show = cmp_df.drop(columns=["not", "PLIP_temas_sayisi"])
        print("\nPLIP etkilesimlerinin MD'deki durumu:")
        print(show.to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        for r in cmp_df.itertuples():
            if getattr(r, "not"):
                print(f"  * {r.PLIP_kalinti} {r.PLIP_tip}: {getattr(r, 'not')}")
        salt_res = {match(r.no, r.name, r.chain) for r in plip.itertuples() if r.plip_tip == "salt_bridge"}
        new = occ[(occ[pcol] >= a.threshold) & (occ["PLIP_te_var"] == "hayir")].copy()
        if not new.empty:
            new["aciklama"] = ["PLIP bunu tuz koprusunun parcasi sayar, ayrica H-bagi yazmaz"
                               if (r in salt_res and t in ("HBDonor", "HBAcceptor")) else ""
                               for r, t in zip(new["resindex"], new["etkilesim"])]
            print(f"\nPLIP'te olmayan ama MD'de >= %{a.threshold:.0f} gorulen etkilesimler:")
            print(new[["kalinti", "etkilesim"] + [c for c in new.columns if c.startswith("doluluk_")] + ["aciklama"]]
                  .to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        counts = cmp_df["durum"].value_counts()
        extra.append("PLIP karsilastirma ozeti: " + ", ".join(f"{k}: {v}" for k, v in counts.items()))

    occ.drop(columns=["resindex"]).to_csv(f"{a.out}_occupancy.csv", index=False, float_format="%.1f")
    print("\nEn sik etkilesimler:")
    print(occ.head(15)[["kalinti", "etkilesim"] + [c for c in occ.columns if c.startswith("doluluk_")]
                       + ["ilk_yari_%", "ikinci_yari_%"]].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
    plot_barcode(df, times_ns, occ, tab, a.out, primary)
    write_log(a, f"{a.out}_log.txt", extra)
    print(f"\nYazildi: {a.out}_occupancy.csv, {a.out}_time_series.csv, {a.out}_interactions.pdf/.png, {a.out}_log.txt"
          + (f", {a.out}_plip_comparison.csv" if a.plip else ""))
    if WARNINGS:
        print(f"\n{len(WARNINGS)} UYARI var; sonuclari kullanmadan once {a.out}_log.txt dosyasindaki listeyi oku.")
    else:
        print("\nUyari yok.")


if __name__ == "__main__":
    main()
