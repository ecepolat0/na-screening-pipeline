#!/usr/bin/env bash
# #############################################################################
#
#   6G01 (EEW) / 5NWE (G39) KRISTAL KOMPLEKSLERI  -  ADIM ADIM CALISTIRMA LISTESI
#
#   BU DOSYAYI BASTAN SONA CALISTIRMA.
#   Her [x.y] blogunu sirayla kopyalayip terminale yapistir, ciktiya bak,
#   KONTROL satirini gec, sonra bir sonraki bloga gec.
#
#   ONCEKI KOSUDAN FARKI NE:
#     - LIGAND PROTONASYONU DUZELTILDI. Onceki kosuda H fosfonat oksijenine
#       konmus, serbest amin NH2 birakilmisti. Dogrusu (pH 7.4):
#         fosfonat / karboksilat  O-   ve   serbest amin  NH3+   (zwitteriyon)
#       Net yuk IKISINDE DE 0 oldugu icin -nc 0 hatayi gostermedi.
#       Artik protonasyon SMILES sablonundan ataniyor, kristal pozu korunuyor.
#     - CEPTEKI KRISTAL SULARI KORUNUYOR. Ligandin 5 A icindeki sular normal
#       TIP3P (SOL) olarak, LIG'den HEMEN SONRA ekleniyor:
#         * LIG'den sonra geldikleri icin solvate'in sulariyla BITISIK olurlar
#           (yoksa genion "SOL grubu surekli degil" hatasi verir)
#         * genion'a sadece BULK sular verilir -> kristal su iyonla DEGISEMEZ
#         * atom numaralari xw_range.txt'e yazilir (check ve analiz icin)
#         * dengeleme boyunca KISITSIZ (POSRES_WATER tum sulara uygulanacagi
#           icin kullanilmiyor); kristal pozdan basladiklari icin sorun olmaz
#     - Yapisal Ca2+ pdb2gmx'e VERILMIYOR (sessizce dusurebiliyor), ayri
#       molekul olarak ekleniyor.
#     - Uretim SUNUCUDA. Mac'te md.tpr'a kadar gelinir.
#
#   ONCE SU UCU:
#     1) Mac terminali zsh ise once  bash  yaz ve Enter'a bas.
#        (zsh '#' ile baslayan yorum satirlarini command sanip hata verir.)
#     2) Her sistem icin AYRI proje klasoru, icinde:
#          ./raw/   <- 6G01.pdb  (veya 5NWE.pdb)  RCSB "Legacy PDB Format"
#          ./mdp/   <- em.mdp nvt.mdp npt.mdp npt-norest.mdp md.mdp
#          ./tools/ <- bos olabilir, script'ler bloklar icinde olusturuluyor
#     3) Conda ortamini ac:  conda activate <ortam-adin>
#        (gmx, antechamber, parmchk2, tleap, sqm, rdkit, parmed ayni ortamda)
#
#   HANGI SCRIPT NE ZAMAN CALISIYOR:
#     [0.5] tools/split_xtal.py        <- protein / ligand / cep suyu / Ca ayirir
#     [1.1] tools/protonate_lig.py     <- dogru protonasyon (ASIL DUZELTME)
#     [1.3] tools/check_mol2.py        <- antechamber sonrasi H kontrolu
#     [2.1] tools/amber2gromacs.py     <- LIG.itp + LIG_atomtypes.itp + posre_LIG.itp
#     [5.1] tools/build_system.py      <- complex.gro + topol.top duzenlemesi
#     [5.2] tools/check_consistency.py <- .gro <-> topol.top sayim kontrolu
#
#   NEREDE KALDIGINI SU DOSYALARDAN ANLARSIN:
#     receptor_xtal.pdb var    -> [0.5] bitti
#     lig_H.mol var            -> [1.1] bitti
#     LIG.mol2 var             -> [1.2] bitti
#     LIG.itp var              -> [2.1] bitti
#     receptor_processed.gro   -> [4.1] bitti
#     complex.gro, xw_range.txt -> [5.1] bitti
#     solv.gro var             -> [6.2] bitti
#     conf_ionized.gro var     -> [7.2] bitti
#     index.ndx var            -> [8.1] bitti, input hazirligi TAMAM
#     md.tpr var               -> [12.1] bitti, sunucuya tasinabilir
#
# #############################################################################


# =============================================================================
# BOLUM 0 - GIRDI HAZIRLIGI   (5 dakika)
# =============================================================================

# ---------------------------------------------------------------- [0.1]
# Sistemi sec. 6G01 icin:
PDB=6G01; LIG=EEW
# 5NWE icin yukaridaki satir yerine:
# PDB=5NWE; LIG=G39

mkdir -p raw mdp tools
ls -l raw/ mdp/

#   KONTROL: raw/ icinde $PDB.pdb, mdp/ icinde 5 mdp dosyasi olmali.
#   Terminali kapatip acarsan BU BLOGU TEKRAR yapistir (PDB ve LIG degiskenleri).

# ---------------------------------------------------------------- [0.2]
# KONTROL: mdp dosyalari bu workflow'la uyumlu mu
grep -H -E "^ *(define|tc[-_]grps|gen[-_]vel|continuation|nsteps|nstxout[-_]compressed|dt) " mdp/*.mdp

#   OLMASI GEREKEN:
#     nvt.mdp, npt.mdp        : define = -DPOSRES   (protein + LIG kisitli)
#     npt-norest.mdp, md.mdp  : define satiri YOK
#     nvt.mdp                 : gen_vel = yes, continuation = no
#     npt, npt-norest, md     : gen_vel = no,  continuation = yes
#     em haric hepsi          : tc-grps = Protein_LIG Water_and_ions
#     md.mdp                  : nsteps / nstxout-compressed = 50000 frame
#   Uymayan varsa SIMDI duzelt, sonra devam et.

# ---------------------------------------------------------------- [0.3]
# KONTROL: araclar yerinde mi
which gmx antechamber parmchk2 tleap sqm python
python -c "import rdkit, parmed; print('rdkit', rdkit.__version__, '| parmed', parmed.__version__)"
sysctl -n hw.ncpu        # Mac cekirdek sayisi -> [9.x] -ntomp icin

#   Her satir bir yol yazdirmali. "not found" varsa conda ortami acik degil.

# ---------------------------------------------------------------- [0.4]
# Kristal yapinin icinde ne var, goz gezdir
echo "--- residue isimleri (HETATM) ---"
grep '^HETATM' raw/$PDB.pdb | cut -c18-20 | sort | uniq -c | sort -rn
echo "--- zincirler ---"
grep '^ATOM' raw/$PDB.pdb | cut -c22 | sort | uniq -c
echo "--- alternatif konformasyon (altloc) ---"
grep -E '^(ATOM|HETATM)' raw/$PDB.pdb | cut -c17 | sort | uniq -c

#   BEKLENEN:
#     6G01: EEW (2 kopya, zincir A ve B), CA (4), NAG/BMA/MAN, EDO, HOH
#     5NWE: G39 (4 kopya, zincir A-D), CA (8), NAG/BMA/MAN/FUC, HOH
#   Sadece ZINCIR A simule ediliyor. Glikanlar (NAG...) ve EDO atiliyor.
#   altloc kolonunda A/B varsa sadece A tutulur.

# ---------------------------------------------------------------- [0.5]
# PYTHON: tools/split_xtal.py  (asagida olusturuluyor ve hemen calisiyor)
#   girdi : raw/$PDB.pdb
#   cikti : receptor_xtal.pdb  (zincir A proteini + cep sulari, zincir W)
#           lig_xtal.pdb       (ligand agir atomlari, kristal pozu)
#           ca_xtal.pdb        (zincir A'nin Ca2+ iyonlari)
#   Son arguman (5.0): ligandin agir atomlarina bu mesafedeki (A) sular tutulur.
cat > tools/split_xtal.py << 'PYEOF'
#!/usr/bin/env python3
"""Kristal PDB -> protein zinciri + cep sulari / ligand / Ca2+

kullanim: split_xtal.py KRISTAL.pdb LIGAND_ADI ZINCIR SU_MESAFESI_A
"""
import sys
import math

if len(sys.argv) != 5:
    sys.exit(__doc__)
pdb, lig, chain, cut = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])

L = [l.rstrip("\n").ljust(80) + "\n" for l in open(pdb)
     if l.startswith(("ATOM", "HETATM"))]
ok = lambda l: l[16] in " A"                     # altloc: sadece A
fix = lambda l: l[:16] + " " + l[17:]
xyz = lambda l: (float(l[30:38]), float(l[38:46]), float(l[46:54]))
elem = lambda l: (l[76:78].strip() or l[12:14].strip()).upper()

prot = [fix(l) for l in L if l.startswith("ATOM") and l[21] == chain and ok(l)]
lig_l = [fix(l) for l in L if l[17:20].strip() == lig and l[21] == chain
         and ok(l) and elem(l) != "H"]
if not prot:
    sys.exit(f"DUR: zincir {chain} icin protein atomu yok.")
if not lig_l:
    sys.exit(f"DUR: ligand {lig} zincir {chain}'de bulunamadi.")
rid = lig_l[0][22:27]
lig_l = [l for l in lig_l if l[22:27] == rid]
lc = [xyz(l) for l in lig_l]

wat = [fix(l) for l in L if l[17:20] == "HOH" and ok(l)
       and min(math.dist(xyz(l), c) for c in lc) <= cut]
ca = [fix(l) for l in L if l.startswith("HETATM") and l[17:20].strip() == "CA"
      and l[21] == chain and ok(l)]

with open("receptor_xtal.pdb", "w") as f:
    f.writelines(prot)
    f.write("TER\n")
    for i, l in enumerate(wat, 1):
        f.write("HETATM" + l[6:17] + "HOH W%4d" % i + l[26:])
    f.write("TER\nEND\n")
with open("lig_xtal.pdb", "w") as f:
    f.writelines(lig_l)
    f.write("END\n")
with open("ca_xtal.pdb", "w") as f:
    f.writelines(ca)

print(f"protein atomu      : {len(prot)}")
print(f"ligand agir atom   : {len(lig_l)}   <- EEW 22, G39 20 OLMALI")
print(f"cep suyu (<= {cut} A): {len(wat)}")
print(f"Ca2+               : {len(ca)}    <- 2 OLMALI")
PYEOF

python tools/split_xtal.py raw/$PDB.pdb $LIG A 5.0

#   KONTROL: ligand agir atom ve Ca sayilari yukaridaki gibi olmali.
#   Cep suyu sayisi tipik olarak 5-20 arasi. 0 cikarsa mesafeyi buyut.


# =============================================================================
# BOLUM 1 - LIGAND: DOGRU PROTONASYON + PARAMETRELER   (2-5 dakika)
# =============================================================================
# NEDEN SABLON: kristal PDB'de hidrojen ve bag derecesi YOKTUR. Otomatik H
# ekleyen araclar (OpenBabel, Avogadro, -nc ile antechamber) protonu net
# yuku koruyarak YANLIS atoma koyabilir; onceki hata tam olarak buydu.
# Burada bag dereceleri + formal yukler SMILES'tan, koordinatlar kristalden.
#   EEW: CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)P(=O)([O-])OC
#   G39: CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)C(=O)[O-]
# Stereo SMILES'ta YOK, bilerek: stereo kristal koordinatlarindan okunuyor.

# ---------------------------------------------------------------- [1.1]
# PYTHON: tools/protonate_lig.py
#   girdi : lig_xtal.pdb
#   cikti : lig_H.mol (hidrojenli, kristal pozunda), lig_charge.txt
cat > tools/protonate_lig.py << 'PYEOF'
#!/usr/bin/env python3
"""Kristal ligandina dogru protonasyonu SMILES sablonundan atar.

kullanim: protonate_lig.py EEW|G39
"""
import sys
from rdkit import Chem
from rdkit.Chem import AllChem

PROTOMER = {
    "EEW": "CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)P(=O)([O-])OC",  # 6G01
    "G39": "CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)C(=O)[O-]",      # 5NWE
}
if len(sys.argv) != 2 or sys.argv[1] not in PROTOMER:
    sys.exit(__doc__)

tmpl = Chem.MolFromSmiles(PROTOMER[sys.argv[1]])
xtal = Chem.MolFromPDBFile("lig_xtal.pdb", removeHs=True)
if xtal is None:
    sys.exit("DUR: lig_xtal.pdb okunamadi.")
if xtal.GetNumAtoms() != tmpl.GetNumAtoms():
    sys.exit(f"DUR: agir atom sayisi uyusmuyor: kristal {xtal.GetNumAtoms()} "
             f"/ sablon {tmpl.GetNumAtoms()}")

mol = AllChem.AssignBondOrdersFromTemplate(tmpl, xtal)
Chem.AssignStereochemistryFrom3D(mol)
molH = Chem.AddHs(mol, addCoords=True)
Chem.MolToMolFile(molH, "lig_H.mol")
q = Chem.GetFormalCharge(molH)
with open("lig_charge.txt", "w") as f:
    f.write(f"{q}\n")

nH = sum(a.GetSymbol() == "H" for a in molH.GetAtoms())
print(f"kristalden okunan yapi : {Chem.MolToSmiles(mol)}")
print(f"net formal yuk         : {q:+d}   <- 0 OLMALI")
print(f"hidrojen sayisi        : {nH}   <- EEW 27, G39 24 OLMALI")
print("--- N / O / P atomlari ---")
for a in molH.GetAtoms():
    if a.GetSymbol() in ("N", "O", "P"):
        h = sum(n.GetSymbol() == "H" for n in a.GetNeighbors())
        hv = "".join(sorted(n.GetSymbol() for n in a.GetNeighbors()
                            if n.GetSymbol() != "H"))
        flag = ""
        if a.GetSymbol() == "O" and h > 0:
            flag = "  <- !!! O uzerinde H VAR, OLMAMALI"
        print(f"  {a.GetSymbol()}{a.GetIdx()+1:<3} yuk={a.GetFormalCharge():+d}  "
              f"H={h}  agir komsu={hv}{flag}")
PYEOF

python tools/protonate_lig.py $LIG

#   KONTROL (ASIL HATA BURADA YAKALANIR):
#     N (agir komsu=C)        : yuk=+1  H=3     <- serbest amin, NH3+
#     N (agir komsu=CC)       : yuk=+0  H=1     <- amid
#     O (agir komsu=P veya C) : H=0             <- fosfonat / karboksilat
#     HICBIR O satirinda "!!!" OLMAMALI.
#   "More than one matching pattern found" uyarisi ZARARSIZ (simetrik O'lar).
#   Ilk satirdaki SMILES'ta [C@@H]/[C@H] isaretleri gorunmeli: stereo okundu.

# ---------------------------------------------------------------- [1.2]
# antechamber: GAFF2 tipleri + AM1-BCC yukleri
#   maxcyc=0 : yukler KRISTAL geometrisinde hesaplanir. Vakumda optimize
#   edilirse zwitteriyonda NH3+ -> O- proton transferi olabilir; engelliyoruz.
NC=$(cat lig_charge.txt); echo "ligand net yuku: $NC"

antechamber -i lig_H.mol -fi mdl -o LIG.mol2 -fo mol2 -c bcc -nc $NC -rn LIG -at gaff2 \
            -ek "qm_theory='AM1', grms_tol=0.0005, scfconv=1.d-10, ndiis_attempts=700, maxcyc=0,"

# ---------------------------------------------------------------- [1.3]
# PYTHON: tools/check_mol2.py   (antechamber H'leri yerinde birakmis mi)
cat > tools/check_mol2.py << 'PYEOF'
#!/usr/bin/env python3
"""LIG.mol2: N/O/P atomlarina bagli H'leri ve toplam kismi yuku listeler."""
sec, at, bonds = None, {}, []
for l in open("LIG.mol2"):
    if l.startswith("@<TRIPOS>"):
        sec = l.strip()[9:]
        continue
    p = l.split()
    if not p:
        continue
    if sec == "ATOM":
        at[p[0]] = (p[1], p[5], float(p[8]))
    elif sec == "BOND":
        bonds.append((p[1], p[2]))
nb = {k: [] for k in at}
for a, b in bonds:
    nb[a].append(b)
    nb[b].append(a)
print(f"toplam kismi yuk: {sum(v[2] for v in at.values()):+.4f}   <- 0.0000 OLMALI")
for k, (name, typ, q) in at.items():
    if typ[0] in "nop":
        hs = [at[j][0] for j in nb[k] if at[j][1].startswith("h")]
        print(f"  {name:<5} {typ:<4} q={q:+.3f}  bagli H: {len(hs)} {' '.join(hs)}")
PYEOF

python tools/check_mol2.py

#   KONTROL:
#     amin N tipi  nz  (GAFF2; GAFF1'de n4) ve 3 H bagli
#     fosfonat / karboksilat O'lari tipi  o  ve 0 H bagli
#     toplam kismi yuk 0.0000 (+-0.001)

# ---------------------------------------------------------------- [1.4]
parmchk2 -i LIG.mol2 -f mol2 -o LIG.frcmod -s gaff2
grep -c ATTN LIG.frcmod
grep -B1 ATTN LIG.frcmod | head -20

#   KONTROL: ATTN sayisi 0 veya birkac olmali. Fosfonat/karboksilat ya da
#   amin cevresindeyse hocaya goster.

# ---------------------------------------------------------------- [1.5]
cat > tleap.in << 'EOF'
source leaprc.gaff2
loadamberparams LIG.frcmod
mol = loadmol2 LIG.mol2
check mol
saveamberparm mol LIG.prmtop LIG.inpcrd
quit
EOF
tleap -f tleap.in > tleap.log 2>&1
grep -iE "FATAL|Could not find|failed" tleap.log
ls -l LIG.prmtop LIG.inpcrd

#   KONTROL: grep BOS donmeli, iki dosya da olusmus olmali.


# =============================================================================
# BOLUM 2 - LIGAND -> GROMACS + POZISYON KISITLARI   (10 saniye)
# =============================================================================

# ---------------------------------------------------------------- [2.1]
# PYTHON: tools/amber2gromacs.py
#   cikti : LIG.gro, LIG_atomtypes.itp, LIG.itp, posre_LIG.itp
#   posre numaralari molekulun KENDI icindeki numaralardir (1..N); agir atomlar
#   kutleden secilir, make_ndx/genrestr gerekmez. LIG.itp sonuna
#   #ifdef POSRES blogu eklenir (proteinle ayni bayrak).
cat > tools/amber2gromacs.py << 'PYEOF'
#!/usr/bin/env python3
"""LIG.prmtop/inpcrd -> LIG.gro, LIG_atomtypes.itp, LIG.itp, posre_LIG.itp"""
import re
import parmed as pmd

parm = pmd.load_file("LIG.prmtop", "LIG.inpcrd")
parm.save("LIG_full.top", format="gromacs", overwrite=True)
parm.save("LIG.gro", overwrite=True)

sec, at, mol, heavy, rename = None, [], [], [], False
for line in open("LIG_full.top"):
    m = re.match(r"\s*\[\s*(\w+)\s*\]", line)
    if m:
        sec = m.group(1)
        rename = sec == "moleculetype"
    body = line.strip() and not line.lstrip().startswith((";", "#")) and not m
    if sec == "atomtypes":
        at.append(line)
    elif sec not in (None, "defaults", "system", "molecules"):
        if rename and body:
            line = "LIG              3\n"
            rename = False
        if sec == "atoms" and body and float(line.split()[7]) > 1.5:
            heavy.append(int(line.split()[0]))
        mol.append(line)

open("LIG_atomtypes.itp", "w").writelines(at)
with open("posre_LIG.itp", "w") as f:
    f.write("[ position_restraints ]\n; ai  funct  fcx   fcy   fcz\n")
    for i in heavy:
        f.write(f"{i:6d}     1  1000  1000  1000\n")
with open("LIG.itp", "w") as f:
    f.writelines(mol)
    f.write('\n#ifdef POSRES\n#include "posre_LIG.itp"\n#endif\n')

print(f"kisitlanan agir atom : {len(heavy)}   <- EEW 22, G39 20 OLMALI")
print("yazildi              : LIG.gro LIG_atomtypes.itp LIG.itp posre_LIG.itp")
PYEOF

python tools/amber2gromacs.py

# ---------------------------------------------------------------- [2.2]
# KONTROL
head -5 LIG_atomtypes.itp
head -6 LIG.itp          # [ moleculetype ] altinda "LIG  3" gorunmeli
tail -4 LIG.itp          # #ifdef POSRES blogu gorunmeli
head -3 LIG.gro          # koordinatlar 0 civarinda DEGIL, kristal pozunda olmali


# =============================================================================
# BOLUM 3 - (bos) Kristal sulari normal SOL; ayri .itp GEREKMEZ.
# =============================================================================


# =============================================================================
# BOLUM 4 - PROTEIN TOPOLOJISI   (1 dakika)
# =============================================================================

# ---------------------------------------------------------------- [4.1]
#   girdi : receptor_xtal.pdb  (protein + cep sulari; Ca ve ligand YOK)
#   cikti : receptor_processed.gro, topol.top, posre.itp
#   Kristal sulari pdb2gmx'ten geciyor cunku kristalde H'leri yok; pdb2gmx
#   ekliyor. [5.1] bunlari proteinin arkasindan alip LIG'in ARKASINA tasiyacak.
#   -ff : onceki kosuda hangi kuvvet alanini kullandiysan AYNISI
gmx pdb2gmx -f receptor_xtal.pdb -o receptor_processed.gro -p topol.top \
            -i posre.itp -ff amber99sb-ildn -water tip3p -ignh 2>&1 | tee pdb2gmx.log

# ---------------------------------------------------------------- [4.2]
# KONTROL 1: toplam yuk TAM SAYI olmali
grep -i "Total charge" pdb2gmx.log

# KONTROL 2: disulfid kopruleri kurulmus mu (neuraminidazda 8-9 kopru beklenir)
grep -c "Linking CYS" pdb2gmx.log

# KONTROL 3: histidinlere ne atandi (aktif bolge His'leri icin not al)
grep -E "^ *HIS|HISD|HISE|HISH" pdb2gmx.log | head -20

# KONTROL 4: kristal sular girmis mi
tail -5 topol.top
#   [ molecules ] altinda:  Protein_chain_A 1  ve  SOL (veya HOH) <cep suyu sayisi>
#   Sayi [0.5]'teki "cep suyu" sayisiyla AYNI olmali.


# =============================================================================
# BOLUM 5 - KOMPLEKSI BIRLESTIR + TOPOL.TOP'U DUZENLE   (10 saniye)
# =============================================================================

# ---------------------------------------------------------------- [5.1]
# PYTHON: tools/build_system.py
#   girdi : receptor_processed.gro, topol.top, ca_xtal.pdb, LIG.gro
#   cikti : complex.gro  (Protein / CA / LIG / kristal SOL)
#           topol.top    (yedek: topol.top.pdb2gmx)
#           xw_range.txt (kristal sularin atom numarasi araligi)
#   topol.top'a yaptiklari:
#     1) #include "LIG_atomtypes.itp"  -> forcefield.itp'den HEMEN SONRA
#     2) #include "LIG.itp"            -> su topolojisinden ONCE
#     3) [ molecules ]: pdb2gmx'in proteinden sonra yazdigi SOL satiri silinir,
#        sona  CA n / LIG 1 / SOL <kristal su>  eklenir
#   SIRA KRITIK: [ molecules ] sirasi .gro'daki atom sirasiyla ayni.
cat > tools/build_system.py << 'PYEOF'
#!/usr/bin/env python3
"""Protein + Ca2+ + LIG + kristal sulari (SOL) -> complex.gro, topol.top, xw_range.txt"""
import os
import shutil
import sys

GRO = "receptor_processed.gro"
WATER = ("SOL", "HOH", "WAT")       # pdb2gmx surumune gore su adi degisebiliyor
for need in (GRO, "topol.top", "LIG.gro", "ca_xtal.pdb", "LIG.itp", "LIG_atomtypes.itp"):
    if not os.path.exists(need):
        sys.exit("DUR: eksik dosya: " + need)

top = open("topol.top").read()
if "LIG_atomtypes.itp" in top:
    sys.exit("DUR: topol.top zaten duzenlenmis. Bastan: cp topol.top.pdb2gmx topol.top")


def read_gro(fn):
    L = open(fn).read().splitlines()
    n = int(L[1])
    return L[2:2 + n], L[2 + n]


def parse(l):
    return [int(l[0:5]), l[5:10].strip(), l[10:15].strip(),
            float(l[20:28]), float(l[28:36]), float(l[36:44])]


# --- topol.top'taki kristal su sayisi (pdb2gmx'in [ molecules ] satiri) ---
sec, n_top = None, 0
for l in top.splitlines():
    s = l.split(";")[0].strip()
    if s.startswith("["):
        sec = s.strip("[] ").lower()
        continue
    if sec == "molecules" and s and s.split()[0] in WATER:
        n_top += int(s.split()[1])

rec, box = read_gro(GRO)
lig, _ = read_gro("LIG.gro")
prot, wat = [], []
for l in rec:
    a = parse(l)
    (wat if a[1] in WATER else prot).append(a)
nxw = sum(a[2] == "OW" for a in wat)
if nxw != n_top or len(wat) != 3 * nxw:
    sys.exit(f"DUR: .gro'da {nxw} su ({len(wat)} atom), topol.top'ta {n_top} su var.")

out = list(prot)
last = out[-1][0]
nca = 0
for l in open("ca_xtal.pdb"):
    if l.startswith("HETATM"):
        last += 1
        nca += 1
        out.append([last, "CA", "CA"] + [float(l[c:c + 8]) / 10 for c in (30, 38, 46)])
last += 1
for l in lig:
    a = parse(l)
    a[0] = last
    out.append(a)
xw_first = len(out) + 1
for i, a in enumerate(wat):
    if i % 3 == 0:
        last += 1
    out.append([last, "SOL"] + a[2:])
xw_last = len(out)

with open("complex.gro", "w") as f:
    f.write(f"complex\n{len(out)}\n")
    for i, (r, rn, an, x, y, z) in enumerate(out, 1):
        f.write("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (r % 100000, rn, an, i % 100000, x, y, z))
    f.write(box + "\n")
with open("xw_range.txt", "w") as f:
    f.write(f"{xw_first} {xw_last}\n")

shutil.copy("topol.top", "topol.top.pdb2gmx")
new, sec, t_ok, i_ok = [], None, False, False
for l in top.splitlines():
    s = l.strip()
    if s.startswith("["):
        sec = s.strip("[] ").lower()
    if not i_ok and (s.startswith("; Include water topology")
                     or (s.startswith("#include") and "tip3p.itp" in s)):
        new += ["; Ligand", '#include "LIG.itp"', ""]
        i_ok = True
    if sec == "molecules" and s.split()[:1] and s.split()[0] in WATER:
        continue                     # proteinden sonraki su satiri -> sona tasiniyor
    new.append(l)
    if not t_ok and s.startswith("#include") and "forcefield.itp" in s:
        new += ["", "; GAFF2 atom tipleri (ligand)", '#include "LIG_atomtypes.itp"']
        t_ok = True
if not (t_ok and i_ok):
    sys.exit("DUR: topol.top beklenen bicimde degil (forcefield.itp / tip3p.itp include yok)")
if nca:
    new.append(f"CA{nca:>18d}")
new.append(f"LIG{1:>17d}")
if nxw:
    new.append(f"SOL{nxw:>17d}")
open("topol.top", "w").write("\n".join(new) + "\n")

ph = [(a[3], a[4], a[5]) for a in prot if not a[2].startswith("H")]
lh = [(a[3], a[4], a[5]) for a in out if a[1] == "LIG" and not a[2].startswith("H")]
d = min(((p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2) ** 0.5 for p in ph for q in lh)

print(f"complex.gro atom   : {len(out)}")
print(f"Ca2+               : {nca}")
print(f"LIG atom           : {len(lig)}")
print(f"kristal su (SOL)   : {nxw}   <- [0.5]'teki cep suyu sayisiyla AYNI OLMALI")
print(f"kristal su atomlari: {xw_first}-{xw_last}  (xw_range.txt)")
print(f"LIG-protein en short: {d:.3f} nm   <- 0.25-0.40 OLMALI (cepte)")
PYEOF

python3 tools/build_system.py

# ---------------------------------------------------------------- [5.2]
# PYTHON: tools/check_consistency.py   (.gro <-> topol.top, protein disi sayim)
cat > tools/check_consistency.py << 'PYEOF'
#!/usr/bin/env python3
"""[ molecules ] icindeki CA/LIG/SOL/NA/CL sayilari .gro ile tutuyor mu.

kullanim: check_consistency.py DOSYA.gro topol.top
"""
import sys
from collections import Counter

if len(sys.argv) != 3:
    sys.exit(__doc__)
g = open(sys.argv[1]).read().splitlines()
n = int(g[1])
cnt = Counter()
seen = set()
for l in g[2:2 + n]:
    key = (l[0:5], l[5:10].strip())
    if key not in seen:
        seen.add(key)
        cnt[key[1]] += 1
mol, sec = Counter(), None
for l in open(sys.argv[2]):
    s = l.split(";")[0].strip()
    if s.startswith("["):
        sec = s.strip("[] ").lower()
        continue
    if sec == "molecules" and s:
        name, k = s.split()[:2]
        mol[name] += int(k)
bad = False
print(f"{'molekul':<16}{'topol.top':>10}{'gro':>8}")
for name, k in mol.items():
    if name.startswith("Protein"):
        print(f"{name:<16}{k:>10}{'-':>8}")
        continue
    flag = "" if cnt[name] == k else "   <- !!! UYUSMUYOR"
    bad |= bool(flag)
    print(f"{name:<16}{k:>10}{cnt[name]:>8}{flag}")
print("SONUC: " + ("SORUN VAR" if bad else "tutarli"))
PYEOF

python3 tools/check_consistency.py complex.gro topol.top
tail -6 topol.top

#   Beklenen sira ve sonuc "tutarli":
#     Protein_chain_A   1
#     CA                2
#     LIG               1
#     SOL               <cep suyu sayisi>   <- kristal sular
#   Henuz ikinci SOL satiri ve NA/CL OLMAMALI.


# =============================================================================
# BOLUM 6 - KUTU + SU   (1-2 dakika)
# =============================================================================

# ---------------------------------------------------------------- [6.1]
cp topol.top topol.top.solvate_oncesi
#   -d : onceki kosuda hangi degeri kullandiysan AYNISI (iki sistem kiyaslanacak)
gmx editconf -f complex.gro -o complex_box.gro -c -d 1.2 -bt cubic

# ---------------------------------------------------------------- [6.2]
gmx solvate -cp complex_box.gro -cs spc216.gro -o solv.gro -p topol.top

# ---------------------------------------------------------------- [6.3]
# KONTROL
python tools/check_consistency.py solv.gro topol.top
#   Simdi IKI SOL satiri olmali: once kristal (cep suyu sayisi), sonra
#   solvate'in ekledigi bulk su. Tablodaki SOL toplami ikisinin toplamidir.


# =============================================================================
# BOLUM 7 - IYONLAR   (1 dakika)
# =============================================================================

# ---------------------------------------------------------------- [7.1]
cat > mdp/ions.mdp << 'EOF'
; sadece genion icin .tpr uretmek amacli, gercek kosu degil
integrator     = steep
nsteps         = 0
cutoff-scheme  = Verlet
pbc            = xyz
coulombtype    = PME
rcoulomb       = 1.0
rvdw           = 1.0
EOF

# ---------------------------------------------------------------- [7.2]
cp topol.top topol.top.genion_oncesi
gmx grompp -f mdp/ions.mdp -po ions.out.mdp -c solv.gro -r solv.gro \
           -p topol.top -o ions.tpr -maxwarn 1

#   genion'a SADECE bulk su grubu veriliyor (kristal sular haric).
#   Kristal sular bulk'tan ONCE geldigi icin atom numaralari degismez.
#   genion topol.top'ta SON SOL satirini (bulk) azaltir.
read XW_FIRST XW_LAST < xw_range.txt; echo "kristal su atomlari: $XW_FIRST-$XW_LAST"
gmx select -s solv.gro -on bulk_sol.ndx \
    -select "\"BulkSOL\" resname SOL and not atomnr $XW_FIRST to $XW_LAST"

echo BulkSOL | gmx genion -s ions.tpr -n bulk_sol.ndx -o conf_ionized.gro -p topol.top \
                          -pname NA -nname CL -neutral -conc 0.15


cp topol.top.genion_oncesi topol.top
read XW_FIRST XW_LAST < xw_range.txt; echo "kristal su atomlari: $XW_FIRST-$XW_LAST"
gmx select -s solv.gro -on bulk_sol.ndx -select "\"SOL\" resname SOL and not atomnr $XW_FIRST to $XW_LAST"
echo SOL | gmx genion -s ions.tpr -n bulk_sol.ndx -o conf_ionized.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15

#   NOT: Ca2+ (+4 toplam) notrallestirmeye dahil; onceki kosudan farkli
#   sayida NA/CL cikmasi NORMAL (onceki kosuda Ca yoktuysa).

# ---------------------------------------------------------------- [7.3]
# KONTROL 1: sayimlar tutuyor mu
python3 tools/check_consistency.py conf_ionized.gro topol.top
tail -6 topol.top
#   Kristal SOL satiri [5.2]'dekiyle AYNI kalmali; sadece SON SOL satiri azalmali.

# KONTROL 2: kristal sular birebir yerinde mi (koordinat karsilastirmasi)
diff <(sed -n "$((XW_FIRST+2)),$((XW_LAST+2))p" solv.gro         | cut -c6-44) \
     <(sed -n "$((XW_FIRST+2)),$((XW_LAST+2))p" conf_ionized.gro | cut -c6-44) \
  && echo "kristal sular YERINDE" || echo "!!! KRISTAL SU DEGISMIS"
#   "DEGISMIS" derse: cp topol.top.genion_oncesi topol.top  ve [7.2]'yi tekrarla.


# =============================================================================
# BOLUM 8 - INDEX GRUPLARI   (10 saniye)
# =============================================================================
# mdp'lerdeki tc-grps:  Protein_LIG  /  Water_and_ions
#   Protein_LIG     = protein + LIG + Ca2+ (Ca proteine bagli)
#   Water_and_ions  = geri kalan her sey (kristal + bulk SOL, NA, CL)
#   Kristal_su      = sadece kristal sular (analiz icin, xw_range.txt'ten)
# make_ndx yerine gmx select: Ca'yi Protein_LIG'e koymak ve kristal su
# grubunu tek komutta kurmak icin.

# ---------------------------------------------------------------- [8.1]
read XW_FIRST XW_LAST < xw_range.txt
gmx select -s conf_ionized.gro -on index.ndx -select "\"System\" all; \"Protein\" group \"Protein\"; \"LIG\" resname LIG; \"Calcium\" resname CA; \"Kristal_su\" atomnr $XW_FIRST to $XW_LAST; \"Protein_LIG\" group \"Protein\" or resname LIG CA; \"Water_and_ions\" not (group \"Protein\" or resname LIG CA)"

# ---------------------------------------------------------------- [8.2]
# KONTROL: gruplar olusmus mu
grep "^\[" index.ndx

#   7 grup gorunmeli: System Protein LIG Calcium Kristal_su Protein_LIG Water_and_ions


# #############################################################################
#   INPUT HAZIRLIGI BITTI.
#   Elindekiler:  conf_ionized.gro   topol.top   index.ndx
#   BOLUM 9-11 dengeleme: Mac'te calisir (GPU bayragi YOK).
#   <<< -ntomp degerini [0.3]'te gordugun cekirdek sayisiyla DEGISTIR
# #############################################################################


# =============================================================================
# BOLUM 9 - MINIMIZASYON
# =============================================================================

# ---------------------------------------------------------------- [9.1]
gmx grompp -f mdp/em.mdp -c conf_ionized.gro -r conf_ionized.gro \
           -p topol.top -n index.ndx -o em.tpr -maxwarn 1
gmx mdrun -deffnm em -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [9.2]
# KONTROL: Fmax < 1000 kJ/mol/nm, potansiyel enerji buyuk negatif
tail -12 em.log


# =============================================================================
# BOLUM 10 - NVT + NPT (KISITLI)
# =============================================================================

# ---------------------------------------------------------------- [10.1]
gmx grompp -f mdp/nvt.mdp -c em.gro -r em.gro \
           -p topol.top -n index.ndx -o nvt.tpr -maxwarn 1
gmx mdrun -deffnm nvt -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [10.2]
# KONTROL: sicaklik platoya oturmali
echo Temperature | gmx energy -f nvt.edr -o temperature.xvg | tail -3

# ---------------------------------------------------------------- [10.3]
gmx grompp -f mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt \
           -p topol.top -n index.ndx -o npt.tpr -maxwarn 1
gmx mdrun -deffnm npt -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [10.4]
# KONTROL: yogunluk ~1000-1020 kg/m3
echo Density | gmx energy -f npt.edr -o density.xvg | tail -3


# =============================================================================
# BOLUM 11 - NPT KISITSIZ   (EN KRITIK KONTROL NOKTASI)
# =============================================================================
# Ligand ya da Ca burada sorun cikariyorsa bunu uretime 100 ns harcamadan
# ONCE ogrenmek istersin.

# ---------------------------------------------------------------- [11.1]
gmx grompp -f mdp/npt-norest.mdp -c npt.gro -r npt.gro -t npt.cpt \
           -p topol.top -n index.ndx -o npt-norest.tpr -maxwarn 1
gmx mdrun -deffnm npt-norest -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [11.2]
# KONTROL: ligand hala cepte mi
printf "Protein\nLIG\n" | gmx mindist -s npt-norest.tpr -f npt-norest.xtc \
        -n index.ndx -od mindist_lig.xvg
tail -5 mindist_lig.xvg
#   Mesafe 0.2-0.4 nm bandinda kalmali.

# ---------------------------------------------------------------- [11.3]
# KONTROL: Ca2+ koordinasyonu korunuyor mu
printf "Calcium\nProtein\n" | gmx mindist -s npt-norest.tpr -f npt-norest.xtc \
        -n index.ndx -od mindist_ca.xvg
tail -5 mindist_ca.xvg
#   ~0.23-0.26 nm civarinda sabit kalmali.

# ---------------------------------------------------------------- [11.4]
# KONTROL: kristal sular ligandin yaninda mi (her karede, LIG'e 0.35 nm
# icindeki kristal su oksijeni sayisi)
read XW_FIRST XW_LAST < xw_range.txt
gmx select -s npt-norest.tpr -f npt-norest.xtc \
    -select "atomnr $XW_FIRST to $XW_LAST and name OW and within 0.35 of resname LIG" \
    -os xw_near_lig.xvg
tail -5 xw_near_lig.xvg
#   Kopru sulari icin sayi cogunlukla sabit kalmali. Biraz dusmesi tek
#   basina HATA DEGIL (kristal su bulk suyla yer degistirebilir).


# =============================================================================
# BOLUM 12 - URETIM GIRDISI (Mac) -> URETIM (SUNUCU)
# =============================================================================

# ---------------------------------------------------------------- [12.1]
# Mac'te: md.tpr'i hazirla
gmx grompp -f mdp/md.mdp -c npt-norest.gro -r npt-norest.gro -t npt-norest.cpt \
           -p topol.top -n index.ndx -o md.tpr -maxwarn 2

#   KONTROL: md.tpr olustu mu, kac adim
gmx dump -s md.tpr 2>/dev/null | grep -E "^ *nsteps|^ *nstxout-compressed"
#   nsteps / nstxout-compressed = 50000 olmali.

# ---------------------------------------------------------------- [12.2]
# Sunucuya SADECE bu iki dosyayi tasi:
#   md.tpr   index.ndx
# Ornek (kendi kullanici/sunucu adinla):
#   scp md.tpr index.ndx kullanici@sunucu:/yol/$PDB/

# ---------------------------------------------------------------- [12.3]
# SUNUCUDA: uretim (nohup: terminal kapaninca olmesin)
#   <<< -ntomp ve -gpu_id sunucuna gore
nohup gmx mdrun -deffnm md -ntmpi 1 -ntomp 8 -gpu_id 0 \
                -nb gpu -pme gpu -bonded gpu > md.out 2>&1 &

# ---------------------------------------------------------------- [12.4]
# SUNUCUDA: ilerlemeyi izle (cikmak icin Ctrl+C, kosu devam eder)
tail -f md.log

# Kesilirse kaldigi yerden devam:
# gmx mdrun -deffnm md -cpi md.cpt -append -ntmpi 1 -ntomp 8 -gpu_id 0 -nb gpu -pme gpu -bonded gpu


# =============================================================================
# BOLUM 13 - 50.000 FRAME -> 1.000 FRAME + PBC DUZELTMESI   (sunucuda)
# =============================================================================

# ---------------------------------------------------------------- [13.1]
# KONTROL: kac frame var
gmx check -f md.xtc 2>&1 | grep -E "^Coords|^Step"

# ---------------------------------------------------------------- [13.2]
# Her 50. frame (-skip 50) + molekulleri butun yap + kompleksi ortala
#   1. soru: merkezleme grubu = Protein_LIG    2. soru: cikti grubu = System
printf "Protein_LIG\nSystem\n" | gmx trjconv -s md.tpr -f md.xtc -n index.ndx \
        -o md_1000fr.xtc -skip 50 -pbc mol -center -ur compact

# ---------------------------------------------------------------- [13.3]
# Donme/otelemeyi kaldir
printf "Protein\nSystem\n" | gmx trjconv -s md.tpr -f md_1000fr.xtc -n index.ndx \
        -o md_1000fr_fit.xtc -fit rot+trans

# ---------------------------------------------------------------- [13.4]
# Referans yapi (ChimeraX/VMD'ye yuklemek icin)
printf "Protein_LIG\nSystem\n" | gmx trjconv -s md.tpr -f md.xtc -n index.ndx \
        -o md_first.gro -pbc mol -center -ur compact -dump 0

# ---------------------------------------------------------------- [13.5]
# KONTROL: 1000 (veya 1001) frame olmali
gmx check -f md_1000fr_fit.xtc 2>&1 | grep -E "^Coords|^Step"


# #############################################################################
# ACIL DURUM BLOKLARI - normal akista GEREKMEZ
# #############################################################################

# ---------------------------------------------------------------- [S.1]
# [1.1] "agir atom sayisi uyusmuyor" verirse
#   Ligandin kristalde eksik atomu var ya da yanlis kopya alindi.
#   grep " $LIG A" raw/$PDB.pdb | head -30
#   Bir kopya eksikse [0.5]'i zincir B ile dene (... $LIG B 5.0) - ama o
#   zaman PROTEIN de zincir B olur, tutarli.

# ---------------------------------------------------------------- [S.2]
# [1.1] ciktisinda bir O satirinda "!!!" varsa ya da amin N'de H=2 ise
#   SMILES sablonu yanlis ligand icin secilmis demektir:
#   echo $LIG   -> EEW (6G01) veya G39 (5NWE) olmali. [0.1]'i tekrar yapistir.

# ---------------------------------------------------------------- [S.3]
# [5.1] "topol.top zaten duzenlenmis" derse ve bastan yapmak istersen:
#   cp topol.top.pdb2gmx topol.top
#   python tools/build_system.py

# ---------------------------------------------------------------- [S.3b]
# genion "The solvent group ... is not continuous" derse
#   Kristal sular LIG'den sonra degil. [5.1] eski surumle calismis olabilir:
#   cp topol.top.pdb2gmx topol.top  ve [5.1]'den itibaren tekrarla.

# ---------------------------------------------------------------- [S.4]
# [6.2] sonrasi su sayisi cok geldiyse: ELLE SILME.
#   cp topol.top.solvate_oncesi topol.top
#   [6.1]'e don, -d degerini dusur.

# ---------------------------------------------------------------- [S.5]
# grompp "number of coordinates in coordinate file does not match topology"
#   python tools/check_consistency.py <o anki .gro> topol.top
#   UYUSMAYAN satiri gosterir. En sik sebep: bir blok iki kez calistirilmis.
#   Ilgili yedege don (topol.top.pdb2gmx / .solvate_oncesi / .genion_oncesi).

# ---------------------------------------------------------------- [S.6]
# grompp "Atomtype xx not found"  -> LIG_atomtypes.itp include sirasi yanlis.
#   grep -n include topol.top
#   LIG_atomtypes.itp, forcefield.itp'den HEMEN SONRA ve tum
#   [ moleculetype ]'lardan ONCE gelmeli. Degilse [S.3].

# ---------------------------------------------------------------- [S.7]
# Bastan temiz baslamak istersen (raw/, mdp/, tools/ kalir):
#   rm -f receptor_xtal.pdb lig_xtal.pdb ca_xtal.pdb lig_H.mol lig_charge.txt \
#         LIG.* LIG_*.itp XWT.itp posre*.itp *.ndx xw_range.txt tleap.in tleap.log \
#         ANTECHAMBER* ATOMTYPE.INP sqm.* *.gro *.top *.top.* *.tpr *.log \
#         *.edr *.xtc *.trr *.cpt *.xvg mdp/ions.mdp ions.out.mdp
#   ls    # raw/ mdp/ tools/ kalmali
