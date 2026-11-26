#!/usr/bin/env bash
# #############################################################################
#
#   6G01 (EEW) / 5NWE (G39) CRYSTAL COMPLEXES  -  STEP-BY-STEP RUN LIST
#
#   DO NOT RUN THIS FILE FROM START TO FINISH.
#   Copy each [x.y] block in order and paste it into the terminal, look at the
#   output, go through the CHECK line, then move on to the next block.
#
#   WHAT IS DIFFERENT FROM THE PREVIOUS RUN:
#     - LIGAND PROTONATION FIXED. In the previous run the H had been placed on
#       a phosphonate oxygen and the free amine was left as NH2. The correct
#       state (pH 7.4) is:
#         phosphonate / carboxylate  O-   and   free amine  NH3+   (zwitterion)
#       Since the net charge is 0 in BOTH cases, -nc 0 did not reveal the error.
#       Protonation is now assigned from a SMILES template, and the crystal pose
#       is preserved.
#     - THE CRYSTAL WATERS IN THE POCKET ARE PRESERVED. Waters within 5 A of the
#       ligand are added as ordinary TIP3P (SOL), IMMEDIATELY AFTER LIG:
#         * because they come after LIG they are ADJACENT to the solvate waters
#           (otherwise genion fails with "SOL group is not continuous")
#         * only the BULK waters are handed to genion -> a crystal water CANNOT
#           be swapped for an ion
#         * their atom numbers are written to xw_range.txt (for the check and
#           for the analysis)
#         * UNRESTRAINED throughout equilibration (POSRES_WATER is not used,
#           since it would apply to all waters); this is not a problem because
#           they start from the crystal pose
#     - The structural Ca2+ is NOT HANDED to pdb2gmx (it can silently drop it);
#       it is added as a separate molecule.
#     - Production runs ON THE SERVER. On the Mac you get as far as md.tpr.
#
#   THREE THINGS FIRST:
#     1) If the Mac terminal is zsh, first type  bash  and press Enter.
#        (zsh treats comment lines starting with '#' as commands and errors out.)
#     2) A SEPARATE project folder for each system, containing:
#          ./raw/   <- 6G01.pdb  (or 5NWE.pdb)  RCSB "Legacy PDB Format"
#          ./mdp/   <- em.mdp nvt.mdp npt.mdp npt-norest.mdp md.mdp
#          ./tools/ <- may be empty, the scripts are created inside the blocks
#     3) Activate the conda environment:  conda activate <your-env-name>
#        (gmx, antechamber, parmchk2, tleap, sqm, rdkit, parmed in the same env)
#
#   WHICH SCRIPT RUNS WHEN:
#     [0.5] tools/split_xtal.py        <- splits protein / ligand / pocket water / Ca
#     [1.1] tools/protonate_lig.py     <- correct protonation (THE KEY FIX)
#     [1.3] tools/check_mol2.py        <- H check after antechamber
#     [2.1] tools/amber2gromacs.py     <- LIG.itp + LIG_atomtypes.itp + posre_LIG.itp
#     [5.1] tools/build_system.py      <- complex.gro + topol.top editing
#     [5.2] tools/check_consistency.py <- .gro <-> topol.top count check
#
#   THESE FILES TELL YOU WHERE YOU LEFT OFF:
#     receptor_xtal.pdb exists -> [0.5] done
#     lig_H.mol exists         -> [1.1] done
#     LIG.mol2 exists          -> [1.2] done
#     LIG.itp exists           -> [2.1] done
#     receptor_processed.gro   -> [4.1] done
#     complex.gro, xw_range.txt -> [5.1] done
#     solv.gro exists          -> [6.2] done
#     conf_ionized.gro exists  -> [7.2] done
#     index.ndx exists         -> [8.1] done, input preparation COMPLETE
#     md.tpr exists            -> [12.1] done, can be moved to the server
#
# #############################################################################


# =============================================================================
# SECTION 0 - INPUT PREPARATION   (5 minutes)
# =============================================================================

# ---------------------------------------------------------------- [0.1]
# Select the system. For 6G01:
PDB=6G01; LIG=EEW
# For 5NWE, instead of the line above:
# PDB=5NWE; LIG=G39

mkdir -p raw mdp tools
ls -l raw/ mdp/

#   CHECK: raw/ must contain $PDB.pdb and mdp/ must contain 5 mdp files.
#   If you close and reopen the terminal, paste THIS BLOCK AGAIN (the PDB and
#   LIG variables).

# ---------------------------------------------------------------- [0.2]
# CHECK: are the mdp files compatible with this workflow
grep -H -E "^ *(define|tc[-_]grps|gen[-_]vel|continuation|nsteps|nstxout[-_]compressed|dt) " mdp/*.mdp

#   WHAT IT SHOULD BE:
#     nvt.mdp, npt.mdp        : define = -DPOSRES   (protein + LIG restrained)
#     npt-norest.mdp, md.mdp  : NO define line
#     nvt.mdp                 : gen_vel = yes, continuation = no
#     npt, npt-norest, md     : gen_vel = no,  continuation = yes
#     all except em           : tc-grps = Protein_LIG Water_and_ions
#     md.mdp                  : nsteps / nstxout-compressed = 50000 frames
#   If anything does not match, fix it NOW, then continue.

# ---------------------------------------------------------------- [0.3]
# CHECK: are the tools in place
which gmx antechamber parmchk2 tleap sqm python
python -c "import rdkit, parmed; print('rdkit', rdkit.__version__, '| parmed', parmed.__version__)"
sysctl -n hw.ncpu        # Mac core count -> for -ntomp in [9.x]

#   Every line must print a path. If you see "not found", the conda environment
#   is not active.

# ---------------------------------------------------------------- [0.4]
# Take a look at what is inside the crystal structure
echo "--- residue names (HETATM) ---"
grep '^HETATM' raw/$PDB.pdb | cut -c18-20 | sort | uniq -c | sort -rn
echo "--- chains ---"
grep '^ATOM' raw/$PDB.pdb | cut -c22 | sort | uniq -c
echo "--- alternate conformation (altloc) ---"
grep -E '^(ATOM|HETATM)' raw/$PDB.pdb | cut -c17 | sort | uniq -c

#   EXPECTED:
#     6G01: EEW (2 copies, chains A and B), CA (4), NAG/BMA/MAN, EDO, HOH
#     5NWE: G39 (4 copies, chains A-D), CA (8), NAG/BMA/MAN/FUC, HOH
#   Only CHAIN A is simulated. The glycans (NAG...) and EDO are discarded.
#   If the altloc column holds A/B, only A is kept.

# ---------------------------------------------------------------- [0.5]
# PYTHON: tools/split_xtal.py  (created below and run immediately)
#   input  : raw/$PDB.pdb
#   output : receptor_xtal.pdb  (chain A protein + pocket waters, chain W)
#            lig_xtal.pdb       (ligand heavy atoms, crystal pose)
#            ca_xtal.pdb        (the Ca2+ ions of chain A)
#   Last argument (5.0): waters within this distance (A) of the ligand heavy
#   atoms are kept.
cat > tools/split_xtal.py << 'PYEOF'
#!/usr/bin/env python3
"""Crystal PDB -> protein chain + pocket waters / ligand / Ca2+

usage: split_xtal.py CRYSTAL.pdb LIGAND_NAME CHAIN WATER_DISTANCE_A
"""
import sys
import math

if len(sys.argv) != 5:
    sys.exit(__doc__)
pdb, lig, chain, cut = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])

L = [l.rstrip("\n").ljust(80) + "\n" for l in open(pdb)
     if l.startswith(("ATOM", "HETATM"))]
ok = lambda l: l[16] in " A"                     # altloc: only A
fix = lambda l: l[:16] + " " + l[17:]
xyz = lambda l: (float(l[30:38]), float(l[38:46]), float(l[46:54]))
elem = lambda l: (l[76:78].strip() or l[12:14].strip()).upper()

prot = [fix(l) for l in L if l.startswith("ATOM") and l[21] == chain and ok(l)]
lig_l = [fix(l) for l in L if l[17:20].strip() == lig and l[21] == chain
         and ok(l) and elem(l) != "H"]
if not prot:
    sys.exit(f"STOP: no protein atom for chain {chain}.")
if not lig_l:
    sys.exit(f"STOP: ligand {lig} not found in chain {chain}.")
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

print(f"protein atoms      : {len(prot)}")
print(f"ligand heavy atoms : {len(lig_l)}   <- MUST BE EEW 22, G39 20")
print(f"pocket water (<= {cut} A): {len(wat)}")
print(f"Ca2+               : {len(ca)}    <- MUST BE 2")
PYEOF

python tools/split_xtal.py raw/$PDB.pdb $LIG A 5.0

#   CHECK: the ligand heavy atom and Ca counts must be as stated above.
#   The pocket water count is typically 5-20. If it comes out 0, increase the
#   distance.


# =============================================================================
# SECTION 1 - LIGAND: CORRECT PROTONATION + PARAMETERS   (2-5 minutes)
# =============================================================================
# WHY A TEMPLATE: a crystal PDB contains NO hydrogens and no bond orders. Tools
# that add H automatically (OpenBabel, Avogadro, antechamber with -nc) can put
# the proton on the WRONG atom while still conserving the net charge; that was
# exactly the previous error.
# Here the bond orders + formal charges come from the SMILES, the coordinates
# from the crystal.
#   EEW: CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)P(=O)([O-])OC
#   G39: CCC(CC)OC1C=C(CC([NH3+])C1NC(C)=O)C(=O)[O-]
# Stereochemistry is deliberately ABSENT from the SMILES: it is read from the
# crystal coordinates.

# ---------------------------------------------------------------- [1.1]
# PYTHON: tools/protonate_lig.py
#   input  : lig_xtal.pdb
#   output : lig_H.mol (with hydrogens, in the crystal pose), lig_charge.txt
cat > tools/protonate_lig.py << 'PYEOF'
#!/usr/bin/env python3
"""Assigns the correct protonation to the crystal ligand from a SMILES template.

usage: protonate_lig.py EEW|G39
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
    sys.exit("STOP: could not read lig_xtal.pdb.")
if xtal.GetNumAtoms() != tmpl.GetNumAtoms():
    sys.exit(f"STOP: heavy atom count mismatch: crystal {xtal.GetNumAtoms()} "
             f"/ template {tmpl.GetNumAtoms()}")

mol = AllChem.AssignBondOrdersFromTemplate(tmpl, xtal)
Chem.AssignStereochemistryFrom3D(mol)
molH = Chem.AddHs(mol, addCoords=True)
Chem.MolToMolFile(molH, "lig_H.mol")
q = Chem.GetFormalCharge(molH)
with open("lig_charge.txt", "w") as f:
    f.write(f"{q}\n")

nH = sum(a.GetSymbol() == "H" for a in molH.GetAtoms())
print(f"structure from crystal : {Chem.MolToSmiles(mol)}")
print(f"net formal charge      : {q:+d}   <- MUST BE 0")
print(f"hydrogen count         : {nH}   <- MUST BE EEW 27, G39 24")
print("--- N / O / P atoms ---")
for a in molH.GetAtoms():
    if a.GetSymbol() in ("N", "O", "P"):
        h = sum(n.GetSymbol() == "H" for n in a.GetNeighbors())
        hv = "".join(sorted(n.GetSymbol() for n in a.GetNeighbors()
                            if n.GetSymbol() != "H"))
        flag = ""
        if a.GetSymbol() == "O" and h > 0:
            flag = "  <- !!! H ON AN O, MUST NOT HAPPEN"
        print(f"  {a.GetSymbol()}{a.GetIdx()+1:<3} q={a.GetFormalCharge():+d}  "
              f"H={h}  heavy nb={hv}{flag}")
PYEOF

python tools/protonate_lig.py $LIG

#   CHECK (THIS IS WHERE THE REAL ERROR IS CAUGHT):
#     N (heavy nb=C)          : q=+1  H=3       <- free amine, NH3+
#     N (heavy nb=CC)         : q=+0  H=1       <- amide
#     O (heavy nb=P or C)     : H=0             <- phosphonate / carboxylate
#     NO O line may carry "!!!".
#   The "More than one matching pattern found" warning is HARMLESS (symmetric
#   O atoms).
#   The SMILES on the first line must show [C@@H]/[C@H] marks: stereochemistry
#   was read.

# ---------------------------------------------------------------- [1.2]
# antechamber: GAFF2 types + AM1-BCC charges
#   maxcyc=0 : the charges are computed on the CRYSTAL geometry. If it were
#   optimised in vacuum, an NH3+ -> O- proton transfer could happen in the
#   zwitterion; we prevent that.
NC=$(cat lig_charge.txt); echo "ligand net charge: $NC"

antechamber -i lig_H.mol -fi mdl -o LIG.mol2 -fo mol2 -c bcc -nc $NC -rn LIG -at gaff2 \
            -ek "qm_theory='AM1', grms_tol=0.0005, scfconv=1.d-10, ndiis_attempts=700, maxcyc=0,"

# ---------------------------------------------------------------- [1.3]
# PYTHON: tools/check_mol2.py   (did antechamber leave the H atoms in place)
cat > tools/check_mol2.py << 'PYEOF'
#!/usr/bin/env python3
"""LIG.mol2: lists the H atoms bonded to N/O/P and the total partial charge."""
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
print(f"total partial charge: {sum(v[2] for v in at.values()):+.4f}   <- MUST BE 0.0000")
for k, (name, typ, q) in at.items():
    if typ[0] in "nop":
        hs = [at[j][0] for j in nb[k] if at[j][1].startswith("h")]
        print(f"  {name:<5} {typ:<4} q={q:+.3f}  bonded H: {len(hs)} {' '.join(hs)}")
PYEOF

python tools/check_mol2.py

#   CHECK:
#     the amine N has type  nz  (GAFF2; n4 in GAFF1) and 3 bonded H
#     the phosphonate / carboxylate O atoms have type  o  and 0 bonded H
#     total partial charge 0.0000 (+-0.001)

# ---------------------------------------------------------------- [1.4]
parmchk2 -i LIG.mol2 -f mol2 -o LIG.frcmod -s gaff2
grep -c ATTN LIG.frcmod
grep -B1 ATTN LIG.frcmod | head -20

#   CHECK: the ATTN count should be 0 or just a few. If they are around the
#   phosphonate/carboxylate or the amine, show them to the supervisor.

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

#   CHECK: grep must return EMPTY, and both files must have been created.


# =============================================================================
# SECTION 2 - LIGAND -> GROMACS + POSITION RESTRAINTS   (10 seconds)
# =============================================================================

# ---------------------------------------------------------------- [2.1]
# PYTHON: tools/amber2gromacs.py
#   output : LIG.gro, LIG_atomtypes.itp, LIG.itp, posre_LIG.itp
#   The posre numbers are the molecule's OWN internal numbers (1..N); heavy
#   atoms are selected by mass, so make_ndx/genrestr are not needed. An
#   #ifdef POSRES block is appended to LIG.itp (the same flag as the protein).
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

print(f"restrained heavy atoms : {len(heavy)}   <- MUST BE EEW 22, G39 20")
print("written                : LIG.gro LIG_atomtypes.itp LIG.itp posre_LIG.itp")
PYEOF

python tools/amber2gromacs.py

# ---------------------------------------------------------------- [2.2]
# CHECK
head -5 LIG_atomtypes.itp
head -6 LIG.itp          # "LIG  3" must appear under [ moleculetype ]
tail -4 LIG.itp          # the #ifdef POSRES block must appear
head -3 LIG.gro          # coordinates must be in the crystal pose, NOT near 0


# =============================================================================
# SECTION 3 - (empty) The crystal waters are ordinary SOL; no separate .itp is
# NEEDED.
# =============================================================================


# =============================================================================
# SECTION 4 - PROTEIN TOPOLOGY   (1 minute)
# =============================================================================

# ---------------------------------------------------------------- [4.1]
#   input  : receptor_xtal.pdb  (protein + pocket waters; NO Ca and no ligand)
#   output : receptor_processed.gro, topol.top, posre.itp
#   The crystal waters go through pdb2gmx because they have no H atoms in the
#   crystal; pdb2gmx adds them. [5.1] will take them from behind the protein
#   and move them BEHIND LIG.
#   -ff : THE SAME force field you used in the previous run
gmx pdb2gmx -f receptor_xtal.pdb -o receptor_processed.gro -p topol.top \
            -i posre.itp -ff amber99sb-ildn -water tip3p -ignh 2>&1 | tee pdb2gmx.log

# ---------------------------------------------------------------- [4.2]
# CHECK 1: the total charge must be an INTEGER
grep -i "Total charge" pdb2gmx.log

# CHECK 2: were the disulfide bridges formed (8-9 bridges expected in
# neuraminidase)
grep -c "Linking CYS" pdb2gmx.log

# CHECK 3: what was assigned to the histidines (take a note for the active site
# His residues)
grep -E "^ *HIS|HISD|HISE|HISH" pdb2gmx.log | head -20

# CHECK 4: did the crystal waters make it in
tail -5 topol.top
#   Under [ molecules ]:  Protein_chain_A 1  and  SOL (or HOH) <pocket water count>
#   The number must be THE SAME as the "pocket water" count in [0.5].


# =============================================================================
# SECTION 5 - ASSEMBLE THE COMPLEX + EDIT TOPOL.TOP   (10 seconds)
# =============================================================================

# ---------------------------------------------------------------- [5.1]
# PYTHON: tools/build_system.py
#   input  : receptor_processed.gro, topol.top, ca_xtal.pdb, LIG.gro
#   output : complex.gro  (Protein / CA / LIG / crystal SOL)
#            topol.top    (backup: topol.top.pdb2gmx)
#            xw_range.txt (the atom number range of the crystal waters)
#   What it does to topol.top:
#     1) #include "LIG_atomtypes.itp"  -> IMMEDIATELY AFTER forcefield.itp
#     2) #include "LIG.itp"            -> BEFORE the water topology
#     3) [ molecules ]: the SOL line pdb2gmx wrote after the protein is deleted,
#        and  CA n / LIG 1 / SOL <crystal water>  is appended at the end
#   THE ORDER IS CRITICAL: the [ molecules ] order is the same as the atom order
#   in the .gro.
cat > tools/build_system.py << 'PYEOF'
#!/usr/bin/env python3
"""Protein + Ca2+ + LIG + crystal waters (SOL) -> complex.gro, topol.top, xw_range.txt"""
import os
import shutil
import sys

GRO = "receptor_processed.gro"
WATER = ("SOL", "HOH", "WAT")       # the water name can vary with the pdb2gmx version
for need in (GRO, "topol.top", "LIG.gro", "ca_xtal.pdb", "LIG.itp", "LIG_atomtypes.itp"):
    if not os.path.exists(need):
        sys.exit("STOP: missing file: " + need)

top = open("topol.top").read()
if "LIG_atomtypes.itp" in top:
    sys.exit("STOP: topol.top has already been edited. To start over: cp topol.top.pdb2gmx topol.top")


def read_gro(fn):
    L = open(fn).read().splitlines()
    n = int(L[1])
    return L[2:2 + n], L[2 + n]


def parse(l):
    return [int(l[0:5]), l[5:10].strip(), l[10:15].strip(),
            float(l[20:28]), float(l[28:36]), float(l[36:44])]


# --- crystal water count in topol.top (pdb2gmx's [ molecules ] line) ---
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
    sys.exit(f"STOP: {nxw} waters ({len(wat)} atoms) in the .gro, {n_top} waters in topol.top.")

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
        continue                     # water line after the protein -> moved to the end
    new.append(l)
    if not t_ok and s.startswith("#include") and "forcefield.itp" in s:
        new += ["", "; GAFF2 atom types (ligand)", '#include "LIG_atomtypes.itp"']
        t_ok = True
if not (t_ok and i_ok):
    sys.exit("STOP: topol.top is not in the expected format (no forcefield.itp / tip3p.itp include)")
if nca:
    new.append(f"CA{nca:>18d}")
new.append(f"LIG{1:>17d}")
if nxw:
    new.append(f"SOL{nxw:>17d}")
open("topol.top", "w").write("\n".join(new) + "\n")

ph = [(a[3], a[4], a[5]) for a in prot if not a[2].startswith("H")]
lh = [(a[3], a[4], a[5]) for a in out if a[1] == "LIG" and not a[2].startswith("H")]
d = min(((p[0]-q[0])**2 + (p[1]-q[1])**2 + (p[2]-q[2])**2) ** 0.5 for p in ph for q in lh)

print(f"complex.gro atoms  : {len(out)}")
print(f"Ca2+               : {nca}")
print(f"LIG atoms          : {len(lig)}")
print(f"crystal water (SOL): {nxw}   <- MUST BE THE SAME as the pocket water count in [0.5]")
print(f"crystal water atoms: {xw_first}-{xw_last}  (xw_range.txt)")
print(f"LIG-protein min dist: {d:.3f} nm   <- MUST BE 0.25-0.40 (in the pocket)")
PYEOF

python3 tools/build_system.py

# ---------------------------------------------------------------- [5.2]
# PYTHON: tools/check_consistency.py   (.gro <-> topol.top, non-protein counts)
cat > tools/check_consistency.py << 'PYEOF'
#!/usr/bin/env python3
"""Do the CA/LIG/SOL/NA/CL counts in [ molecules ] match the .gro.

usage: check_consistency.py FILE.gro topol.top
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
print(f"{'molecule':<16}{'topol.top':>10}{'gro':>8}")
for name, k in mol.items():
    if name.startswith("Protein"):
        print(f"{name:<16}{k:>10}{'-':>8}")
        continue
    flag = "" if cnt[name] == k else "   <- !!! MISMATCH"
    bad |= bool(flag)
    print(f"{name:<16}{k:>10}{cnt[name]:>8}{flag}")
print("RESULT: " + ("PROBLEM FOUND" if bad else "consistent"))
PYEOF

python3 tools/check_consistency.py complex.gro topol.top
tail -6 topol.top

#   Expected order, and the result "consistent":
#     Protein_chain_A   1
#     CA                2
#     LIG               1
#     SOL               <pocket water count>   <- the crystal waters
#   There must be NO second SOL line and no NA/CL yet.


# =============================================================================
# SECTION 6 - BOX + WATER   (1-2 minutes)
# =============================================================================

# ---------------------------------------------------------------- [6.1]
cp topol.top topol.top.pre_solvate
#   -d : THE SAME value you used in the previous run (the two systems will be
#   compared)
gmx editconf -f complex.gro -o complex_box.gro -c -d 1.2 -bt cubic

# ---------------------------------------------------------------- [6.2]
gmx solvate -cp complex_box.gro -cs spc216.gro -o solv.gro -p topol.top

# ---------------------------------------------------------------- [6.3]
# CHECK
python tools/check_consistency.py solv.gro topol.top
#   There must now be TWO SOL lines: first the crystal one (the pocket water
#   count), then the bulk water added by solvate. The SOL total in the table is
#   the sum of the two.


# =============================================================================
# SECTION 7 - IONS   (1 minute)
# =============================================================================

# ---------------------------------------------------------------- [7.1]
cat > mdp/ions.mdp << 'EOF'
; only to produce a .tpr for genion, not a real run
integrator     = steep
nsteps         = 0
cutoff-scheme  = Verlet
pbc            = xyz
coulombtype    = PME
rcoulomb       = 1.0
rvdw           = 1.0
EOF

# ---------------------------------------------------------------- [7.2]
cp topol.top topol.top.pre_genion
gmx grompp -f mdp/ions.mdp -po ions.out.mdp -c solv.gro -r solv.gro \
           -p topol.top -o ions.tpr -maxwarn 1

#   ONLY the bulk water group is handed to genion (the crystal waters are
#   excluded).
#   Because the crystal waters come BEFORE the bulk, their atom numbers do not
#   change.
#   genion decreases the LAST SOL line (the bulk one) in topol.top.
read XW_FIRST XW_LAST < xw_range.txt; echo "crystal water atoms: $XW_FIRST-$XW_LAST"
gmx select -s solv.gro -on bulk_sol.ndx \
    -select "\"BulkSOL\" resname SOL and not atomnr $XW_FIRST to $XW_LAST"

echo BulkSOL | gmx genion -s ions.tpr -n bulk_sol.ndx -o conf_ionized.gro -p topol.top \
                          -pname NA -nname CL -neutral -conc 0.15


cp topol.top.pre_genion topol.top
read XW_FIRST XW_LAST < xw_range.txt; echo "crystal water atoms: $XW_FIRST-$XW_LAST"
gmx select -s solv.gro -on bulk_sol.ndx -select "\"SOL\" resname SOL and not atomnr $XW_FIRST to $XW_LAST"
echo SOL | gmx genion -s ions.tpr -n bulk_sol.ndx -o conf_ionized.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15

#   NOTE: Ca2+ (+4 in total) is included in the neutralisation; getting a
#   different number of NA/CL than in the previous run is NORMAL (if there was
#   no Ca in the previous run).

# ---------------------------------------------------------------- [7.3]
# CHECK 1: do the counts match
python3 tools/check_consistency.py conf_ionized.gro topol.top
tail -6 topol.top
#   The crystal SOL line must stay THE SAME as in [5.2]; only the LAST SOL line
#   may decrease.

# CHECK 2: are the crystal waters exactly in place (coordinate comparison)
diff <(sed -n "$((XW_FIRST+2)),$((XW_LAST+2))p" solv.gro         | cut -c6-44) \
     <(sed -n "$((XW_FIRST+2)),$((XW_LAST+2))p" conf_ionized.gro | cut -c6-44) \
  && echo "crystal waters IN PLACE" || echo "!!! CRYSTAL WATER HAS CHANGED"
#   If it says "HAS CHANGED": cp topol.top.pre_genion topol.top  and repeat [7.2].


# =============================================================================
# SECTION 8 - INDEX GROUPS   (10 seconds)
# =============================================================================
# tc-grps in the mdp files:  Protein_LIG  /  Water_and_ions
#   Protein_LIG     = protein + LIG + Ca2+ (the Ca is bound to the protein)
#   Water_and_ions  = everything else (crystal + bulk SOL, NA, CL)
#   Crystal_water      = only the crystal waters (for the analysis, from
#                     xw_range.txt)
# gmx select instead of make_ndx: so that Ca goes into Protein_LIG and the
# crystal water group is built in a single command.

# ---------------------------------------------------------------- [8.1]
read XW_FIRST XW_LAST < xw_range.txt
gmx select -s conf_ionized.gro -on index.ndx -select "\"System\" all; \"Protein\" group \"Protein\"; \"LIG\" resname LIG; \"Calcium\" resname CA; \"Crystal_water\" atomnr $XW_FIRST to $XW_LAST; \"Protein_LIG\" group \"Protein\" or resname LIG CA; \"Water_and_ions\" not (group \"Protein\" or resname LIG CA)"

# ---------------------------------------------------------------- [8.2]
# CHECK: were the groups created
grep "^\[" index.ndx

#   7 groups must appear: System Protein LIG Calcium Crystal_water Protein_LIG Water_and_ions


# #############################################################################
#   INPUT PREPARATION FINISHED.
#   What you have:  conf_ionized.gro   topol.top   index.ndx
#   SECTIONS 9-11, equilibration: runs on the Mac (NO GPU flag).
#   <<< REPLACE the -ntomp value with the core count you saw in [0.3]
# #############################################################################


# =============================================================================
# SECTION 9 - MINIMISATION
# =============================================================================

# ---------------------------------------------------------------- [9.1]
gmx grompp -f mdp/em.mdp -c conf_ionized.gro -r conf_ionized.gro \
           -p topol.top -n index.ndx -o em.tpr -maxwarn 1
gmx mdrun -deffnm em -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [9.2]
# CHECK: Fmax < 1000 kJ/mol/nm, potential energy large and negative
tail -12 em.log


# =============================================================================
# SECTION 10 - NVT + NPT (RESTRAINED)
# =============================================================================

# ---------------------------------------------------------------- [10.1]
gmx grompp -f mdp/nvt.mdp -c em.gro -r em.gro \
           -p topol.top -n index.ndx -o nvt.tpr -maxwarn 1
gmx mdrun -deffnm nvt -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [10.2]
# CHECK: the temperature must settle onto a plateau
echo Temperature | gmx energy -f nvt.edr -o temperature.xvg | tail -3

# ---------------------------------------------------------------- [10.3]
gmx grompp -f mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt \
           -p topol.top -n index.ndx -o npt.tpr -maxwarn 1
gmx mdrun -deffnm npt -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [10.4]
# CHECK: density ~1000-1020 kg/m3
echo Density | gmx energy -f npt.edr -o density.xvg | tail -3


# =============================================================================
# SECTION 11 - NPT UNRESTRAINED   (THE MOST CRITICAL CHECKPOINT)
# =============================================================================
# If the ligand or the Ca is going to cause trouble, you want to find out BEFORE
# spending 100 ns of production on it.

# ---------------------------------------------------------------- [11.1]
gmx grompp -f mdp/npt-norest.mdp -c npt.gro -r npt.gro -t npt.cpt \
           -p topol.top -n index.ndx -o npt-norest.tpr -maxwarn 1
gmx mdrun -deffnm npt-norest -ntmpi 1 -ntomp 8

# ---------------------------------------------------------------- [11.2]
# CHECK: is the ligand still in the pocket
printf "Protein\nLIG\n" | gmx mindist -s npt-norest.tpr -f npt-norest.xtc \
        -n index.ndx -od mindist_lig.xvg
tail -5 mindist_lig.xvg
#   The distance must stay in the 0.2-0.4 nm band.

# ---------------------------------------------------------------- [11.3]
# CHECK: is the Ca2+ coordination preserved
printf "Calcium\nProtein\n" | gmx mindist -s npt-norest.tpr -f npt-norest.xtc \
        -n index.ndx -od mindist_ca.xvg
tail -5 mindist_ca.xvg
#   It must stay steady around ~0.23-0.26 nm.

# ---------------------------------------------------------------- [11.4]
# CHECK: are the crystal waters next to the ligand (per frame, the number of
# crystal water oxygens within 0.35 nm of LIG)
read XW_FIRST XW_LAST < xw_range.txt
gmx select -s npt-norest.tpr -f npt-norest.xtc \
    -select "atomnr $XW_FIRST to $XW_LAST and name OW and within 0.35 of resname LIG" \
    -os xw_near_lig.xvg
tail -5 xw_near_lig.xvg
#   For the bridging waters the count should mostly stay constant. A small drop
#   is NOT an error on its own (a crystal water can exchange with bulk water).


# =============================================================================
# SECTION 12 - PRODUCTION INPUT (Mac) -> PRODUCTION (SERVER)
# =============================================================================

# ---------------------------------------------------------------- [12.1]
# On the Mac: prepare md.tpr
gmx grompp -f mdp/md.mdp -c npt-norest.gro -r npt-norest.gro -t npt-norest.cpt \
           -p topol.top -n index.ndx -o md.tpr -maxwarn 2

#   CHECK: was md.tpr created, and how many steps
gmx dump -s md.tpr 2>/dev/null | grep -E "^ *nsteps|^ *nstxout-compressed"
#   nsteps / nstxout-compressed must be 50000.

# ---------------------------------------------------------------- [12.2]
# Move ONLY these two files to the server:
#   md.tpr   index.ndx
# Example (with your own user/server name):
#   scp md.tpr index.ndx user@server:/path/$PDB/

# ---------------------------------------------------------------- [12.3]
# ON THE SERVER: production (nohup: so it does not die when the terminal is
# closed)
#   <<< -ntomp and -gpu_id according to your server
nohup gmx mdrun -deffnm md -ntmpi 1 -ntomp 8 -gpu_id 0 \
                -nb gpu -pme gpu -bonded gpu > md.out 2>&1 &

# ---------------------------------------------------------------- [12.4]
# ON THE SERVER: watch the progress (Ctrl+C to exit, the run continues)
tail -f md.log

# If it is interrupted, continue from where it stopped:
# gmx mdrun -deffnm md -cpi md.cpt -append -ntmpi 1 -ntomp 8 -gpu_id 0 -nb gpu -pme gpu -bonded gpu


# =============================================================================
# SECTION 13 - 50,000 FRAMES -> 1,000 FRAMES + PBC CORRECTION   (on the server)
# =============================================================================

# ---------------------------------------------------------------- [13.1]
# CHECK: how many frames are there
gmx check -f md.xtc 2>&1 | grep -E "^Coords|^Step"

# ---------------------------------------------------------------- [13.2]
# Every 50th frame (-skip 50) + make the molecules whole + centre the complex
#   1st question: centering group = Protein_LIG    2nd question: output group = System
printf "Protein_LIG\nSystem\n" | gmx trjconv -s md.tpr -f md.xtc -n index.ndx \
        -o md_1000fr.xtc -skip 50 -pbc mol -center -ur compact

# ---------------------------------------------------------------- [13.3]
# Remove rotation/translation
printf "Protein\nSystem\n" | gmx trjconv -s md.tpr -f md_1000fr.xtc -n index.ndx \
        -o md_1000fr_fit.xtc -fit rot+trans

# ---------------------------------------------------------------- [13.4]
# Reference structure (to load into ChimeraX/VMD)
printf "Protein_LIG\nSystem\n" | gmx trjconv -s md.tpr -f md.xtc -n index.ndx \
        -o md_first.gro -pbc mol -center -ur compact -dump 0

# ---------------------------------------------------------------- [13.5]
# CHECK: there must be 1000 (or 1001) frames
gmx check -f md_1000fr_fit.xtc 2>&1 | grep -E "^Coords|^Step"


# #############################################################################
# EMERGENCY BLOCKS - NOT NEEDED in the normal flow
# #############################################################################

# ---------------------------------------------------------------- [S.1]
# If [1.1] reports "heavy atom count mismatch"
#   Either the ligand has a missing atom in the crystal, or the wrong copy was
#   taken.
#   grep " $LIG A" raw/$PDB.pdb | head -30
#   If one copy is incomplete, try [0.5] with chain B (... $LIG B 5.0) - but then
#   the PROTEIN becomes chain B as well, which is consistent.

# ---------------------------------------------------------------- [S.2]
# If an O line in the [1.1] output carries "!!!", or the amine N has H=2
#   then the SMILES template was selected for the wrong ligand:
#   echo $LIG   -> must be EEW (6G01) or G39 (5NWE). Paste [0.1] again.

# ---------------------------------------------------------------- [S.3]
# If [5.1] says "topol.top has already been edited" and you want to start over:
#   cp topol.top.pdb2gmx topol.top
#   python tools/build_system.py

# ---------------------------------------------------------------- [S.3b]
# If genion says "The solvent group ... is not continuous"
#   The crystal waters are not after LIG. [5.1] may have run with an old version:
#   cp topol.top.pdb2gmx topol.top  and repeat from [5.1] onwards.

# ---------------------------------------------------------------- [S.4]
# If the water count after [6.2] came out too large: DO NOT DELETE BY HAND.
#   cp topol.top.pre_solvate topol.top
#   Go back to [6.1] and lower the -d value.

# ---------------------------------------------------------------- [S.5]
# grompp "number of coordinates in coordinate file does not match topology"
#   python tools/check_consistency.py <the current .gro> topol.top
#   It shows the MISMATCHING line. The most common cause: a block was run twice.
#   Go back to the relevant backup (topol.top.pdb2gmx / .pre_solvate /
#   .pre_genion).

# ---------------------------------------------------------------- [S.6]
# grompp "Atomtype xx not found"  -> the LIG_atomtypes.itp include order is wrong.
#   grep -n include topol.top
#   LIG_atomtypes.itp must come IMMEDIATELY AFTER forcefield.itp and BEFORE all
#   the [ moleculetype ] blocks. If it does not: [S.3].

# ---------------------------------------------------------------- [S.7]
# If you want a clean start from scratch (raw/, mdp/, tools/ are kept):
#   rm -f receptor_xtal.pdb lig_xtal.pdb ca_xtal.pdb lig_H.mol lig_charge.txt \
#         LIG.* LIG_*.itp XWT.itp posre*.itp *.ndx xw_range.txt tleap.in tleap.log \
#         ANTECHAMBER* ATOMTYPE.INP sqm.* *.gro *.top *.top.* *.tpr *.log \
#         *.edr *.xtc *.trr *.cpt *.xvg mdp/ions.mdp ions.out.mdp
#   ls    # raw/ mdp/ tools/ must remain
