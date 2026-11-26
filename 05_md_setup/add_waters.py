#!/usr/bin/env python3
"""Appends the crystal/bridging waters of the source complex to the END of
complex.gro and writes the SOL line into the [ molecules ] section of topol.top.

Usage:
    python tools/add_waters.py <source.pdb> <complex.gro> <topol.top>

The waters go RIGHT AT THE END, after the ligand. That way they end up adjacent
to the new waters gmx solvate will add, and the [ molecules ] order stays
consistent with the .gro.
RUN THIS BEFORE SOLVATE.
"""
import sys, shutil

pdb, gro, top = sys.argv[1], sys.argv[2], sys.argv[3]
NAME = {"O": "OW", "H1": "HW1", "H2": "HW2"}   # Amber WAT -> GROMACS tip3p

# --- 1) read the waters from the source PDB (A -> nm) -----------------------
waters, cur, curnum = [], [], None
for l in open(pdb):
    if not l.startswith(("ATOM  ", "HETATM")) or l[17:20].strip() not in ("WAT", "HOH"):
        continue
    num, an = l[22:26].strip(), l[12:16].strip()
    if an not in NAME:
        sys.exit(f"STOP: unexpected water atom '{an}'. Expected: O, H1, H2")
    if num != curnum and cur:
        waters.append(cur); cur = []
    curnum = num
    cur.append((NAME[an], float(l[30:38])/10, float(l[38:46])/10, float(l[46:54])/10))
if cur:
    waters.append(cur)

if not waters:
    sys.exit("STOP: no WAT/HOH found in the source PDB.")
for w in waters:
    if len(w) != 3:
        sys.exit(f"STOP: incomplete water molecule ({len(w)} atoms). Check the hydrogens.")

# --- 2) read complex.gro ----------------------------------------------------
lines = open(gro).read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
if len(body) != natoms:
    sys.exit(f"STOP: {gro} is corrupt. The header says {natoms} but there are {len(body)} atom lines.")

last_res = int(body[-1][0:5])
shutil.copy(gro, gro + ".pre_water")

for i, w in enumerate(waters, start=1):
    resnum = (last_res + i) % 100000
    for an, x, y, z in w:
        natoms += 1
        body.append(f"{resnum:5d}{'SOL':<5s}{an:>5s}{natoms % 100000:5d}"
                    f"{x:8.3f}{y:8.3f}{z:8.3f}")

with open(gro, "w") as f:
    f.write(title + "\n" + f"{natoms:5d}\n" + "\n".join(body) + "\n" + box + "\n")

# --- 3) append SOL at the end of [ molecules ] in topol.top -----------------
tl = open(top).read().splitlines()
if any(l.split()[:1] == ["SOL"] for l in tl if l.strip() and not l.startswith(";")):
    sys.exit("STOP: topol.top already has a SOL line. Undo solvate:\n"
             "     cp topol.top.pre_solvate topol.top")
shutil.copy(top, top + ".pre_water")
tl.append(f"SOL{len(waters):>18d}")
open(top, "w").write("\n".join(tl) + "\n")

print(f"water molecules added : {len(waters)}")
print(f"{gro} new atom count  : {natoms}")
print(f"backups               : {gro}.pre_water  {top}.pre_water")
