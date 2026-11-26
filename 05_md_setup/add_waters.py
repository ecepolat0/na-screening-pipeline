#!/usr/bin/env python3
"""Kaynak kompleksteki kristal/koprü sularini complex.gro'nun SONUNA ekler
ve topol.top'un [ molecules ] bolumune SOL satirini yazar.

Kullanim:
    python tools/add_waters.py <kaynak.pdb> <complex.gro> <topol.top>

Sular EN SONA, ligandin ardina eklenir. Boylece gmx solvate'in ekleyecegi
yeni sularla bitisik olurlar ve [ molecules ] sirasi .gro ile tutarli kalir.
SOLVATE'TEN ONCE calistir.
"""
import sys, shutil

pdb, gro, top = sys.argv[1], sys.argv[2], sys.argv[3]
NAME = {"O": "OW", "H1": "HW1", "H2": "HW2"}   # Amber WAT -> GROMACS tip3p

# --- 1) kaynak PDB'den sulari oku (A -> nm) ---------------------------------
waters, cur, curnum = [], [], None
for l in open(pdb):
    if not l.startswith(("ATOM  ", "HETATM")) or l[17:20].strip() not in ("WAT", "HOH"):
        continue
    num, an = l[22:26].strip(), l[12:16].strip()
    if an not in NAME:
        sys.exit(f"DUR: beklenmeyen su atomu '{an}'. Beklenen: O, H1, H2")
    if num != curnum and cur:
        waters.append(cur); cur = []
    curnum = num
    cur.append((NAME[an], float(l[30:38])/10, float(l[38:46])/10, float(l[46:54])/10))
if cur:
    waters.append(cur)

if not waters:
    sys.exit("DUR: kaynak PDB'de WAT/HOH bulunamadi.")
for w in waters:
    if len(w) != 3:
        sys.exit(f"DUR: eksik su molekulu ({len(w)} atom). Hidrojenleri kontrol et.")

# --- 2) complex.gro'yu oku --------------------------------------------------
lines = open(gro).read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
if len(body) != natoms:
    sys.exit(f"DUR: {gro} bozuk. Baslik {natoms} diyor, {len(body)} atom satiri var.")

last_res = int(body[-1][0:5])
shutil.copy(gro, gro + ".su_oncesi")

for i, w in enumerate(waters, start=1):
    resnum = (last_res + i) % 100000
    for an, x, y, z in w:
        natoms += 1
        body.append(f"{resnum:5d}{'SOL':<5s}{an:>5s}{natoms % 100000:5d}"
                    f"{x:8.3f}{y:8.3f}{z:8.3f}")

with open(gro, "w") as f:
    f.write(title + "\n" + f"{natoms:5d}\n" + "\n".join(body) + "\n" + box + "\n")

# --- 3) topol.top [ molecules ] sonuna SOL ekle -----------------------------
tl = open(top).read().splitlines()
if any(l.split()[:1] == ["SOL"] for l in tl if l.strip() and not l.startswith(";")):
    sys.exit("DUR: topol.top'ta zaten SOL satiri var. Solvate'i geri al:\n"
             "     cp topol.top.solvate_oncesi topol.top")
shutil.copy(top, top + ".su_oncesi")
tl.append(f"SOL{len(waters):>18d}")
open(top, "w").write("\n".join(tl) + "\n")

print(f"eklenen su molekulu : {len(waters)}")
print(f"{gro} yeni atom sayisi : {natoms}")
print(f"yedekler            : {gro}.su_oncesi  {top}.su_oncesi")
