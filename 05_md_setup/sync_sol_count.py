#!/usr/bin/env python3
"""
.gro dosyasini SAYAR ve topol.top'un [ molecules ] bolumunu ona gore duzeltir.

Kullanim: python sync_sol_count.py solv_clean.gro topol.top

Su molekulu sildikten sonra (elle ya da gmx select ile) MUTLAKA bunu calistir.
Aksi halde grompp:
  "number of coordinates in coordinate file does not match topology"
der. Senin aldigin hata bu.

Not: sadece SOL / NA / CL gibi COZUCU molekulleri gunceller. Protein ve
ligand satirlarina dokunmaz (onlarin sayisi degismemeli zaten).
"""
import shutil
import sys
from collections import OrderedDict

gro = sys.argv[1] if len(sys.argv) > 1 else "solv.gro"
top = sys.argv[2] if len(sys.argv) > 2 else "topol.top"

# --- .gro'daki residue'leri say (sirayi koruyarak) ---
counts = OrderedDict()
with open(gro) as fh:
    lines = fh.read().splitlines()
n = int(lines[1].strip())
prev = None
for ln in lines[2:2 + n]:
    key = (ln[0:5], ln[5:10].strip())
    if key != prev:
        counts[key[1]] = counts.get(key[1], 0) + 1
        prev = key

print("--- %s icindeki molekul sayilari ---" % gro)
for k, v in counts.items():
    print("  %-8s %8d" % (k, v))

# --- topol.top'u guncelle ---
SOLVENT = {"SOL", "HOH", "WAT", "NA", "CL", "K", "MG", "CA", "NA+", "CL-"}
shutil.copy(top, top + ".bak")

out = []
in_mol = False
changed = []
for ln in open(top).read().splitlines():
    s = ln.strip()
    if s.lower().startswith("[ molecules"):
        in_mol = True
        out.append(ln)
        continue
    if in_mol and s.startswith("["):
        in_mol = False
    if in_mol and s and not s.startswith(";"):
        parts = s.split()
        if len(parts) >= 2 and parts[0].upper() in SOLVENT:
            name = parts[0]
            new = counts.get(name, counts.get(name.upper(), 0))
            if str(new) != parts[1]:
                changed.append((name, parts[1], new))
            if new == 0:
                continue          # hic kalmadiysa satiri tamamen sil
            out.append("%-15s %d" % (name, new))
            continue
    out.append(ln)

open(top, "w").write("\n".join(out) + "\n")

print()
if changed:
    for name, old, new in changed:
        print("  %s: %s -> %d  (guncellendi)" % (name, old, new))
else:
    print("  Degisiklik gerekmedi, zaten tutarliydi.")
print("\n%s guncellendi (yedek: %s.bak)" % (top, top))
