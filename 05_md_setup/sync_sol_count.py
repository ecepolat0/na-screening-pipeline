#!/usr/bin/env python3
"""
COUNTS the molecules in a .gro file and fixes the [ molecules ] section of
topol.top to match.

Usage: python sync_sol_count.py solv_clean.gro topol.top

ALWAYS run this after deleting water molecules (by hand or with gmx select).
Otherwise grompp says:
  "number of coordinates in coordinate file does not match topology"
That is exactly the error this fixes.

Note: it only updates SOLVENT molecules such as SOL / NA / CL. It does not
touch the protein and ligand lines (their counts should not have changed).
"""
import shutil
import sys
from collections import OrderedDict

gro = sys.argv[1] if len(sys.argv) > 1 else "solv.gro"
top = sys.argv[2] if len(sys.argv) > 2 else "topol.top"

# --- count the residues in the .gro (preserving order) ---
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

print("--- molecule counts in %s ---" % gro)
for k, v in counts.items():
    print("  %-8s %8d" % (k, v))

# --- update topol.top ---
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
                continue          # if none are left, drop the line entirely
            out.append("%-15s %d" % (name, new))
            continue
    out.append(ln)

open(top, "w").write("\n".join(out) + "\n")

print()
if changed:
    for name, old, new in changed:
        print("  %s: %s -> %d  (updated)" % (name, old, new))
else:
    print("  No change needed, it was already consistent.")
print("\n%s updated (backup: %s.bak)" % (top, top))
