#!/usr/bin/env python3
"""
Introduces the ligand to topol.top.

Usage: python patch_topology.py topol.top LIG

The three things it does:
  1) IMMEDIATELY AFTER the forcefield.itp include:  #include "LIG_atomtypes.itp"
     (GROMACS must see the atom types before any molecule)
  2) IMMEDIATELY BEFORE the water topology:         #include "LIG.itp"
  3) at the END of the [ molecules ] section:       LIG   1

THE ORDER IS CRITICAL: the order in the [ molecules ] section must match the
atom order in the .gro file EXACTLY. Since complex.gro = protein + ligand, the
"LIG 1" line must come after the protein line and before water/ions.
That is why you run this script BEFORE solvate/genion.
"""
import shutil
import sys

top = sys.argv[1] if len(sys.argv) > 1 else "topol.top"
lig = sys.argv[2] if len(sys.argv) > 2 else "LIG"

shutil.copy(top, top + ".bak")
lines = open(top).read().splitlines()

if any('LIG.itp' in l for l in lines):
    sys.exit("This topol.top looks already patched. Exiting (so as not to break it).")

# If [ molecules ] already holds SOL/NA/CL, solvate/genion has already run.
# At that point appending "LIG 1" at the end breaks the ORDER (in the .gro the
# ligand comes before water) -> grompp silently builds a wrong topology. Block it.
_inmol = False
for l in lines:
    t = l.strip()
    if t.lower().startswith('[ molecules'):
        _inmol = True
        continue
    if _inmol and t.startswith('['):
        _inmol = False
    if _inmol and t and not t.startswith(';'):
        if t.split()[0].upper() in ('SOL', 'HOH', 'WAT', 'NA', 'CL', 'K', 'MG'):
            sys.exit("ERROR: topol.top already contains solvent (%s).\n"
                     "      You must run this script BEFORE solvate.\n"
                     "      Start again from pdb2gmx." % t.split()[0])

out = []
done_at = False
done_itp = False

for ln in lines:
    low = ln.lower()

    # 2) the ligand itp, before the water topology
    if (not done_itp) and (
            low.strip().startswith('; include water topology')
            or ('#include' in low and ('tip3p.itp' in low or 'spc' in low
                                       or 'water' in low))):
        out.append('; ---- ligand molecule definition (merge_gro/patch_topology) ----')
        out.append('#include "LIG.itp"')
        out.append('')
        done_itp = True

    out.append(ln)

    # 1) atom types, immediately after the force field
    if (not done_at) and '#include' in low and 'forcefield.itp' in low:
        out.append('')
        out.append('; ---- GAFF2 ligand atom types (IMMEDIATELY AFTER the FF include) ----')
        out.append('#include "LIG_atomtypes.itp"')
        done_at = True

if not done_at:
    sys.exit("ERROR: the forcefield.itp include line was not found. topol.top is in an unexpected format.")
if not done_itp:
    # if there is no water include, insert before [ system ]
    idx = next((i for i, l in enumerate(out) if l.strip().lower().startswith('[ system')), None)
    if idx is None:
        sys.exit("ERROR: could not work out where to put the ligand itp.")
    out[idx:idx] = ['#include "LIG.itp"', '']

# 3) the ligand at the end of [ molecules ]
out.append('%-15s 1' % lig)

open(top, 'w').write("\n".join(out) + "\n")

print("%s updated (backup: %s.bak)" % (top, top))
print()
print("the [ molecules ] section should now look like this:")
seen = False
for l in out:
    if l.strip().lower().startswith('[ molecules'):
        seen = True
    if seen:
        print("   " + l)
