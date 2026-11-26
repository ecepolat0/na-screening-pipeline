#!/usr/bin/env python3
"""
Splits the FULL .top file produced by ParmEd into two pieces that GROMACS can
#include.

Usage:  python split_ligand_itp.py LIG_full.top LIG

Produces:
  LIG_atomtypes.itp -> [ atomtypes ] only (included in topol.top IMMEDIATELY
                       AFTER forcefield.itp, because GROMACS must see all atom
                       types before any [moleculetype])
  LIG.itp           -> the [ moleculetype ] .. [ dihedrals ] block + posre ifdef

Dropped (already present in topol.top, duplicating them raises an error):
  [ defaults ], [ system ], [ molecules ]
"""
import re
import sys

src = sys.argv[1] if len(sys.argv) > 1 else "LIG_full.top"
resname = sys.argv[2] if len(sys.argv) > 2 else "LIG"

SECTION = re.compile(r"^\s*\[\s*([A-Za-z0-9_]+)\s*\]")

with open(src) as fh:
    lines = fh.read().splitlines()

sections = []          # [(name, [lines]), ...]
current = ("header", [])
for ln in lines:
    m = SECTION.match(ln)
    if m:
        sections.append(current)
        current = (m.group(1).lower(), [ln])
    else:
        current[1].append(ln)
sections.append(current)

DROP = {"defaults", "system", "molecules", "header"}

atomtypes = []
mol_block = []
mol_name = None

for name, body in sections:
    # EVERY section ending in "...types" is a parameter section (atomtypes,
    # bondtypes, angletypes, dihedraltypes, pairtypes...). Such a section
    # cannot go INSIDE the [ moleculetype ] block, it must go to a separate file.
    if name.endswith("types"):
        atomtypes.extend(body)
    elif name in DROP:
        continue
    else:
        if name == "moleculetype":
            # capture the moleculetype name (the first non-comment line)
            for b in body[1:]:
                s = b.split(";")[0].strip()
                if s:
                    mol_name = s.split()[0]
                    break
        mol_block.extend(body)

if not atomtypes:
    sys.exit("ERROR: [ atomtypes ] not found. The ParmEd output is not as expected.")
if not any(l.strip().lower().startswith("[ atomtypes") for l in atomtypes):
    sys.exit("ERROR: there are parameter sections but no [ atomtypes ]. Check the output.")
if not mol_block:
    sys.exit("ERROR: [ moleculetype ] not found.")

with open("LIG_atomtypes.itp", "w") as fh:
    fh.write("; GAFF2 atom types - extracted from the ParmEd output\n")
    fh.write("; must come IMMEDIATELY AFTER the forcefield.itp include in topol.top\n")
    fh.write("\n".join(atomtypes).rstrip() + "\n")

with open("LIG.itp", "w") as fh:
    fh.write("; Ligand molecule definition - extracted from the ParmEd output\n")
    fh.write("\n".join(mol_block).rstrip() + "\n\n")
    fh.write("; Position restraints that hold the ligand in place during equilibration.\n")
    fh.write("; Activated when grompp is given -DPOSRES_LIG (via 'define' in the mdp).\n")
    fh.write("#ifdef POSRES_LIG\n")
    fh.write('#include "posre_LIG.itp"\n')
    fh.write("#endif\n")

print("Written: LIG_atomtypes.itp  (%d lines)" % len(atomtypes))
print("Written: LIG.itp            (moleculetype name: %s)" % mol_name)
if mol_name and mol_name != resname:
    print()
    print("!!! CAUTION: the moleculetype name is '%s' but you expect '%s'." % (mol_name, resname))
    print("!!! '%s' must be written in the [ molecules ] section of topol.top." % mol_name)
    print("!!! run patch_topology.py with that name: python patch_topology.py topol.top %s" % mol_name)
