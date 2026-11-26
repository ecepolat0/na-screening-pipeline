#!/usr/bin/env python3
"""
reorder_gro.py - moves a residue block inside a .gro file to another position.

Usage:
    python tools/reorder_gro.py solv.gro LIG 5820 solv_ordered.gro
                                 |        |    |     |
                                 |        |    |     output
                                 |        |    place it AFTER this atom number
                                 |        name of the residue to move
                                 input

WHY: gmx genion says "Select a continuous group of solvent molecules".
That is, the solvent group you pick must be an UNBROKEN block of atoms.
If the ligand sits BETWEEN the crystal water and the bulk water, the water
block is split in two and genion will not run. Moving the ligand ahead of all
the waters makes them one contiguous piece and the problem goes away.

IT DOES NOT TOUCH the coordinates. It only changes the order of the lines and
rewrites the atom/residue numbers.
"""
import sys


def fail(m):
    sys.exit("\n[HATA] " + m + "\n")


if len(sys.argv) != 5:
    sys.exit(__doc__)

src, resname, after, dst = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]

lines = open(src).read().splitlines()
n = int(lines[1].strip())
atoms = lines[2:2 + n]
box = lines[2 + n]
if len(atoms) != n:
    fail("%s: the header says %d atoms but the file does not have that many lines." % (src, n))

# the block to move
blok = [l for l in atoms if l[5:10].strip() == resname]
if not blok:
    fail("there is no residue named '%s' in %s." % (src, resname))
idx = [i for i, l in enumerate(atoms) if l[5:10].strip() == resname]
if idx != list(range(idx[0], idx[-1] + 1)):
    fail("the atoms of '%s' are not contiguous, fix that first." % resname)

print("block moved  : %s, %d atoms (current position: %d..%d)"
      % (resname, len(blok), idx[0] + 1, idx[-1] + 1))
print("target       : after atom %d" % after)

kalan = [l for i, l in enumerate(atoms) if i not in set(idx)]
if after < 0 or after > len(kalan):
    fail("the target position is outside the range (0..%d)." % len(kalan))

yeni = kalan[:after] + blok + kalan[after:]
if len(yeni) != n:
    fail("the atom count changed, aborting.")

# rewrite the atom and residue numbers from scratch
out = []
prev_key = None
resno = 0
for i, l in enumerate(yeni):
    key = (l[0:5], l[5:10])
    if key != prev_key:
        resno += 1
        prev_key = key
    out.append("%5d%s%5d%s" % (resno % 100000, l[5:15], (i + 1) % 100000, l[20:]))

with open(dst, "w") as fh:
    fh.write(lines[0] + " (reorder_gro.py)\n")
    fh.write("%5d\n" % n)
    fh.write("\n".join(out) + "\n")
    fh.write(box.rstrip() + "\n")

print("\n%s written (%d atoms, %d residues)." % (dst, n, resno))
print("Now run  python tools/gro_order.py %s  to see the new order and" % dst)
print("fix the [ molecules ] section of topol.top accordingly.")
