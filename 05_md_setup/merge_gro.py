#!/usr/bin/env python3
"""
merge_gro.py - safely merges two .gro files
(the error-free version of pasting the ligand under the protein by hand)

Usage:
    python merge_gro.py receptor_processed.gro LIG.gro complex.gro
    python merge_gro.py ... --force      # write despite the geometry warning

.gro is a FIXED COLUMN WIDTH format:
    columns  1-5   residue number
    columns  6-10  residue name
    columns 11-15  atom name
    columns 16-20  atom number
    columns 21-44  x, y, z   (each %8.3f)
    columns 45-68  vx,vy,vz  (if present)

This script does the following AUTOMATICALLY:
    - rewrites the total atom count on line 2
    - continues the protein's residue and atom numbering into the ligand
    - preserves the column alignment exactly (DOES NOT TOUCH the coordinates)

And it CHECKS the following (before writing):
    1. do the two files use the same coordinate precision (mixing 8.3 with 8.4
       makes GROMACS read the file wrongly, silently)
    2. are the velocity columns consistent
    3. is the ligand residue name already present in the receptor file (double
       insertion)
    4. IS THE LIGAND REALLY IN THE POCKET  <-- the most important one
       measures the shortest ligand-protein distance. Too large means the
       ligand is in the wrong coordinate frame, too small means a serious clash.
"""
import sys

CONTACT_LO = 0.10   # nm - below this there is a serious clash
CONTACT_HI = 0.60   # nm - above this the ligand is not in the pocket
CONTACT_CUT = 0.40  # nm - for counting contacts


def fail(msg):
    sys.exit("\n[ERROR] " + msg + "\n")


def detect_layout(line):
    """Works out the coordinate field width and whether velocity columns are present."""
    rest = line[20:].rstrip()
    L = len(rest)
    for w in range(8, 21):
        if L == 3 * w:
            return w, False
        if L == 6 * w:
            return w, True
    return None, None


def read_gro(path):
    try:
        with open(path) as fh:
            raw = fh.read().splitlines()
    except IOError:
        fail("could not open file: %s" % path)

    if len(raw) < 3:
        fail("%s is not a valid .gro file (fewer than 3 lines)." % path)

    try:
        n = int(raw[1].strip())
    except ValueError:
        fail("%s: line 2 should be the atom count, it currently reads: %r" % (path, raw[1]))

    if len(raw) < n + 3:
        fail("%s: the header says %d atoms but the file does not have that many lines.\n"
             "       Lines were probably deleted by hand without updating line 2." % (path, n))

    atoms = raw[2:2 + n]
    box = raw[2 + n]

    fazla = [l for l in raw[n + 3:] if l.strip()]
    if fazla:
        print("[warning] %s: %d non-empty lines after the box line, ignoring them."
              % (path, len(fazla)))

    w, vel = detect_layout(atoms[0])
    if w is None:
        fail("%s: the format of atom line 1 was not recognised:\n       %r" % (path, atoms[0]))

    for i, ln in enumerate(atoms):
        if len(ln) < 20 + 3 * w:
            fail("%s: atom line %d is short/corrupt:\n       %r" % (path, i + 1, ln))
        w2, vel2 = detect_layout(ln)
        if w2 != w or vel2 != vel:
            fail("%s: the format of line %d differs from the others.\n       %r"
                 % (path, i + 1, ln))

    if not box.strip():
        fail("%s: the box vector line is empty." % path)

    return atoms, box, w, vel


def coords(line, w):
    b = 20
    return (float(line[b:b + w]), float(line[b + w:b + 2 * w]), float(line[b + 2 * w:b + 3 * w]))


def min_distance(prot, lig, w):
    """Brute-force shortest distance + contact count. Pure python, no numpy needed."""
    lc = [coords(l, w) for l in lig]
    best = float("inf")
    best_pair = (None, None)
    contacts = 0
    cut2 = CONTACT_CUT ** 2
    for i, pl in enumerate(prot):
        px, py, pz = coords(pl, w)
        for j, (lx, ly, lz) in enumerate(lc):
            dx = px - lx
            if dx > 1.5 or dx < -1.5:
                continue
            dy = py - ly
            if dy > 1.5 or dy < -1.5:
                continue
            dz = pz - lz
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < cut2:
                contacts += 1
            if d2 < best:
                best = d2
                best_pair = (i, j)
    return (best ** 0.5 if best < float("inf") else None), contacts, best_pair


# ----------------------------------------------------------------------------
args = [a for a in sys.argv[1:] if a != "--force"]
FORCE = "--force" in sys.argv
if len(args) != 3:
    sys.exit(__doc__)

rec_path, lig_path, out_path = args

rec_atoms, rec_box, rw, rvel = read_gro(rec_path)
lig_atoms, lig_box, lw, lvel = read_gro(lig_path)

print("=" * 62)
print(" merge_gro.py")
print("=" * 62)
print("  %-28s %6d atoms  (field width %d, velocities: %s)"
      % (rec_path, len(rec_atoms), rw, "var" if rvel else "none"))
print("  %-28s %6d atoms  (field width %d, velocities: %s)"
      % (lig_path, len(lig_atoms), lw, "var" if lvel else "none"))
print()

# --- CHECK 1: precision ---
if rw != lw:
    fail("The two files use different coordinate precision (%d vs %d characters).\n"
         "       If you mix them, GROMACS reads the file wrongly, SILENTLY.\n"
         "       Fix: rewrite both with the same version, for example\n"
         "         gmx editconf -f %s -o fixed.gro" % (rw, lw, lig_path))

# --- CHECK 2: velocity columns ---
strip_vel = False
if rvel != lvel:
    print("[warning] One file has velocity columns, the other does not.")
    print("         Velocities are dropped from both (minimisation starts from zero anyway).")
    strip_vel = True
elif rvel:
    print("[info] Both files have velocity columns, keeping them.")

# --- CHECK 3: double insertion ---
lig_resnames = set(l[5:10].strip() for l in lig_atoms)
rec_resnames = set(l[5:10].strip() for l in rec_atoms)
cakisan = lig_resnames & rec_resnames
if cakisan:
    fail("The ligand residue name %s is already present in %s.\n"
         "       You may have forgotten to delete the ligand from receptor.pdb -> it would be added twice."
         % (sorted(cakisan), rec_path))

# --- CHECK 4: geometry (is the ligand really in the pocket) ---
print("\n--- geometry check ---")
dmin, ncont, _ = min_distance(rec_atoms, lig_atoms, rw)
if dmin is None:
    print("[warning] the distance could not be computed.")
else:
    print("  shortest ligand-protein distance : %.3f nm" % dmin)
    print("  contacts within %.2f nm : %d" % (CONTACT_CUT, ncont))
    geom_ok = True
    if dmin < CONTACT_LO:
        print("\n  >>> SERIOUS CLASH. Two atoms sit on top of each other. Minimisation will blow up.")
        print("  >>> Check the ligand coordinates and receptor.pdb.")
        geom_ok = False
    elif dmin > CONTACT_HI:
        print("\n  >>> THE LIGAND IS NOT IN THE POCKET. The nearest protein atom is %.2f nm away." % dmin)
        print("  >>> The usual cause: ligand.mol2 does not come from the complex structure but from a separate")
        print("  >>> source, or was moved to the origin. Re-extract the complex.")
        geom_ok = False
    else:
        print("  >>> within the normal range, the ligand appears to be in the pocket.")
        if dmin < 0.15:
            print("  >>> (%.3f nm is a little tight; minimisation fixes it, but check em.log.)" % dmin)

    if not geom_ok and not FORCE:
        fail("Geometry check failed. The file was NOT WRITTEN.\n"
             "       If you are sure this is intentional, add --force.")

# --- merge ---
last_res = int(rec_atoms[-1][0:5])
merged = []
keep = 20 + 3 * rw if strip_vel else None

for ln in rec_atoms:
    merged.append(ln[:keep].rstrip() if strip_vel else ln)

res_map = {}
for i, ln in enumerate(lig_atoms):
    old_res = int(ln[0:5])
    if old_res not in res_map:
        res_map[old_res] = last_res + len(res_map) + 1
    new_res = res_map[old_res] % 100000
    new_idx = (len(rec_atoms) + i + 1) % 100000
    body = ln[20:keep] if strip_vel else ln[20:]
    merged.append("%5d%s%5d%s" % (new_res, ln[5:15], new_idx, body.rstrip()))

with open(out_path, "w") as fh:
    fh.write("protein-ligand complex (merge_gro.py)\n")
    fh.write("%5d\n" % len(merged))
    fh.write("\n".join(merged) + "\n")
    fh.write(rec_box.rstrip() + "\n")

# --- verify my own output after writing ---
chk_atoms, _, cw, _ = read_gro(out_path)
if len(chk_atoms) != len(rec_atoms) + len(lig_atoms):
    fail("my own output came out inconsistent, do not use the file.")
if cw != rw:
    fail("the output precision was corrupted.")

print("\n--- result ---")
print("  %s written and verified." % out_path)
print("  protein : %d atom" % len(rec_atoms))
print("  ligand  : %d atoms (%d residues, numbers %d..%d)"
      % (len(lig_atoms), len(res_map), last_res + 1, last_res + len(res_map)))
print("  TOTAL   : %d atoms" % len(merged))
print("=" * 62)
