#!/usr/bin/env python3
"""
reorder_gro.py - bir .gro icindeki residue blogunu baska bir yere tasir.

Kullanim:
    python tools/reorder_gro.py solv.gro LIG 5820 solv_ordered.gro
                                 |        |    |     |
                                 |        |    |     cikti
                                 |        |    bu atom numarasindan SONRA yerlestir
                                 |        tasinacak residue adi
                                 girdi

NEDEN: gmx genion "Select a continuous group of solvent molecules" der.
Yani sectigin cozucu grubu KESINTISIZ bir atom blogu olmak zorunda.
Ligand kristal suyu ile bulk suyun ARASINDA kaliyorsa su blogu ikiye
bolunur ve genion calismaz. Ligandi tum sulardan once tasiyinca
sular tek parca haline gelir ve sorun kalkar.

Koordinatlara DOKUNMAZ. Sadece satirlarin sirasini degistirir ve
atom/residue numaralarini bastan yazar.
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
    fail("%s: baslik %d atom diyor ama o kadar satir yok." % (src, n))

# tasinacak blok
blok = [l for l in atoms if l[5:10].strip() == resname]
if not blok:
    fail("%s icinde '%s' adli residue yok." % (src, resname))
idx = [i for i, l in enumerate(atoms) if l[5:10].strip() == resname]
if idx != list(range(idx[0], idx[-1] + 1)):
    fail("'%s' atomlari kesintisiz degil, once onu duzelt." % resname)

print("tasinan blok : %s, %d atom (mevcut konum: %d..%d)"
      % (resname, len(blok), idx[0] + 1, idx[-1] + 1))
print("hedef        : %d. atomdan sonra" % after)

kalan = [l for i, l in enumerate(atoms) if i not in set(idx)]
if after < 0 or after > len(kalan):
    fail("hedef konum araligin disinda (0..%d)." % len(kalan))

yeni = kalan[:after] + blok + kalan[after:]
if len(yeni) != n:
    fail("atom sayisi degisti, iptal.")

# atom ve residue numaralarini bastan yaz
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

print("\n%s yazildi (%d atom, %d residue)." % (dst, n, resno))
print("Simdi  python tools/gro_order.py %s  ile yeni sirayi gor ve" % dst)
print("topol.top'un [ molecules ] bolumunu ona gore duzelt.")
