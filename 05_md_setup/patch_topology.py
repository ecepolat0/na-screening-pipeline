#!/usr/bin/env python3
"""
topol.top'a ligandi tanitir.

Kullanim: python patch_topology.py topol.top LIG

Yaptigi 3 sey:
  1) forcefield.itp include'undan HEMEN SONRA:  #include "LIG_atomtypes.itp"
     (GROMACS atom tiplerini herhangi bir molekulden once gormek zorunda)
  2) su topolojisinden HEMEN ONCE:              #include "LIG.itp"
  3) [ molecules ] bolumunun SONUNA:            LIG   1

SIRA KRITIK: [ molecules ] bolumundeki sira, .gro dosyasindaki atom
sirasiyla BIREBIR ayni olmali. complex.gro = protein + ligand oldugu icin
"LIG 1" satiri protein satirindan sonra, su/iyonlardan once olmali.
Bu yuzden bu scripti solvate/genion'dan ONCE calistir.
"""
import shutil
import sys

top = sys.argv[1] if len(sys.argv) > 1 else "topol.top"
lig = sys.argv[2] if len(sys.argv) > 2 else "LIG"

shutil.copy(top, top + ".bak")
lines = open(top).read().splitlines()

if any('LIG.itp' in l for l in lines):
    sys.exit("Bu topol.top zaten yamalanmis gorunuyor. Cikiliyor (bozmamak icin).")

# [ molecules ] icinde SOL/NA/CL varsa solvate/genion zaten calismis demektir.
# O noktada "LIG 1" satirini sona eklemek SIRAYI bozar (.gro'da ligand sudan
# once geliyor) -> grompp sessizce yanlis topoloji kurar. Engelle.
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
            sys.exit("HATA: topol.top icinde zaten cozucu (%s) var.\n"
                     "      Bu scripti solvate'ten ONCE calistirmalisin.\n"
                     "      pdb2gmx'ten itibaren tekrar basla." % t.split()[0])

out = []
done_at = False
done_itp = False

for ln in lines:
    low = ln.lower()

    # 2) su topolojisinden once ligand itp'si
    if (not done_itp) and (
            low.strip().startswith('; include water topology')
            or ('#include' in low and ('tip3p.itp' in low or 'spc' in low
                                       or 'water' in low))):
        out.append('; ---- ligand molekul tanimi (merge_gro/patch_topology) ----')
        out.append('#include "LIG.itp"')
        out.append('')
        done_itp = True

    out.append(ln)

    # 1) kuvvet alanindan hemen sonra atom tipleri
    if (not done_at) and '#include' in low and 'forcefield.itp' in low:
        out.append('')
        out.append('; ---- GAFF2 ligand atom tipleri (FF include\'undan HEMEN SONRA) ----')
        out.append('#include "LIG_atomtypes.itp"')
        done_at = True

if not done_at:
    sys.exit("HATA: forcefield.itp include satiri bulunamadi. topol.top beklenmedik formatta.")
if not done_itp:
    # su include'u yoksa [ system ]'den once ekle
    idx = next((i for i, l in enumerate(out) if l.strip().lower().startswith('[ system')), None)
    if idx is None:
        sys.exit("HATA: ligand itp'sini nereye koyacagimi bulamadim.")
    out[idx:idx] = ['#include "LIG.itp"', '']

# 3) [ molecules ] sonuna ligand
out.append('%-15s 1' % lig)

open(top, 'w').write("\n".join(out) + "\n")

print("%s guncellendi (yedek: %s.bak)" % (top, top))
print()
print("[ molecules ] bolumu su an soyle olmali:")
seen = False
for l in out:
    if l.strip().lower().startswith('[ molecules'):
        seen = True
    if seen:
        print("   " + l)
