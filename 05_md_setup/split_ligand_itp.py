#!/usr/bin/env python3
"""
ParmEd'in urettigi TAM .top dosyasini GROMACS'a #include edilebilir
iki parcaya boler.

Kullanim:  python split_ligand_itp.py LIG_full.top LIG

Uretilenler:
  LIG_atomtypes.itp -> sadece [ atomtypes ]  (topol.top'ta forcefield.itp'den
                       HEMEN SONRA include edilir; cunku GROMACS tum atom
                       tiplerini, herhangi bir [moleculetype]'tan once
                       gormek zorundadir)
  LIG.itp           -> [ moleculetype ] .. [ dihedrals ] blogu + posre ifdef

Atilanlar (topol.top'ta zaten var, iki kere olursa hata verir):
  [ defaults ], [ system ], [ molecules ]
"""
import re
import sys

src = sys.argv[1] if len(sys.argv) > 1 else "LIG_full.top"
resname = sys.argv[2] if len(sys.argv) > 2 else "LIG"

SECTION = re.compile(r"^\s*\[\s*([A-Za-z0-9_]+)\s*\]")

with open(src) as fh:
    lines = fh.read().splitlines()

sections = []          # [(isim, [satirlar]), ...]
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
    # "...types" ile biten TUM bolumler parametre bolumudur (atomtypes,
    # bondtypes, angletypes, dihedraltypes, pairtypes...). Bunlar
    # [ moleculetype ] blogunun ICINE giremez, ayri dosyaya gitmeli.
    if name.endswith("types"):
        atomtypes.extend(body)
    elif name in DROP:
        continue
    else:
        if name == "moleculetype":
            # moleculetype adini yakala (yorum olmayan ilk satir)
            for b in body[1:]:
                s = b.split(";")[0].strip()
                if s:
                    mol_name = s.split()[0]
                    break
        mol_block.extend(body)

if not atomtypes:
    sys.exit("HATA: [ atomtypes ] bulunamadi. ParmEd ciktisi beklendigi gibi degil.")
if not any(l.strip().lower().startswith("[ atomtypes") for l in atomtypes):
    sys.exit("HATA: parametre bolumleri var ama [ atomtypes ] yok. Ciktiyi kontrol et.")
if not mol_block:
    sys.exit("HATA: [ moleculetype ] bulunamadi.")

with open("LIG_atomtypes.itp", "w") as fh:
    fh.write("; GAFF2 atom tipleri - ParmEd ciktisindan ayiklandi\n")
    fh.write("; topol.top'ta forcefield.itp include'undan HEMEN SONRA gelmeli\n")
    fh.write("\n".join(atomtypes).rstrip() + "\n")

with open("LIG.itp", "w") as fh:
    fh.write("; Ligand molekul tanimi - ParmEd ciktisindan ayiklandi\n")
    fh.write("\n".join(mol_block).rstrip() + "\n\n")
    fh.write("; Denge asamasinda ligandi yerinde tutan pozisyon kisitlari.\n")
    fh.write("; grompp'a -DPOSRES_LIG verilirse (mdp icindeki 'define') devreye girer.\n")
    fh.write("#ifdef POSRES_LIG\n")
    fh.write('#include "posre_LIG.itp"\n')
    fh.write("#endif\n")

print("Yazildi: LIG_atomtypes.itp  (%d satir)" % len(atomtypes))
print("Yazildi: LIG.itp            (moleculetype adi: %s)" % mol_name)
if mol_name and mol_name != resname:
    print()
    print("!!! DIKKAT: moleculetype adi '%s' ama sen '%s' bekliyorsun." % (mol_name, resname))
    print("!!! topol.top'un [ molecules ] bolumune '%s' yazilmali." % mol_name)
    print("!!! patch_topology.py'yi bu isimle calistir: python patch_topology.py topol.top %s" % mol_name)
