#!/usr/bin/env python3
"""
Ligand topology check
---------------------
Checks the protonation state and the bond orders of the ligand in an MD
structure (md.pdb, produced with gmx editconf -f md.tpr -o md.pdb).

It uses the protein in the same file as an INTERNAL CONTROL: if the protein
bonds are right and the ligand's are off, the problem is in the ligand
parameters.

Usage:
    python3 check_ligand_topology.py md.pdb [LIG]
"""
import sys, collections
import numpy as np

SOLVENT_RESIDUES = {'SOL','HOH','WAT','NA','CL','K','MG','ZN','CA','TIP3'}

def read_structure(path, lig_resname):
    lig, prot = [], collections.OrderedDict()
    for l in open(path):
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        rn = l[17:20].strip()
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        name = l[12:16].strip()
        if rn == lig_resname:
            lig.append((name, xyz))
        elif rn not in SOLVENT_RESIDUES:
            prot.setdefault(l[22:27], {})[name] = xyz
    return lig, prot

def check_protein(prot):
    co, cac, nca = [], [], []
    for a in prot.values():
        if 'C' in a and 'O' in a:   co.append(np.linalg.norm(a['C'] - a['O']))
        if 'CA' in a and 'C' in a:  cac.append(np.linalg.norm(a['CA'] - a['C']))
        if 'N' in a and 'CA' in a:  nca.append(np.linalg.norm(a['N'] - a['CA']))
    print('\n=== PROTEIN (internal control) ===')
    for v, name, expected in ((co, 'backbone C=O', 1.23), (cac, 'backbone CA-C', 1.52), (nca, 'backbone N-CA', 1.46)):
        if not v:
            continue
        m = np.mean(v)
        print(f'  {name:16s} {m:.3f} +/- {np.std(v):.3f}   expected ~{expected:.2f}   '
              f'{"OK" if abs(m-expected) < 0.05 else "SAPMA"}')
    print('  If these look right, the coordinates are sound.')

def check_ligand(lig):
    names = [a for a, _ in lig]
    X = np.array([x for _, x in lig])
    heavy = [i for i, n in enumerate(names) if not n.startswith('H')]
    hydrogens = [i for i, n in enumerate(names) if n.startswith('H')]
    print(f'\n=== LIGAND ===\n  heavy atoms: {len(heavy)}   hydrogens: {len(hydrogens)}')

    # bond each hydrogen to its nearest heavy atom
    h_bonded = collections.defaultdict(list)
    for h in hydrogens:
        j = min(heavy, key=lambda k: np.linalg.norm(X[h] - X[k]))
        h_bonded[names[j]].append(names[h])

    # heavy-heavy connectivity network
    bonds = []
    for ii, i in enumerate(heavy):
        for j in heavy[ii+1:]:
            r = np.linalg.norm(X[i] - X[j])
            if r < 1.75:
                bonds.append((names[i], names[j], r))

    print('\n  -- Protonation --')
    warnings = []
    for name in names:
        if name.startswith('H'):
            continue
        n = len(h_bonded.get(name, []))
        if name.startswith('O') and n > 0:
            print(f'  {name:5s} carries {n} hydrogens  <-- there is a hydrogen on an oxygen')
            warnings.append(f'{name} is protonated (neutral -OH / -COOH?)')
        elif name.startswith('N'):
            print(f'  {name:5s} carries {n} hydrogens')
            if n == 2:
                warnings.append(f'{name} carries 2 H (neutral amine; 3 would be expected for an ammonium)')

    print('\n  -- Bond lengths (shortest to longest) --')
    print('  Bonds that should be double bonds ought to be ~1.21-1.34 A.')
    print('  If they are all above 1.40 A, the bond orders were not recognised.\n')
    for a, b, r in sorted(bonds, key=lambda t: t[2]):
        tag = ''
        elements = (a[0], b[0])
        if 'O' in elements and 'C' in elements and r > 1.38:
            tag = '  <-- long C-O bond: the C=O may have been lost'
        elif a[0] == 'C' and b[0] == 'C' and r > 1.58:
            tag = '  <-- C-C bond far too long'
        print(f'  {a:5s} - {b:5s}  {r:.3f}{tag}')

    print('\n=== OZET ===')
    if warnings:
        for u in warnings:
            print('  ! ' + u)
    long_co = [t for t in bonds if {t[0][0], t[1][0]} == {'C', 'O'} and t[2] > 1.38]
    if long_co:
        print(f'  ! {len(long_co)} C-O bonds above 1.38 A: the carbonyl groups look like single bonds.')
    if not warnings and not long_co:
        print('  No obvious problem found.')
    else:
        print('\n  Re-parameterise the ligand from a format that carries bond orders')
        print('  (SDF/MOL2) and build the zwitterion form explicitly.')

if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    lig_resname = sys.argv[2] if len(sys.argv) > 2 else 'LIG'
    lig, prot = read_structure(sys.argv[1], lig_resname)
    if not lig:
        sys.exit(f'no residue named \"{lig_resname}\" was found.')
    check_protein(prot)
    check_ligand(lig)
