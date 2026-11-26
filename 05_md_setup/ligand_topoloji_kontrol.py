#!/usr/bin/env python3
"""
Ligand topoloji kontrolu
------------------------
Bir MD yapisindaki (md.pdb, gmx editconf -f md.tpr -o md.pdb ile uretilir)
ligandin protonlanma durumunu ve bag derecelerini kontrol eder.

Ayni dosyadaki proteini IC KONTROL olarak kullanir: protein baglari dogru,
ligandinkiler bozuksa sorun ligand parametrelerindedir.

Kullanim:
    python3 ligand_topoloji_kontrol.py md.pdb [LIG]
"""
import sys, collections
import numpy as np

ATOPLAM = {'SOL','HOH','WAT','NA','CL','K','MG','ZN','CA','TIP3'}

def oku(yol, ligad):
    lig, prot = [], collections.OrderedDict()
    for l in open(yol):
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        rn = l[17:20].strip()
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        ad = l[12:16].strip()
        if rn == ligad:
            lig.append((ad, xyz))
        elif rn not in ATOPLAM:
            prot.setdefault(l[22:27], {})[ad] = xyz
    return lig, prot

def protein_kontrol(prot):
    co, cac, nca = [], [], []
    for a in prot.values():
        if 'C' in a and 'O' in a:   co.append(np.linalg.norm(a['C'] - a['O']))
        if 'CA' in a and 'C' in a:  cac.append(np.linalg.norm(a['CA'] - a['C']))
        if 'N' in a and 'CA' in a:  nca.append(np.linalg.norm(a['N'] - a['CA']))
    print('\n=== PROTEIN (ic kontrol) ===')
    for v, ad, bek in ((co, 'omurga C=O', 1.23), (cac, 'omurga CA-C', 1.52), (nca, 'omurga N-CA', 1.46)):
        if not v:
            continue
        m = np.mean(v)
        print(f'  {ad:16s} {m:.3f} +/- {np.std(v):.3f}   beklenen ~{bek:.2f}   '
              f'{"OK" if abs(m-bek) < 0.05 else "SAPMA"}')
    print('  Bunlar dogruysa koordinatlar saglamdir.')

def ligand_kontrol(lig):
    adlar = [a for a, _ in lig]
    X = np.array([x for _, x in lig])
    agir = [i for i, n in enumerate(adlar) if not n.startswith('H')]
    hidro = [i for i, n in enumerate(adlar) if n.startswith('H')]
    print(f'\n=== LIGAND ===\n  agir atom: {len(agir)}   hidrojen: {len(hidro)}')

    # her hidrojeni en yakin agir atoma bagla
    bagH = collections.defaultdict(list)
    for h in hidro:
        j = min(agir, key=lambda k: np.linalg.norm(X[h] - X[k]))
        bagH[adlar[j]].append(adlar[h])

    # agir-agir baglanti agi
    baglar = []
    for ii, i in enumerate(agir):
        for j in agir[ii+1:]:
            r = np.linalg.norm(X[i] - X[j])
            if r < 1.75:
                baglar.append((adlar[i], adlar[j], r))

    print('\n  -- Protonlanma --')
    uyari = []
    for ad in adlar:
        if ad.startswith('H'):
            continue
        n = len(bagH.get(ad, []))
        if ad.startswith('O') and n > 0:
            print(f'  {ad:5s} uzerinde {n} hidrojen  <-- oksijende hidrojen var')
            uyari.append(f'{ad} protonlanmis (notr -OH / -COOH?)')
        elif ad.startswith('N'):
            print(f'  {ad:5s} uzerinde {n} hidrojen')
            if n == 2:
                uyari.append(f'{ad} uzerinde 2 H (notr amin; amonyum icin 3 beklenir)')

    print('\n  -- Bag uzunluklari (kisadan uzuna) --')
    print('  Cift bag olmasi gerekenler ~1.21-1.34 A olmali.')
    print('  Hepsi 1.40 A uzerindeyse bag dereceleri taninmamis demektir.\n')
    for a, b, r in sorted(baglar, key=lambda t: t[2]):
        et = ''
        agirlar = (a[0], b[0])
        if 'O' in agirlar and 'C' in agirlar and r > 1.38:
            et = '  <-- C-O bagi uzun: C=O kaybolmus olabilir'
        elif a[0] == 'C' and b[0] == 'C' and r > 1.58:
            et = '  <-- C-C bagi asiri uzun'
        print(f'  {a:5s} - {b:5s}  {r:.3f}{et}')

    print('\n=== OZET ===')
    if uyari:
        for u in uyari:
            print('  ! ' + u)
    co_uzun = [t for t in baglar if {t[0][0], t[1][0]} == {'C', 'O'} and t[2] > 1.38]
    if co_uzun:
        print(f'  ! {len(co_uzun)} adet C-O bagi 1.38 A uzerinde: karbonil gruplari tekli bag gibi.')
    if not uyari and not co_uzun:
        print('  Belirgin bir sorun gorulmedi.')
    else:
        print('\n  Ligandi bag derecesi tasiyan bir formattan (SDF/MOL2) yeniden')
        print('  parametreleyin ve zwitteriyon formunu acikca kurun.')

if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    ligad = sys.argv[2] if len(sys.argv) > 2 else 'LIG'
    lig, prot = oku(sys.argv[1], ligad)
    if not lig:
        sys.exit(f'"{ligad}" adli kalinti bulunamadi.')
    protein_kontrol(prot)
    ligand_kontrol(lig)
