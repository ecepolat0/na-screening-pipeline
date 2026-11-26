#!/usr/bin/env python3
"""
merge_gro.py - iki .gro dosyasini guvenli sekilde birlestirir
(hocanin elle "ligandi proteinin altina yapistirma" isleminin hatasiz hali)

Kullanim:
    python merge_gro.py receptor_processed.gro LIG.gro complex.gro
    python merge_gro.py ... --force      # geometri uyarisina ragmen yaz

.gro SABIT SUTUN GENISLIKLI bir formattir:
    sutun  1-5   residue numarasi
    sutun  6-10  residue adi
    sutun 11-15  atom adi
    sutun 16-20  atom numarasi
    sutun 21-44  x, y, z   (her biri %8.3f)
    sutun 45-68  vx,vy,vz  (varsa)

Bu script sunlari OTOMATIK yapar:
    - 2. satirdaki toplam atom sayisini yeniden yazar
    - ligandin residue ve atom numaralarini proteinin devami yapar
    - sutun hizasini birebir korur (koordinatlara DOKUNMAZ)

Ve sunlari KONTROL eder (yazmadan once):
    1. iki dosyanin koordinat hassasiyeti ayni mi (8.3 vs 8.4 karisirsa
       GROMACS dosyayi sessizce yanlis okur)
    2. hiz (velocity) sutunlari tutarli mi
    3. ligand residue adi zaten receptor dosyasinda var mi (cift ekleme)
    4. LIGAND GERCEKTEN CEPTE MI  <-- en onemlisi
       ligand-protein en kisa mesafesini olcer. Cok buyukse ligand
       yanlis koordinat sisteminde, cok kucukse ciddi cakisma var.
"""
import sys

CONTACT_LO = 0.10   # nm - bunun altinda ciddi cakisma
CONTACT_HI = 0.60   # nm - bunun ustunde ligand cepte degil demektir
CONTACT_CUT = 0.40  # nm - temas sayimi icin


def fail(msg):
    sys.exit("\n[HATA] " + msg + "\n")


def detect_layout(line):
    """Koordinat alan genisligini ve hiz sutunu olup olmadigini bulur."""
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
        fail("dosya acilamadi: %s" % path)

    if len(raw) < 3:
        fail("%s gecerli bir .gro dosyasi degil (3 satirdan kisa)." % path)

    try:
        n = int(raw[1].strip())
    except ValueError:
        fail("%s: 2. satir atom sayisi olmali, su an: %r" % (path, raw[1]))

    if len(raw) < n + 3:
        fail("%s: basligi %d atom diyor ama dosyada o kadar satir yok.\n"
             "       Muhtemelen elle satir silinmis ve 2. satir guncellenmemis." % (path, n))

    atoms = raw[2:2 + n]
    box = raw[2 + n]

    fazla = [l for l in raw[n + 3:] if l.strip()]
    if fazla:
        print("[uyari] %s: kutu satirindan sonra %d dolu satir var, yok sayiliyor."
              % (path, len(fazla)))

    w, vel = detect_layout(atoms[0])
    if w is None:
        fail("%s: 1. atom satirinin formati taninamadi:\n       %r" % (path, atoms[0]))

    for i, ln in enumerate(atoms):
        if len(ln) < 20 + 3 * w:
            fail("%s: %d. atom satiri kisa/bozuk:\n       %r" % (path, i + 1, ln))
        w2, vel2 = detect_layout(ln)
        if w2 != w or vel2 != vel:
            fail("%s: %d. satirin formati digerlerinden farkli.\n       %r"
                 % (path, i + 1, ln))

    if not box.strip():
        fail("%s: kutu vektoru satiri bos." % path)

    return atoms, box, w, vel


def coords(line, w):
    b = 20
    return (float(line[b:b + w]), float(line[b + w:b + 2 * w]), float(line[b + 2 * w:b + 3 * w]))


def min_distance(prot, lig, w):
    """Kaba kuvvet en kisa mesafe + temas sayisi. Pure python, numpy gerekmez."""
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
print("  %-28s %6d atom  (alan genisligi %d, hiz: %s)"
      % (rec_path, len(rec_atoms), rw, "var" if rvel else "yok"))
print("  %-28s %6d atom  (alan genisligi %d, hiz: %s)"
      % (lig_path, len(lig_atoms), lw, "var" if lvel else "yok"))
print()

# --- KONTROL 1: hassasiyet ---
if rw != lw:
    fail("Iki dosyanin koordinat hassasiyeti farkli (%d vs %d karakter).\n"
         "       Karistirirsan GROMACS dosyayi SESSIZCE yanlis okur.\n"
         "       Cozum: ikisini de ayni surumle yeniden yaz, ornegin\n"
         "         gmx editconf -f %s -o fixed.gro" % (rw, lw, lig_path))

# --- KONTROL 2: hiz sutunlari ---
strip_vel = False
if rvel != lvel:
    print("[uyari] Bir dosyada hiz sutunu var, digerinde yok.")
    print("        Ikisinden de hizlar atiliyor (minimizasyon zaten sifirdan baslatir).")
    strip_vel = True
elif rvel:
    print("[bilgi] Iki dosyada da hiz sutunu var, korunuyor.")

# --- KONTROL 3: cift ekleme ---
lig_resnames = set(l[5:10].strip() for l in lig_atoms)
rec_resnames = set(l[5:10].strip() for l in rec_atoms)
cakisan = lig_resnames & rec_resnames
if cakisan:
    fail("Ligand residue adi %s zaten %s icinde var.\n"
         "       Ligandi receptor.pdb'den silmeyi unutmus olabilirsin -> cift ekleme olur."
         % (sorted(cakisan), rec_path))

# --- KONTROL 4: geometri (ligand gercekten cepte mi) ---
print("\n--- geometri kontrolu ---")
dmin, ncont, _ = min_distance(rec_atoms, lig_atoms, rw)
if dmin is None:
    print("[uyari] mesafe hesaplanamadi.")
else:
    print("  ligand-protein en kisa mesafe : %.3f nm" % dmin)
    print("  %.2f nm icindeki temas sayisi : %d" % (CONTACT_CUT, ncont))
    geom_ok = True
    if dmin < CONTACT_LO:
        print("\n  >>> CIDDI CAKISMA. Iki atom ust uste. Minimizasyon patlar.")
        print("  >>> Ligand koordinatlarini ve receptor.pdb'yi kontrol et.")
        geom_ok = False
    elif dmin > CONTACT_HI:
        print("\n  >>> LIGAND CEPTE DEGIL. En yakin protein atomu %.2f nm uzakta." % dmin)
        print("  >>> Sebep genelde: ligand.mol2 kompleks yapidan degil, ayri bir")
        print("  >>> kaynaktan/origin'e tasinmis halde alinmis. Kompleksi yeniden cikar.")
        geom_ok = False
    else:
        print("  >>> normal aralikta, ligand cepte gorunuyor.")
        if dmin < 0.15:
            print("  >>> (%.3f nm biraz sikisik; minimizasyon duzeltir ama em.log'a bak.)" % dmin)

    if not geom_ok and not FORCE:
        fail("Geometri kontrolu basarisiz. Dosya YAZILMADI.\n"
             "       Bunun kasitli oldugundan eminsen --force ekle.")

# --- birlestir ---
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
    fh.write("protein-ligand kompleksi (merge_gro.py)\n")
    fh.write("%5d\n" % len(merged))
    fh.write("\n".join(merged) + "\n")
    fh.write(rec_box.rstrip() + "\n")

# --- yazdiktan sonra kendi ciktisini dogrula ---
chk_atoms, _, cw, _ = read_gro(out_path)
if len(chk_atoms) != len(rec_atoms) + len(lig_atoms):
    fail("kendi ciktim tutarsiz cikti, dosyayi kullanma.")
if cw != rw:
    fail("cikti hassasiyeti bozuldu.")

print("\n--- sonuc ---")
print("  %s yazildi ve dogrulandi." % out_path)
print("  protein : %d atom" % len(rec_atoms))
print("  ligand  : %d atom (%d residue, numara %d..%d)"
      % (len(lig_atoms), len(res_map), last_res + 1, last_res + len(res_map)))
print("  TOPLAM  : %d atom" % len(merged))
print("=" * 62)
