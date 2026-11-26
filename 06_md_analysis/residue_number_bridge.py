#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""residue_number_bridge.py  surum 2  (makale sekli)

MD kalinti numaralarini referans kristal yapilarin numaralandirmasina cevirir.

interaction_occupancy_docked.py ciktilarindaki numaralar simulasyon topolojisinin
numaralaridir (tpr resinfo.nr ya da 1'den baslayan sirali). Literaturdeki /
PLIP tablosundaki numaralar ise kristal yapilarin kendi numaralandirmasidir
(or. influenza noraminidazinda N2 numaralandirmasi: R118, D151, R292, Y406...).
Ikisi arasindaki fark sabit bir sayi DEGILDIR: insersiyon/delesyonlar yuzunden
kayma bolgeye gore degisir. Bu betik dizi hizalamasiyla kalinti-kalinti koprü
kurar ve denetlenebilir bir table yazar.

Kullanim:
  python3 residue_number_bridge.py --md md_ref.pdb --ref 3TI5.pdb 6G01.pdb \
      --ref-name N2 B --table kompleks1_occupancy.csv kompleks1_docked_comparison.csv \
      --check R118 E119 D151 R152 R224 E276 R292 R371 Y406 -o kompleks1

  --md       : MD sisteminin bir PDB'si. Numaralari etkilesim tablolarindakiyle
               AYNI olmali. tpr kullandiysan:
                 gmx trjconv -s md.tpr -f md_fit.xtc -dump 0 -o md_ref.pdb
               ve tablolarda "tpr (resinfo.nr)" yaziyorsa bu PDB'nin numaralari
               da ayni olur; emin degilsen cikti tablosundaki kalinti ADLARINI
               kendi tablonla karsilastir (betik bunu zaten denetler).
  --ref      : bir ya da daha fazla referans PDB (RCSB'den indirilen ham dosya).
  --check  : REFERANS numaralandirmasinda beklenen aktif bolge kalintilari.
               Her biri tek harf + numara (R118). Betik bunlarin MD'de hangi
               kalintiya dustugunu ve amino asit tipinin tutup tutmadigini
               raporlar. Tutmuyorsa hizalama guvenilmez demektir.

Cikti:
  <on_ek>_residue_bridge.csv   her MD kalintisi icin referans karsiliklari
  <on_ek>_<table>_ref.csv      verilen tablolarin ref numarali surumu
  ekrana: ozdeslik yuzdesi, kayma dagilimi, check listesi sonucu

Bagimlilik: yalnizca Python 3 standart kutuphanesi (numpy varsa kullanilir, sart degil).
"""

import argparse
import csv
import os
import re
import sys

# -----------------------------------------------------------------------------
# amino asit adlari (Amber/CHARMM protonasyon varyantlari dahil)
# -----------------------------------------------------------------------------
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O",
    # protonasyon / disulfur varyantlari
    "HIE": "H", "HID": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "GLH": "E", "ASH": "D", "LYN": "K", "CYX": "C", "CYM": "C", "ARN": "R",
    # sik gorulen modifiye kalintilar
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "CSO": "C", "KCX": "K",
}
ONE2THREE = {v: k for k, v in list(AA3.items())[:20]}

# -----------------------------------------------------------------------------
# BLOSUM62
# -----------------------------------------------------------------------------
_B62_ORDER = "ARNDCQEGHILKMFPSTWYVBZX*"
_B62_ROWS = """
 4-1-2-2 0-1-1 0-2-1-1-1-1-2-1 1 0-3-2 0-2-1 0-4
-1 5 0-2-3 1 0-2 0-3-2 2-1-3-2-1-1-3-2-3-1 0-1-4
-2 0 6 1-3 0 0 0 1-3-3 0-2-3-2 1 0-4-2-3 3 0-1-4
-2-2 1 6-3 0 2-1-1-3-4-1-3-3-1 0-1-4-3-3 4 1-1-4
 0-3-3-3 9-3-4-3-3-1-1-3-1-2-3-1-1-2-2-1-3-3-2-4
-1 1 0 0-3 5 2-2 0-3-2 1 0-3-1 0-1-2-1-2 0 3-1-4
-1 0 0 2-4 2 5-2 0-3-3 1-2-3-1 0-1-3-2-2 1 4-1-4
 0-2 0-1-3-2-2 6-2-4-4-2-3-3-2 0-2-2-3-3-1-2-1-4
-2 0 1-1-3 0 0-2 8-3-3-1-2-1-2-1-2-2 2-3 0 0-1-4
-1-3-3-3-1-3-3-4-3 4 2-3 1 0-3-2-1-3-1 3-3-3-1-4
-1-2-3-4-1-2-3-4-3 2 4-2 2 0-3-2-1-2-1 1-4-3-1-4
-1 2 0-1-3 1 1-2-1-3-2 5-1-3-1 0-1-3-2-2 0 1-1-4
-1-1-2-3-1 0-2-3-2 1 2-1 5 0-2-1-1-1-1 1-3-1-1-4
-2-3-3-3-2-3-3-3-1 0 0-3 0 6-4-2-2 1 3-1-3-3-1-4
-1-2-2-1-3-1-1-2-2-3-3-1-2-4 7-1-1-4-3-2-2-1-2-4
 1-1 1 0-1 0 0 0-1-2-2 0-1-2-1 4 1-3-2-2 0 0 0-4
 0-1 0-1-1-1-1-2-2-1-1-1-1-2-1 1 5-2-2 0-1-1 0-4
-3-3-4-4-2-2-3-2-2-3-2-3-1 1-4-3-2 11 2-3-4-3-2-4
-2-2-2-3-2-1-2-3 2-1-1-2-1 3-3-2-2 2 7-1-3-2-1-4
 0-3-3-3-1-2-2-3-3 3 1-2 1-1-2-2 0-3-1 4-3-2-1-4
-2-1 3 4-3 0 1-1 0-3-4 0-3-3-2 0-1-4-3-3 4 1-1-4
-1 0 0 1-3 3 4-2 0-3-3 1-1-3-1 0-1-3-2-2 1 4-1-4
 0-1-1-1-2-1-1-1-1-1-1-1-1-1-2 0 0-2-1-1-1-1-1-4
-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4-4 1
"""


def _build_b62():
    m = {}
    rows = [r for r in _B62_ROWS.strip("\n").split("\n") if r.strip()]
    for i, row in enumerate(rows):
        vals = re.findall(r"-?\d+", row)
        for j, v in enumerate(vals):
            m[(_B62_ORDER[i], _B62_ORDER[j])] = int(v)
    return m


B62 = _build_b62()


def score(a, b):
    return B62.get((a, b), B62.get((a, "X"), -1))


# -----------------------------------------------------------------------------
# PDB okuma
# -----------------------------------------------------------------------------
class Res(object):
    __slots__ = ("name", "one", "num", "icode", "chain")

    def __init__(self, name, num, icode, chain):
        self.name = name
        self.one = AA3.get(name, "X")
        self.num = num
        self.icode = icode
        self.chain = chain

    @property
    def label(self):
        return "%s%d%s" % (self.name, self.num, self.icode.strip())

    @property
    def numstr(self):
        return "%d%s" % (self.num, self.icode.strip())


def read_pdb_chains(path):
    """CA atomlarindan zincir -> [Res] cikarir. ATOM ve MSE gibi HETATM'leri alir."""
    chains = {}
    seen = set()
    first_model_done = False
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "ENDMDL":
                first_model_done = True
                continue
            if first_model_done:
                continue
            if rec not in ("ATOM  ", "HETATM"):
                continue
            name = line[17:20].strip().upper()
            if name not in AA3:
                continue
            atom = line[12:16].strip()
            if atom != "CA":
                continue
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            ch = line[21].strip() or "_"
            try:
                num = int(line[22:26])
            except ValueError:
                continue
            icode = line[26]
            key = (ch, num, icode)
            if key in seen:
                continue
            seen.add(key)
            chains.setdefault(ch, []).append(Res(name, num, icode, ch))
    if not chains:
        sys.exit("HATA: %s icinde CA atomu olan amino asit bulunamadi." % path)
    return chains


# -----------------------------------------------------------------------------
# Gotoh global hizalama (affin bosluk)
# -----------------------------------------------------------------------------
def align(sa, sb, gap_open=-11, gap_ext=-1):
    """sa, sb: tek harf dizileri. Doner: [(i, j)] eslesen indeks ciftleri."""
    n, m = len(sa), len(sb)
    NEG = float("-inf")
    # M: eslesme ile biten, X: sa'da bosluk, Y: sb'de bosluk
    prevM = [NEG] * (m + 1)
    prevX = [NEG] * (m + 1)
    prevY = [NEG] * (m + 1)
    prevM[0] = 0.0
    for j in range(1, m + 1):
        prevX[j] = gap_open + gap_ext * (j - 1)
    ptr = [bytearray(m + 1) for _ in range(n + 1)]  # 3 durum 2'ser bit
    for j in range(1, m + 1):
        ptr[0][j] = 0b010101  # hepsi X'ten
    for i in range(1, n + 1):
        curM = [NEG] * (m + 1)
        curX = [NEG] * (m + 1)
        curY = [NEG] * (m + 1)
        curY[0] = gap_open + gap_ext * (i - 1)
        row = ptr[i]
        row[0] = 0b101010  # hepsi Y'den
        ai = sa[i - 1]
        for j in range(1, m + 1):
            s = score(ai, sb[j - 1])
            # M
            best, src = prevM[j - 1], 0
            if prevX[j - 1] > best:
                best, src = prevX[j - 1], 1
            if prevY[j - 1] > best:
                best, src = prevY[j - 1], 2
            curM[j] = best + s
            code = src
            # X : sa'da bosluk -> j ilerler
            o, e = curM[j - 1] + gap_open, curX[j - 1] + gap_ext
            o2 = curY[j - 1] + gap_open
            best, src = o, 0
            if e > best:
                best, src = e, 1
            if o2 > best:
                best, src = o2, 2
            curX[j] = best
            code |= src << 2
            # Y : sb'de bosluk -> i ilerler
            o, e = prevM[j] + gap_open, prevY[j] + gap_ext
            o2 = prevX[j] + gap_open
            best, src = o, 0
            if o2 > best:
                best, src = o2, 1
            if e > best:
                best, src = e, 2
            curY[j] = best
            code |= src << 4
            row[j] = code
        prevM, prevX, prevY = curM, curX, curY
    # geri izleme
    i, j = n, m
    state = max(((prevM[m], 0), (prevX[m], 1), (prevY[m], 2)))[1]
    best_score = max(prevM[m], prevX[m], prevY[m])
    pairs = []
    while i > 0 or j > 0:
        code = ptr[i][j]
        if state == 0:
            src = code & 0b11
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
            state = src
        elif state == 1:
            src = (code >> 2) & 0b11
            j -= 1
            state = 0 if src == 0 else (1 if src == 1 else 2)
        else:
            src = (code >> 4) & 0b11
            i -= 1
            state = 0 if src == 0 else (1 if src == 1 else 2)
        if i < 0 or j < 0:
            break
    pairs.reverse()
    return pairs, best_score


# -----------------------------------------------------------------------------
# zincir secimi + koprü kurma
# -----------------------------------------------------------------------------
def best_chain_map(md_res, ref_chains, forced=None):
    """Referansin hangi zinciri MD ile en iyi hizalaniyorsa onu secer."""
    sa = "".join(r.one for r in md_res)
    best = None
    cands = [forced] if forced else sorted(ref_chains)
    for ch in cands:
        if ch not in ref_chains:
            sys.exit("HATA: referansta '%s' zinciri yok. Var olanlar: %s"
                     % (ch, ", ".join(sorted(ref_chains))))
        rr = ref_chains[ch]
        sb = "".join(r.one for r in rr)
        pairs, sc = align(sa, sb)
        if best is None or sc > best[0]:
            best = (sc, ch, rr, pairs)
    return best


def pair_stats(md_res, ref_res, pairs):
    ident = sum(1 for i, j in pairs if md_res[i].one == ref_res[j].one)
    return ident, len(pairs)


# -----------------------------------------------------------------------------
# etiketleme
# -----------------------------------------------------------------------------
def _nm(resname, num, short):
    """ARG224 ya da R224."""
    rn = resname.upper()
    if short:
        return "%s%s" % (AA3.get(rn, "X"), num)
    return "%s%s" % (rn, num)


def make_labeler(bridge, style, short):
    """md_no + md_resname -> gosterim etiketi. Karsiligi yoksa MD etiketini dondurur."""
    def lab(md_num, md_resname):
        g = bridge.get(md_num)
        md_txt = _nm(md_resname, md_num, short)
        if not g:
            return md_txt
        ref_txt = _nm(g[1], g[0], short)
        if style == "ref":
            return ref_txt
        if style == "ref_md":
            return "%s (%s)" % (ref_txt, md_txt)
        return "%s (%s)" % (md_txt, ref_txt)
    return lab


HDR_RE = re.compile(r"^([A-Za-z]{2,4})(\d+)\|(.+)$")


def rewrite_timeseries(path, lab, out):
    """Sutun basliklarindaki 'ARG144|Hydrophobic|prolif' kismini ref numarasiyla yeniden yazar."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        rows = list(rd)
    if not rows:
        print("atlandi (bos): %s" % path)
        return None
    hdr = rows[0]
    new, changed, miss = [], 0, []
    for h in hdr:
        mt = HDR_RE.match(h.strip())
        if not mt:
            new.append(h)
            continue
        rn, num, rest = mt.group(1).upper(), int(mt.group(2)), mt.group(3)
        txt = lab(num, rn)
        new.append("%s|%s" % (txt, rest))
        if txt.split(" ")[0] != "%s%d" % (rn, num):
            changed += 1
        else:
            miss.append(h)
    rows[0] = new
    base = os.path.splitext(os.path.basename(path))[0]
    dst = "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)
    note = ", %d sutun karsiliksiz" % len(miss) if miss else ""
    print("yazildi: %s  (%d sutun yeniden adlandirildi%s)" % (dst, changed, note))
    if miss:
        print("   karsiliksiz: %s" % ", ".join(miss[:8]))
    return dst


# ProLIF tip adlari -> makale dili
TYPE_NAME = {
    "Anionic": "Salt bridge", "Cationic": "Salt bridge",
    "HBAcceptor": "H-bond", "HBDonor": "H-bond",
    "Hydrophobic": "Hydrophobic", "VdWContact": "vdW contact",
    "PiStacking": "π-stacking", "FaceToFace": "π-stacking (F2F)",
    "EdgeToFace": "π-stacking (E2F)", "PiCation": "π–cation",
    "CationPi": "cation–π", "XBAcceptor": "Halogen bond", "XBDonor": "Halogen bond",
    "MetalAcceptor": "Metal", "MetalDonor": "Metal", "WaterBridge": "Water bridge",
}
# ayni kalintida iki H-bag yonu varsa ayirt etmek icin
TYPE_DIR = {"HBAcceptor": " (ligand acc.)", "HBDonor": " (ligand don.)",
           "Anionic": " (ligand −)", "Cationic": " (ligand +)",
           "XBAcceptor": " (ligand acc.)", "XBDonor": " (ligand don.)"}
# renk koru dostu (Okabe-Ito) renkler
TYPE_COLOUR = {
    "Salt bridge": "#D55E00", "H-bond": "#0072B2", "Hydrophobic": "#E69F00",
    "vdW contact": "#999999", "π-stacking": "#009E73", "π-stacking (F2F)": "#009E73",
    "π-stacking (E2F)": "#009E73", "π–cation": "#CC79A7", "cation–π": "#CC79A7",
    "Halogen bond": "#56B4E9", "Metal": "#F0E442", "Water bridge": "#56B4E9",
}


def plot_barcode(ts_path, occ_path, lab, out, primary, min_occ,
                 width_cm=17.0, color_mode="tip", order="doluluk", dpi=600,
                 font="Arial", fontsize=7.0, show_occ=True, raw_names=False, md_only_sep=True):
    """Zaman serisi + doluluk tablosundan makaleye uygun barkod sekli (ref etiketleriyle)."""
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager
        from matplotlib.colors import to_rgb
        from matplotlib.patches import Patch, Rectangle
    except ImportError as e:
        print("figure atlandi: %s (matplotlib/numpy gerekli)" % e)
        return

    with open(ts_path, newline="", encoding="utf-8-sig") as fh:
        ts = list(csv.DictReader(fh))
    with open(occ_path, newline="", encoding="utf-8-sig") as fh:
        occ = list(csv.DictReader(fh))
    if not ts or not occ:
        print("figure atlandi: bos table")
        return

    pcol, dcol = "doluluk_%s_%%" % primary, "docked_%s" % primary
    if pcol not in occ[0]:
        print("figure atlandi: '%s' sutunu doluluk tablosunda yok" % pcol)
        return
    has_docked = dcol in occ[0]

    def fnum(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return 0.0

    def resnum(r):
        num = None
        if r.get("kalinti_no"):
            try:
                num = int(float(r["kalinti_no"]))
            except ValueError:
                num = None
        rn = (r.get("kalinti_adi") or (r.get("kalinti") or "")[:3]).strip().upper()
        if num is None:
            mt = re.match(r"^([A-Za-z]{2,4})(\d+)$", (r.get("kalinti") or "").strip())
            if mt:
                rn, num = mt.group(1).upper(), int(mt.group(2))
        return rn, num

    keep = [r for r in occ
            if fnum(r[pcol]) >= min_occ or (has_docked and r.get(dcol) == "evet")]
    if not keep:
        keep = occ[:10]
    in_dock = (lambda r: r.get(dcol) == "evet") if has_docked else (lambda r: True)
    if order == "kalinti":
        keep.sort(key=lambda r: (not in_dock(r), resnum(r)[1] or 0, -fnum(r[pcol])))
    else:
        keep.sort(key=lambda r: (not in_dock(r), -fnum(r[pcol])))

    # --- yazi tipi
    fams = [f.name for f in font_manager.fontManager.ttflist]
    fam = font if font in fams else next((f for f in ("Arial", "Helvetica", "Liberation Sans",
                                                       "DejaVu Sans") if f in fams), "sans-serif")
    if fam != font:
        print("not: '%s' yazi tipi bulunamadi, '%s' kullanildi" % (font, fam))
    plt.rcParams.update({"font.family": fam, "font.size": fontsize, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6})

    times = np.array([fnum(r["zaman_ns"]) for r in ts])
    tscols = ts[0].keys()
    vecs, res_lbl, tips, occs, dock = [], [], [], [], []
    for r in keep:
        rn, num = resnum(r)
        key = "%s%d|%s|%s" % (rn, num, r["etkilesim"], primary) if num is not None else None
        if key not in tscols:
            key2 = "%s|%s|%s" % (r.get("kalinti", "").strip(), r["etkilesim"], primary)
            key = key2 if key2 in tscols else None
        vecs.append(np.array([str(x[key]).strip().lower() == "true" for x in ts], dtype=bool)
                    if key else np.zeros(len(ts), dtype=bool))
        res_lbl.append(lab(num, rn) if num is not None else r.get("kalinti", "?"))
        tips.append(r["etkilesim"])
        occs.append(fnum(r[pcol]))
        dock.append(r.get(dcol, "bilinmiyor") if has_docked else None)

    # gorunen tip adi; ayni kalintida ayni ada dusen iki tip varsa yon ekle
    disp = [t if raw_names else TYPE_NAME.get(t, t) for t in tips]
    seen = {}
    for i, (rl, d) in enumerate(zip(res_lbl, disp)):
        seen.setdefault((rl, d), []).append(i)
    for idx in seen.values():
        if len(idx) > 1:
            for i in idx:
                disp[i] += TYPE_DIR.get(tips[i], "")
    base_disp = [TYPE_NAME.get(t, t) for t in tips]

    def colour(i):
        if color_mode == "siyah":
            return (0.0, 0.0, 0.0)
        return to_rgb(TYPE_COLOUR.get(base_disp[i], "#444444"))

    nr = len(vecs)
    nt = len(times)
    img = np.ones((nr, nt, 3))
    for i, v in enumerate(vecs):
        img[i, v] = colour(i)
    dt = float(np.median(np.diff(times))) if nt > 1 else 1.0
    x0, x1 = times[0] - dt / 2, times[-1] + dt / 2

    # --- yerlesim
    cm = 1 / 2.54
    row_h = 0.42  # cm / satir
    height = max(4.0, row_h * nr + 2.6)
    ratios, axes_names = [], []
    if has_docked:
        ratios.append(1.0)
        axes_names.append("dock")
    ratios.append(30.0)
    axes_names.append("md")
    if show_occ:
        ratios += [1.6, 5.0]          # bosluk + doluluk cubugu
        axes_names += ["gap", "occ"]
    fig, axs = plt.subplots(1, len(ratios), figsize=(width_cm * cm, height * cm), sharey=True,
                            gridspec_kw={"width_ratios": ratios, "wspace": 0.04})
    axs = np.atleast_1d(axs)
    A = dict(zip(axes_names, axs))
    if "gap" in A:
        A["gap"].set_axis_off()
        axs = np.array([a_ for n_, a_ in zip(axes_names, axs) if n_ != "gap"])
    ax = A["md"]

    ax.imshow(img, aspect="auto", interpolation="nearest", extent=(x0, x1, nr, 0))
    ax.set_xlim(x0, x1)
    ax.set_ylim(nr, 0)
    ax.set_xlabel("Time (ns)")
    for y in range(1, nr):
        ax.axhline(y, color="#DDDDDD", lw=0.4)

    # gruplar arasi ayirici: docked'ta olanlar / yalnizca MD'de olanlar
    n_dk = sum(1 for d in dock if d == "evet") if has_docked else 0
    if has_docked and md_only_sep and 0 < n_dk < nr:
        for a_ in axs:
            a_.axhline(n_dk, color="black", lw=0.9)

    # docked sutunu
    if has_docked:
        axd = A["dock"]
        axd.set_xlim(0, 1)
        for i, d in enumerate(dock):
            if d == "evet":
                axd.add_patch(Rectangle((0.12, i + 0.12), 0.76, 0.76, color=colour(i), lw=0))
            elif d not in ("hayir",):
                axd.text(0.5, i + 0.5, "?", ha="center", va="center", fontsize=fontsize - 1,
                         color="#777777")
        axd.set_xticks([0.5])
        axd.set_xticklabels(["Docked"], rotation=90)
        axd.xaxis.set_ticks_position("top")
        axd.tick_params(axis="x", length=0, pad=2)
        for y in range(1, nr):
            axd.axhline(y, color="#DDDDDD", lw=0.4)
        ax.text(0.5, 1.02, "MD", transform=ax.transAxes, ha="center", va="bottom")
        lab_ax = axd
        for a_ in axs[1:]:
            a_.tick_params(axis="y", length=0)
    else:
        lab_ax = ax

    # doluluk cubugu
    if show_occ:
        axo = A["occ"]
        cols = [colour(i) for i in range(nr)]
        axo.barh(np.arange(nr) + 0.5, occs, height=0.62, color=cols, lw=0)
        for i, o in enumerate(occs):
            axo.text(min(o, 100) + 3, i + 0.5, "%.0f" % o, va="center", ha="left",
                     fontsize=fontsize - 0.5)
        axo.set_xlim(0, 130)
        axo.set_xticks([0, 50, 100] if width_cm >= 12 else [0, 100])
        axo.set_xlabel("Occupancy (%)")
        axo.spines["right"].set_visible(False)
        axo.spines["top"].set_visible(False)

    lab_ax.set_yticks(np.arange(nr) + 0.5)
    lab_ax.set_yticklabels(["%s  %s" % (r_, d_) for r_, d_ in zip(res_lbl, disp)])
    lab_ax.tick_params(axis="y", length=0)

    # gosterge (yalnizca kullanilan tipler)
    if color_mode != "siyah":
        used = []
        for d in base_disp:
            if d not in used:
                used.append(d)
        handles = [Patch(facecolor=TYPE_COLOUR.get(d, "#444444"), label=d) for d in used]
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
                  ncol=len(handles), frameon=False, handlelength=1.0, handleheight=0.8,
                  columnspacing=1.2, borderaxespad=0.2)

    fn = "%s_etkilesim_makale" % out
    fig.savefig(fn + ".pdf", bbox_inches="tight")
    fig.savefig(fn + ".svg", bbox_inches="tight")
    fig.savefig(fn + ".png", dpi=dpi, bbox_inches="tight")
    try:
        fig.savefig(fn + ".tiff", dpi=dpi, bbox_inches="tight",
                    pil_kwargs={"compression": "tiff_lzw"})
        ext = "pdf / .svg / .png / .tiff"
    except Exception:
        ext = "pdf / .svg / .png"
    plt.close(fig)
    print("yazildi: %s.%s  (%d satir, %.1f x %.1f cm, %d dpi)" % (fn, ext, nr, width_cm, height, dpi))


# -----------------------------------------------------------------------------
# ana akis
# -----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--md", required=True, help="MD sisteminin PDB'si (tablolardakiyle ayni numaralar)")
    p.add_argument("--ref", required=True, nargs="+", help="referans kristal PDB(ler)")
    p.add_argument("--ref-name", nargs="+", default=None,
                   help="her referans icin short ad (varsayilan: dosya adi)")
    p.add_argument("--md-chain", default=None, help="MD'de kullanilacak zincir (varsayilan: en uzun)")
    p.add_argument("--ref-chain", nargs="+", default=None,
                   help="her referans icin zincir (varsayilan: en iyi hizalanan)")
    p.add_argument("--table", nargs="*", default=[],
                   help="ref numarasi eklenecek CSV tablolari (doluluk / docked_karsilastirma)")
    p.add_argument("--check", nargs="*", default=[],
                   help="referans numaralandirmasinda beklenen kalintilar, or. R118 D151 Y406")
    p.add_argument("--check-ref", default=None,
                   help="--check hangi referansa gore (varsayilan: ilk referans)")
    p.add_argument("--main-ref", default=None,
                   help="'kalinti_ref' sutunu, zaman serisi basliklari ve figure etiketleri icin "
                        "kullanilacak referans (varsayilan: ilk referans)")
    p.add_argument("--label", choices=["ref", "ref_md", "md_ref"], default="ref",
                   help="label bicimi: ref=ARG224, ref_md=ARG224 (ARG144), md_ref=ARG144 (ARG224)")
    p.add_argument("--short", action="store_true",
                   help="tek harfli gosterim (ARG224 yerine R224)")
    p.add_argument("--time-series", nargs="*", default=[],
                   help="sutun BASLIKLARI 'KALINTI###|etkilesim|olcut' bicimli CSV(ler); "
                        "basliklar ana referansa gore yeniden yazilir")
    p.add_argument("--figure", action="store_true",
                   help="zaman serisinden barkod sekli yeniden cizilir (ref etiketleriyle). "
                        "--time-series ve doluluk tablosu (--table) gerekir")
    p.add_argument("--figure-primary", choices=["prolif", "plip"], default="prolif",
                   help="sekilde kullanilacak olcut seti (varsayilan: prolif)")
    p.add_argument("--figure-min-occupancy", type=float, default=10.0,
                   help="sekle alinacak en dusuk doluluk %% (docked'da olanlar her halukarda girer)")
    p.add_argument("--figure-width", type=float, default=17.0,
                   help="figure genisligi cm (tek sutun ~8.5, cift sutun ~17; varsayilan 17)")
    p.add_argument("--figure-colour", choices=["tip", "siyah"], default="tip",
                   help="tip=etkilesim tipine gore renkli (varsayilan), siyah=siyah-beyaz")
    p.add_argument("--figure-order", choices=["doluluk", "kalinti"], default="doluluk",
                   help="satir sirasi: doluluga gore ya da kalinti numarasina gore")
    p.add_argument("--figure-dpi", type=int, default=600, help="PNG/TIFF cozunurlugu (varsayilan 600)")
    p.add_argument("--figure-font", default="Arial", help="yazi tipi (varsayilan Arial)")
    p.add_argument("--figure-fontsize", type=float, default=7.0, help="yazi boyutu pt (varsayilan 7)")
    p.add_argument("--figure-no-occupancy", action="store_true",
                   help="sagdaki doluluk cubugunu cizme")
    p.add_argument("--figure-raw-name", action="store_true",
                   help="ProLIF tip adlarini oldugu gibi yaz (HBAcceptor, Anionic...)")
    p.add_argument("--min-identity", type=float, default=25.0,
                   help="bu yuzdenin altinda hizalama guvenilmez sayilir ve uyarilir")
    p.add_argument("-o", "--out", default="koprü", help="cikti on eki")
    a = p.parse_args()

    names = a.ref_name or [os.path.splitext(os.path.basename(x))[0] for x in a.ref]
    if len(names) != len(a.ref):
        sys.exit("HATA: --ref-name sayisi --ref sayisiyla ayni olmali.")
    refch = a.ref_chain or [None] * len(a.ref)
    if len(refch) != len(a.ref):
        sys.exit("HATA: --ref-chain sayisi --ref sayisiyla ayni olmali.")

    # --- MD
    md_chains = read_pdb_chains(a.md)
    if a.md_chain:
        if a.md_chain not in md_chains:
            sys.exit("HATA: MD'de '%s' zinciri yok. Var olanlar: %s"
                     % (a.md_chain, ", ".join(sorted(md_chains))))
        md_res = md_chains[a.md_chain]
    else:
        md_res = max(md_chains.values(), key=len)
    md_res.sort(key=lambda r: (r.num, r.icode))
    print("MD : %s  ->  %d kalinti, numara araligi %d-%d, zincir '%s'"
          % (os.path.basename(a.md), len(md_res), md_res[0].num, md_res[-1].num, md_res[0].chain))
    if len(md_chains) > 1:
        print("     (uyari: %d zincir var, '%s' kullanildi; --md-chain ile degistir)"
              % (len(md_chains), md_res[0].chain))

    # --- her referans icin koprü
    bridges = {}   # ad -> {md_num: (ref_numstr, ref_name, ayni_mi)}
    report = []
    for path, nm, fch in zip(a.ref, names, refch):
        rc = read_pdb_chains(path)
        sc, ch, ref_res, pairs = best_chain_map(md_res, rc, fch)
        ident, npair = pair_stats(md_res, ref_res, pairs)
        pct = 100.0 * ident / npair if npair else 0.0
        mp = {}
        shifts = {}
        for i, j in pairs:
            m, r = md_res[i], ref_res[j]
            mp[m.num] = (r.numstr, r.name, m.one == r.one)
            if not r.icode.strip():
                shifts[r.num - m.num] = shifts.get(r.num - m.num, 0) + 1
        bridges[nm] = mp
        top = sorted(shifts.items(), key=lambda kv: -kv[1])[:4]
        shift_txt = ", ".join("%+d (%d kalinti)" % (k, v) for k, v in top)
        print("REF: %-10s %s  zincir '%s'  %d/%d eslesme, ozdeslik %%%.1f"
              % (nm, os.path.basename(path), ch, npair, len(ref_res), pct))
        print("     kayma dagilimi: %s" % (shift_txt or "-"))
        if pct < a.min_identity:
            print("     !! UYARI: ozdeslik dusuk, bu hizalamaya guvenme. Yapisal hizalama kullan.")
        if len(shifts) > 1:
            print("     not: kayma sabit degil -> sabit bir offset ile donusturmek YANLIS olurdu.")
        report.append((nm, pct, npair))

    # --- koprü tablosu
    bpath = "%s_residue_bridge.csv" % a.out
    cols = ["md_no", "md_kalinti"]
    for nm in names:
        cols += ["%s_no" % nm, "%s_kalinti" % nm, "%s_ayni_aa" % nm]
    with open(bpath, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for m in md_res:
            row = [m.num, m.name]
            for nm in names:
                g = bridges[nm].get(m.num)
                row += [g[0], g[1], "evet" if g[2] else "hayir"] if g else ["", "", ""]
            w.writerow(row)
    print("\nyazildi: %s" % bpath)

    # --- check listesi
    if a.check:
        knm = a.check_ref or names[0]
        if knm not in bridges:
            sys.exit("HATA: --check-ref '%s' referanslar arasinda yok." % knm)
        rev = {}
        for mnum, (rnum, rname, same) in bridges[knm].items():
            rev[rnum] = (mnum, rname, same)
        md_by_num = {r.num: r for r in md_res}
        print("\nAKTIF BOLGE KONTROL LISTESI (%s numaralandirmasi)" % knm)
        bad = 0
        for tok in a.check:
            mt = re.match(r"^([A-Za-z])(\d+[A-Za-z]?)$", tok.strip())
            if not mt:
                print("  %-7s  ? bicim taninmadi (ornek: R118)" % tok)
                bad += 1
                continue
            exp_one, rnum = mt.group(1).upper(), mt.group(2)
            hit = rev.get(rnum)
            if not hit:
                print("  %-7s  -> MD'de karsiligi YOK (hizalamada bosluk)" % tok)
                bad += 1
                continue
            mnum, rname, _ = hit
            mres = md_by_num[mnum]
            ok_ref = AA3.get(rname, "X") == exp_one
            ok_md = mres.one == exp_one
            flag = "OK " if (ok_ref and ok_md) else "!! "
            if not (ok_ref and ok_md):
                bad += 1
            extra = ""
            if not ok_ref:
                extra += "  [referansta %s var, %s beklendi]" % (rname, ONE2THREE.get(exp_one, exp_one))
            if ok_ref and not ok_md:
                extra += "  [MD'de %s -> mutasyon mu?]" % mres.name
            print("  %s%-7s -> MD %s%d%s" % (flag, tok, mres.name, mres.num, extra))
        if bad:
            print("  %d satirda sorun var. Hizalamayi ya da --check listesini gozden gecir." % bad)
        else:
            print("  hepsi tutuyor; hizalama aktif bolgede guvenilir.")

    # --- ana referans ve etiketleyici
    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("HATA: --main-ref '%s' referanslar arasinda yok." % anm)
    lab = make_labeler(bridges[anm], a.label, a.short)
    if len(names) > 1 or a.label != "ref" or a.short:
        print("\netiketler '%s' referansina gore, bicim '%s'%s"
              % (anm, a.label, ", tek harfli" if a.short else ""))

    # --- tablolari zenginlestir
    occ_out = None
    for t in a.table:
        d = enrich_table(t, bridges, names, a.out, lab)
        if occ_out is None and d and "doluluk" in os.path.basename(t).lower():
            occ_out = d

    # --- zaman serisi basliklari
    ts_out = None
    for t in a.time_series:
        d = rewrite_timeseries(t, lab, a.out)
        if ts_out is None:
            ts_out = t

    # --- figure
    if a.figure:
        if not ts_out:
            print("figure atlandi: --time-series verilmedi")
        elif not a.table:
            print("figure atlandi: doluluk tablosu (--table) verilmedi")
        else:
            src = None
            for t in a.table:
                if "doluluk" in os.path.basename(t).lower():
                    src = t
                    break
            plot_barcode(ts_out, src or a.table[0], lab, a.out,
                         a.figure_primary, a.figure_min_occupancy,
                         width_cm=a.figure_width, color_mode=a.figure_colour,
                         order=a.figure_order, dpi=a.figure_dpi, font=a.figure_font,
                         fontsize=a.figure_fontsize, show_occ=not a.figure_no_occupancy,
                         raw_names=a.figure_raw_name)


def enrich_table(path, bridges, names, out, lab=None):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        print("atlandi (bos): %s" % path)
        return
    cols = list(rows[0].keys())
    has_no = "kalinti_no" in cols
    miss = 0
    for r in rows:
        if has_no and str(r.get("kalinti_no", "")).strip():
            try:
                num = int(float(r["kalinti_no"]))
            except ValueError:
                num = None
        else:
            mt = re.match(r"^([A-Za-z]{2,4})(\d+)$", str(r.get("kalinti", "")).strip())
            num = int(mt.group(2)) if mt else None
        aa = str(r.get("kalinti_adi") or (r.get("kalinti") or "")[:3]).strip().upper()
        if lab is not None:
            r["kalinti_ref"] = lab(num, aa) if num is not None else r.get("kalinti", "")
        for nm in names:
            g = bridges[nm].get(num) if num is not None else None
            if g:
                r["%s_no" % nm] = g[0]
                r["%s_kalinti" % nm] = "%s%s" % (g[1], g[0])
            else:
                r["%s_no" % nm] = ""
                r["%s_kalinti" % nm] = ""
                miss += 1
        if aa and num is not None and aa not in AA3:
            pass
    newcols = cols[:]
    if lab is not None:
        newcols += ["kalinti_ref"]
    for nm in names:
        newcols += ["%s_no" % nm, "%s_kalinti" % nm]
    base = os.path.splitext(os.path.basename(path))[0]
    dst = "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=newcols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("yazildi: %s  (%d satir%s)"
          % (dst, len(rows), ", %d karsiliksiz hucre" % miss if miss else ""))
    return dst


if __name__ == "__main__":
    main()
