#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""residue_number_bridge.py  version 2  (paper figure)

Converts MD residue numbers into the numbering of the reference crystal structures.

The numbers in the interaction_occupancy_docked.py outputs are those of the
simulation topology (tpr resinfo.nr, or sequential starting from 1). The numbers
in the literature / in the PLIP table are the crystal structures' own numbering
(e.g. N2 numbering in influenza neuraminidase: R118, D151, R292, Y406...).
The difference between the two is NOT a constant number: because of
insertions/deletions the offset varies by region. This script builds a
residue-to-residue bridge by sequence alignment and writes an auditable table.

Usage:
  python3 residue_number_bridge.py --md md_ref.pdb --ref 3TI5.pdb 6G01.pdb \
      --ref-name N2 B --table kompleks1_occupancy.csv kompleks1_docked_comparison.csv \
      --check R118 E119 D151 R152 R224 E276 R292 R371 Y406 -o kompleks1

  --md       : a PDB of the MD system. Its numbers must be the SAME as those in
               the interaction tables. If you used a tpr:
                 gmx trjconv -s md.tpr -f md_fit.xtc -dump 0 -o md_ref.pdb
               and if the tables say 'tpr (resinfo.nr)', then this PDB's numbers
               are the same as well; if you are not sure, compare the residue
               NAMES in the output table with your own table (the script already
               checks this).
  --ref      : one or more reference PDBs (raw file downloaded from RCSB).
  --check  : expected active-site residues in the REFERENCE numbering.
               Each one is a single letter + number (R118). The script reports
               which MD residue each of them falls on and whether the amino acid
               type matches. If it does not match, the alignment is unreliable.

Output:
  <prefix>_residue_bridge.csv   reference counterparts for each MD residue
  <prefix>_<table>_ref.csv      ref-numbered version of the given tables
  to screen: identity percentage, offset distribution, check list result

Dependency: Python 3 standard library only (numpy is used if available, not required).
"""

import argparse
import csv
import os
import re
import sys

# -----------------------------------------------------------------------------
# amino acid names (including Amber/CHARMM protonation variants)
# -----------------------------------------------------------------------------
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O",
    # protonation / disulfide variants
    "HIE": "H", "HID": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "GLH": "E", "ASH": "D", "LYN": "K", "CYX": "C", "CYM": "C", "ARN": "R",
    # frequently seen modified residues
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
# PDB reading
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
    """Extracts chain -> [Res] from the CA atoms. Takes ATOM and HETATMs such as MSE."""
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
        sys.exit("ERROR: no amino acid with a CA atom found in %s." % path)
    return chains


# -----------------------------------------------------------------------------
# Gotoh global alignment (affine gap)
# -----------------------------------------------------------------------------
def align(sa, sb, gap_open=-11, gap_ext=-1):
    """sa, sb: one-letter sequences. Returns: [(i, j)] matching index pairs."""
    n, m = len(sa), len(sb)
    NEG = float("-inf")
    # M: ending with a match, X: gap in sa, Y: gap in sb
    prevM = [NEG] * (m + 1)
    prevX = [NEG] * (m + 1)
    prevY = [NEG] * (m + 1)
    prevM[0] = 0.0
    for j in range(1, m + 1):
        prevX[j] = gap_open + gap_ext * (j - 1)
    ptr = [bytearray(m + 1) for _ in range(n + 1)]  # 3 states, 2 bits each
    for j in range(1, m + 1):
        ptr[0][j] = 0b010101  # all from X
    for i in range(1, n + 1):
        curM = [NEG] * (m + 1)
        curX = [NEG] * (m + 1)
        curY = [NEG] * (m + 1)
        curY[0] = gap_open + gap_ext * (i - 1)
        row = ptr[i]
        row[0] = 0b101010  # all from Y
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
            # X : gap in sa -> j advances
            o, e = curM[j - 1] + gap_open, curX[j - 1] + gap_ext
            o2 = curY[j - 1] + gap_open
            best, src = o, 0
            if e > best:
                best, src = e, 1
            if o2 > best:
                best, src = o2, 2
            curX[j] = best
            code |= src << 2
            # Y : gap in sb -> i advances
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
    # traceback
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
# chain selection + building the bridge
# -----------------------------------------------------------------------------
def best_chain_map(md_res, ref_chains, forced=None):
    """Selects whichever chain of the reference aligns best with the MD."""
    sa = "".join(r.one for r in md_res)
    best = None
    cands = [forced] if forced else sorted(ref_chains)
    for ch in cands:
        if ch not in ref_chains:
            sys.exit("ERROR: no chain '%s' in the reference. Available: %s"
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
# labelling
# -----------------------------------------------------------------------------
def _nm(resname, num, short):
    """ARG224 ya da R224."""
    rn = resname.upper()
    if short:
        return "%s%s" % (AA3.get(rn, "X"), num)
    return "%s%s" % (rn, num)


def make_labeler(bridge, style, short):
    """md_no + md_resname -> display label. Returns the MD label if there is no counterpart."""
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

# ---------------------------------------------------------------------------
# Backward compatibility with tables written before the column names were
# switched to English. Their Turkish headers and yes/no values are mapped onto
# the current ones while reading, so earlier runs need not be repeated.
LEGACY_COLUMNS = {
    "kalinti": "residue", "kalinti_adi": "residue_name", "kalinti_no": "residue_no",
    "kalinti_ref": "residue_ref", "md_kalinti": "md_residue", "zincir": "chain",
    "etkilesim": "interaction", "zaman_ns": "time_ns", "durum": "status",
    "not": "note", "aciklama": "description", "olcut": "criterion", "kare": "frame",
}
LEGACY_VALUES = {"evet": "yes", "hayir": "no", "bilinmiyor": "unknown"}


def accept_legacy(rows):
    """Maps the Turkish column names/values of older tables onto the current ones."""
    for r in rows:
        for old, new in LEGACY_COLUMNS.items():
            if old in r and new not in r:
                r[new] = r.pop(old)
        for k in [k for k in r if k.startswith("doluluk_")]:
            r["occupancy_" + k[len("doluluk_"):]] = r.pop(k)
        for k in [k for k in r if k.startswith("docked_")]:
            if r[k] in LEGACY_VALUES:
                r[k] = LEGACY_VALUES[r[k]]
    return rows



def rewrite_timeseries(path, lab, out):
    """Rewrites the 'ARG144|Hydrophobic|prolif' part of the column headers with the ref number."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        rows = list(rd)
    if not rows:
        print("skipped (empty): %s" % path)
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
    note = ", %d columns unmatched" % len(miss) if miss else ""
    print("written: %s  (%d columns renamed%s)" % (dst, changed, note))
    if miss:
        print("   unmatched: %s" % ", ".join(miss[:8]))
    return dst


# ProLIF type names -> paper wording
TYPE_NAME = {
    "Anionic": "Salt bridge", "Cationic": "Salt bridge",
    "HBAcceptor": "H-bond", "HBDonor": "H-bond",
    "Hydrophobic": "Hydrophobic", "VdWContact": "vdW contact",
    "PiStacking": "π-stacking", "FaceToFace": "π-stacking (F2F)",
    "EdgeToFace": "π-stacking (E2F)", "PiCation": "π–cation",
    "CationPi": "cation–π", "XBAcceptor": "Halogen bond", "XBDonor": "Halogen bond",
    "MetalAcceptor": "Metal", "MetalDonor": "Metal", "WaterBridge": "Water bridge",
}
# to tell apart two H-bond directions on the same residue
TYPE_DIR = {"HBAcceptor": " (ligand acc.)", "HBDonor": " (ligand don.)",
           "Anionic": " (ligand −)", "Cationic": " (ligand +)",
           "XBAcceptor": " (ligand acc.)", "XBDonor": " (ligand don.)"}
# colour-blind friendly (Okabe-Ito) colours
TYPE_COLOUR = {
    "Salt bridge": "#D55E00", "H-bond": "#0072B2", "Hydrophobic": "#E69F00",
    "vdW contact": "#999999", "π-stacking": "#009E73", "π-stacking (F2F)": "#009E73",
    "π-stacking (E2F)": "#009E73", "π–cation": "#CC79A7", "cation–π": "#CC79A7",
    "Halogen bond": "#56B4E9", "Metal": "#F0E442", "Water bridge": "#56B4E9",
}


def plot_barcode(ts_path, occ_path, lab, out, primary, min_occ,
                 width_cm=17.0, color_mode="type", order="occupancy", dpi=600,
                 font="Arial", fontsize=7.0, show_occ=True, raw_names=False, md_only_sep=True):
    """Paper-ready barcode figure from the time series + occupancy table (with ref labels)."""
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager
        from matplotlib.colors import to_rgb
        from matplotlib.patches import Patch, Rectangle
    except ImportError as e:
        print("figure skipped: %s (matplotlib/numpy required)" % e)
        return

    with open(ts_path, newline="", encoding="utf-8-sig") as fh:
        ts = accept_legacy(list(csv.DictReader(fh)))
    with open(occ_path, newline="", encoding="utf-8-sig") as fh:
        occ = accept_legacy(list(csv.DictReader(fh)))
    if not ts or not occ:
        print("figure skipped: empty table")
        return

    pcol, dcol = "occupancy_%s_%%" % primary, "docked_%s" % primary
    if pcol not in occ[0]:
        print("figure skipped: column '%s' is not in the occupancy table" % pcol)
        return
    has_docked = dcol in occ[0]

    def fnum(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return 0.0

    def resnum(r):
        num = None
        if r.get("residue_no"):
            try:
                num = int(float(r["residue_no"]))
            except ValueError:
                num = None
        rn = (r.get("residue_name") or (r.get("residue") or "")[:3]).strip().upper()
        if num is None:
            mt = re.match(r"^([A-Za-z]{2,4})(\d+)$", (r.get("residue") or "").strip())
            if mt:
                rn, num = mt.group(1).upper(), int(mt.group(2))
        return rn, num

    keep = [r for r in occ
            if fnum(r[pcol]) >= min_occ or (has_docked and r.get(dcol) == "yes")]
    if not keep:
        keep = occ[:10]
    in_dock = (lambda r: r.get(dcol) == "yes") if has_docked else (lambda r: True)
    if order == "residue":
        keep.sort(key=lambda r: (not in_dock(r), resnum(r)[1] or 0, -fnum(r[pcol])))
    else:
        keep.sort(key=lambda r: (not in_dock(r), -fnum(r[pcol])))

    # --- font
    fams = [f.name for f in font_manager.fontManager.ttflist]
    fam = font if font in fams else next((f for f in ("Arial", "Helvetica", "Liberation Sans",
                                                       "DejaVu Sans") if f in fams), "sans-serif")
    if fam != font:
        print("note: font '%s' not found, '%s' used instead" % (font, fam))
    plt.rcParams.update({"font.family": fam, "font.size": fontsize, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6})

    times = np.array([fnum(r["time_ns"]) for r in ts])
    tscols = ts[0].keys()
    vecs, res_lbl, tips, occs, dock = [], [], [], [], []
    for r in keep:
        rn, num = resnum(r)
        key = "%s%d|%s|%s" % (rn, num, r["interaction"], primary) if num is not None else None
        if key not in tscols:
            key2 = "%s|%s|%s" % (r.get("residue", "").strip(), r["interaction"], primary)
            key = key2 if key2 in tscols else None
        vecs.append(np.array([str(x[key]).strip().lower() == "true" for x in ts], dtype=bool)
                    if key else np.zeros(len(ts), dtype=bool))
        res_lbl.append(lab(num, rn) if num is not None else r.get("residue", "?"))
        tips.append(r["interaction"])
        occs.append(fnum(r[pcol]))
        dock.append(r.get(dcol, "unknown") if has_docked else None)

    # displayed type name; if two types fall on the same name in the same residue, add the direction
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
        if color_mode == "black":
            return (0.0, 0.0, 0.0)
        return to_rgb(TYPE_COLOUR.get(base_disp[i], "#444444"))

    nr = len(vecs)
    nt = len(times)
    img = np.ones((nr, nt, 3))
    for i, v in enumerate(vecs):
        img[i, v] = colour(i)
    dt = float(np.median(np.diff(times))) if nt > 1 else 1.0
    x0, x1 = times[0] - dt / 2, times[-1] + dt / 2

    # --- layout
    cm = 1 / 2.54
    row_h = 0.42  # cm / row
    height = max(4.0, row_h * nr + 2.6)
    ratios, axes_names = [], []
    if has_docked:
        ratios.append(1.0)
        axes_names.append("dock")
    ratios.append(30.0)
    axes_names.append("md")
    if show_occ:
        ratios += [1.6, 5.0]          # gap + occupancy bar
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

    # separator between groups: present in docked / only in MD
    n_dk = sum(1 for d in dock if d == "yes") if has_docked else 0
    if has_docked and md_only_sep and 0 < n_dk < nr:
        for a_ in axs:
            a_.axhline(n_dk, color="black", lw=0.9)

    # docked column
    if has_docked:
        axd = A["dock"]
        axd.set_xlim(0, 1)
        for i, d in enumerate(dock):
            if d == "yes":
                axd.add_patch(Rectangle((0.12, i + 0.12), 0.76, 0.76, color=colour(i), lw=0))
            elif d not in ("no",):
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

    # occupancy bar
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

    # legend (only the types in use)
    if color_mode != "black":
        used = []
        for d in base_disp:
            if d not in used:
                used.append(d)
        handles = [Patch(facecolor=TYPE_COLOUR.get(d, "#444444"), label=d) for d in used]
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
                  ncol=len(handles), frameon=False, handlelength=1.0, handleheight=0.8,
                  columnspacing=1.2, borderaxespad=0.2)

    fn = "%s_interactions_paper" % out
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
    print("written: %s.%s  (%d rows, %.1f x %.1f cm, %d dpi)" % (fn, ext, nr, width_cm, height, dpi))


# -----------------------------------------------------------------------------
# main flow
# -----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--md", required=True, help="PDB of the MD system (same numbers as in the tables)")
    p.add_argument("--ref", required=True, nargs="+", help="reference crystal PDB(s)")
    p.add_argument("--ref-name", nargs="+", default=None,
                   help="short name for each reference (default: file name)")
    p.add_argument("--md-chain", default=None, help="chain to use in the MD (default: the longest)")
    p.add_argument("--ref-chain", nargs="+", default=None,
                   help="chain for each reference (default: the best aligning one)")
    p.add_argument("--table", nargs="*", default=[],
                   help="CSV tables to add the ref number to (occupancy / docked comparison)")
    p.add_argument("--check", nargs="*", default=[],
                   help="residues expected in the reference numbering, e.g. R118 D151 Y406")
    p.add_argument("--check-ref", default=None,
                   help="which reference --check refers to (default: first reference)")
    p.add_argument("--main-ref", default=None,
                   help="reference to use for the 'residue_ref' column, the time series headers and the figure "
                        "labels (default: first reference)")
    p.add_argument("--label", choices=["ref", "ref_md", "md_ref"], default="ref",
                   help="label format: ref=ARG224, ref_md=ARG224 (ARG144), md_ref=ARG144 (ARG224)")
    p.add_argument("--short", action="store_true",
                   help="one-letter notation (R224 instead of ARG224)")
    p.add_argument("--time-series", nargs="*", default=[],
                   help="CSV(s) whose column HEADERS have the form 'RESIDUE###|interaction|measure'; "
                        "headers are rewritten according to the main reference")
    p.add_argument("--figure", action="store_true",
                   help="redraw the barcode figure from the time series (with ref labels). "
                        "requires --time-series and an occupancy table (--table)")
    p.add_argument("--figure-primary", choices=["prolif", "plip"], default="prolif",
                   help="measure set to use in the figure (default: prolif)")
    p.add_argument("--figure-min-occupancy", type=float, default=10.0,
                   help="lowest occupancy %% to include in the figure (those present in docked are always included)")
    p.add_argument("--figure-width", type=float, default=17.0,
                   help="figure width in cm (single column ~8.5, double column ~17; default 17)")
    p.add_argument("--figure-colour", choices=["type", "black"], default="type",
                   help="tip=coloured by interaction type (default), black=black and white")
    p.add_argument("--figure-order", choices=["occupancy", "residue"], default="occupancy",
                   help="row order: by occupancy or by residue number")
    p.add_argument("--figure-dpi", type=int, default=600, help="PNG/TIFF resolution (default 600)")
    p.add_argument("--figure-font", default="Arial", help="font (default Arial)")
    p.add_argument("--figure-fontsize", type=float, default=7.0, help="font size in pt (default 7)")
    p.add_argument("--figure-no-occupancy", action="store_true",
                   help="do not draw the occupancy bar on the right")
    p.add_argument("--figure-raw-name", action="store_true",
                   help="write the ProLIF type names as they are (HBAcceptor, Anionic...)")
    p.add_argument("--min-identity", type=float, default=25.0,
                   help="below this percentage the alignment is considered unreliable and a warning is printed")
    p.add_argument("-o", "--out", default="bridge", help="output prefix")
    a = p.parse_args()

    names = a.ref_name or [os.path.splitext(os.path.basename(x))[0] for x in a.ref]
    if len(names) != len(a.ref):
        sys.exit("ERROR: the number of --ref-name values must match the number of --ref values.")
    refch = a.ref_chain or [None] * len(a.ref)
    if len(refch) != len(a.ref):
        sys.exit("ERROR: the number of --ref-chain values must match the number of --ref values.")

    # --- MD
    md_chains = read_pdb_chains(a.md)
    if a.md_chain:
        if a.md_chain not in md_chains:
            sys.exit("ERROR: no chain '%s' in the MD. Available: %s"
                     % (a.md_chain, ", ".join(sorted(md_chains))))
        md_res = md_chains[a.md_chain]
    else:
        md_res = max(md_chains.values(), key=len)
    md_res.sort(key=lambda r: (r.num, r.icode))
    print("MD : %s  ->  %d residues, number range %d-%d, chain '%s'"
          % (os.path.basename(a.md), len(md_res), md_res[0].num, md_res[-1].num, md_res[0].chain))
    if len(md_chains) > 1:
        print("     (warning: %d chains present, '%s' used; change it with --md-chain)"
              % (len(md_chains), md_res[0].chain))

    # --- bridge for each reference
    bridges = {}   # name -> {md_num: (ref_numstr, ref_name, same_aa)}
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
        shift_txt = ", ".join("%+d (%d residues)" % (k, v) for k, v in top)
        print("REF: %-10s %s  chain '%s'  %d/%d matches, identity %%%.1f"
              % (nm, os.path.basename(path), ch, npair, len(ref_res), pct))
        print("     offset distribution: %s" % (shift_txt or "-"))
        if pct < a.min_identity:
            print("     !! WARNING: identity is low, do not trust this alignment. Use structural alignment.")
        if len(shifts) > 1:
            print("     note: the offset is not constant -> converting with one fixed offset would be WRONG.")
        report.append((nm, pct, npair))

    # --- bridge table
    bpath = "%s_residue_bridge.csv" % a.out
    cols = ["md_no", "md_residue"]
    for nm in names:
        cols += ["%s_no" % nm, "%s_residue" % nm, "%s_same_aa" % nm]
    with open(bpath, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for m in md_res:
            row = [m.num, m.name]
            for nm in names:
                g = bridges[nm].get(m.num)
                row += [g[0], g[1], "yes" if g[2] else "no"] if g else ["", "", ""]
            w.writerow(row)
    print("\nwritten: %s" % bpath)

    # --- check list
    if a.check:
        knm = a.check_ref or names[0]
        if knm not in bridges:
            sys.exit("ERROR: --check-ref '%s' is not among the references." % knm)
        rev = {}
        for mnum, (rnum, rname, same) in bridges[knm].items():
            rev[rnum] = (mnum, rname, same)
        md_by_num = {r.num: r for r in md_res}
        print("\nACTIVE SITE CHECK LIST (%s numbering)" % knm)
        bad = 0
        for tok in a.check:
            mt = re.match(r"^([A-Za-z])(\d+[A-Za-z]?)$", tok.strip())
            if not mt:
                print("  %-7s  ? format not recognised (example: R118)" % tok)
                bad += 1
                continue
            exp_one, rnum = mt.group(1).upper(), mt.group(2)
            hit = rev.get(rnum)
            if not hit:
                print("  %-7s  -> NO counterpart in the MD (gap in the alignment)" % tok)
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
                extra += "  [reference has %s, %s was expected]" % (rname, ONE2THREE.get(exp_one, exp_one))
            if ok_ref and not ok_md:
                extra += "  [MD has %s -> a mutation?]" % mres.name
            print("  %s%-7s -> MD %s%d%s" % (flag, tok, mres.name, mres.num, extra))
        if bad:
            print("  %d rows have problems. Review the alignment or the --check list." % bad)
        else:
            print("  all match; the alignment is reliable in the active site.")

    # --- main reference and labeller
    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("ERROR: --main-ref '%s' is not among the references." % anm)
    lab = make_labeler(bridges[anm], a.label, a.short)
    if len(names) > 1 or a.label != "ref" or a.short:
        print("\nlabels according to reference '%s', format '%s'%s"
              % (anm, a.label, ", one-letter" if a.short else ""))

    # --- enrich the tables
    occ_out = None
    for t in a.table:
        d = enrich_table(t, bridges, names, a.out, lab)
        if occ_out is None and d and "occupancy" in os.path.basename(t).lower():
            occ_out = d

    # --- time series headers
    ts_out = None
    for t in a.time_series:
        d = rewrite_timeseries(t, lab, a.out)
        if ts_out is None:
            ts_out = t

    # --- figure
    if a.figure:
        if not ts_out:
            print("figure skipped: --time-series was not given")
        elif not a.table:
            print("figure skipped: occupancy table (--table) was not given")
        else:
            src = None
            for t in a.table:
                if "occupancy" in os.path.basename(t).lower():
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
        rows = accept_legacy(list(csv.DictReader(fh)))
    if not rows:
        print("skipped (empty): %s" % path)
        return
    cols = list(rows[0].keys())
    has_no = "residue_no" in cols
    miss = 0
    for r in rows:
        if has_no and str(r.get("residue_no", "")).strip():
            try:
                num = int(float(r["residue_no"]))
            except ValueError:
                num = None
        else:
            mt = re.match(r"^([A-Za-z]{2,4})(\d+)$", str(r.get("residue", "")).strip())
            num = int(mt.group(2)) if mt else None
        aa = str(r.get("residue_name") or (r.get("residue") or "")[:3]).strip().upper()
        if lab is not None:
            r["residue_ref"] = lab(num, aa) if num is not None else r.get("residue", "")
        for nm in names:
            g = bridges[nm].get(num) if num is not None else None
            if g:
                r["%s_no" % nm] = g[0]
                r["%s_residue" % nm] = "%s%s" % (g[1], g[0])
            else:
                r["%s_no" % nm] = ""
                r["%s_residue" % nm] = ""
                miss += 1
        if aa and num is not None and aa not in AA3:
            pass
    newcols = cols[:]
    if lab is not None:
        newcols += ["residue_ref"]
    for nm in names:
        newcols += ["%s_no" % nm, "%s_residue" % nm]
    base = os.path.splitext(os.path.basename(path))[0]
    dst = "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=newcols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("written: %s  (%d rows%s)"
          % (dst, len(rows), ", %d unmatched cells" % miss if miss else ""))
    return dst


if __name__ == "__main__":
    main()
