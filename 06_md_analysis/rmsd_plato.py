#!/usr/bin/env python3
"""
RMSD .xvg dosyasini okur, blok istatistigi cikarir, grafik ciker.

Kullanim:
    python3 rmsd_plato.py rmsd_lig.xvg
    python3 rmsd_plato.py rmsd_lig.xvg --blok 5 --etiket "line_1436_var4 / H274Y"
"""

import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def xvg_oku(yol):
    """Yorum (#) ve grace (@) satirlarini atlayip (zaman, deger) dizisi dondurur."""
    t, y = [], []
    altbaslik = ""
    for satir in open(yol):
        if satir.startswith("@") and "subtitle" in satir:
            altbaslik = satir.split('"')[1] if '"' in satir else ""
            continue
        if satir.startswith(("#", "@", "&")):
            continue
        parca = satir.split()
        if len(parca) >= 2:
            t.append(float(parca[0]))
            y.append(float(parca[1]))
    return np.array(t), np.array(y), altbaslik


def blok_istatistik(t_ns, y, blok_ns):
    """blok_ns uzunlugunda pencerelerde ortalama/sd hesaplar."""
    satirlar = []
    kenar = np.arange(0, t_ns.max() + blok_ns, blok_ns)
    for a, b in zip(kenar[:-1], kenar[1:]):
        m = (t_ns >= a) & (t_ns < b)
        if m.sum() == 0:
            continue
        satirlar.append((a, b, y[m].mean(), y[m].std(), m.sum()))
    return satirlar


def main():
    p = argparse.ArgumentParser()
    p.add_argument("xvg", help="gmx rms cikti dosyasi")
    p.add_argument("--blok", type=float, default=10.0, help="blok uzunlugu (ns)")
    p.add_argument("--etiket", default=None, help="grafik basligi")
    p.add_argument("--cikti", default=None, help="png dosya adi")
    a = p.parse_args()

    t, y, altbaslik = xvg_oku(a.xvg)
    if len(t) == 0:
        sys.exit("Veri okunamadi: " + a.xvg)

    t_ns = t / 1000.0  # gmx ps yazar
    baslik = a.etiket or (altbaslik or a.xvg)
    png = a.cikti or a.xvg.rsplit(".", 1)[0] + ".png"

    # --- konsol ozeti ---
    print("\nDosya      : %s" % a.xvg)
    print("Alt baslik : %s" % altbaslik)
    print("Kare       : %d   Sure: %.1f ns" % (len(t), t_ns.max()))
    print("Genel      : ort %.3f  sd %.3f  min %.3f  max %.3f nm\n"
          % (y.mean(), y.std(), y.min(), y.max()))

    print("  aralik (ns)     ort      sd     kare")
    print("  " + "-" * 38)
    bloklar = blok_istatistik(t_ns, y, a.blok)
    for i, (b0, b1, ort, sd, n) in enumerate(bloklar):
        # onceki bloga gore belirgin kayma varsa isaretle
        isaret = ""
        if i > 0:
            onceki = bloklar[i - 1][2]
            if abs(ort - onceki) > max(0.05, 2 * bloklar[i - 1][3]):
                isaret = "  <-- kayma"
        print("  %5.0f-%5.0f    %6.3f  %6.3f   %5d%s" % (b0, b1, ort, sd, n, isaret))
    print()

    # --- grafik ---
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(t_ns, y, lw=0.6, color="#888888", label="kare basina RMSD")

    # kayan ortalama (yaklasik 1 ns pencere)
    w = max(1, int(len(t) / t_ns.max())) if t_ns.max() > 0 else 1
    if w > 1:
        duz = np.convolve(y, np.ones(w) / w, mode="valid")
        ax.plot(t_ns[w - 1:], duz, lw=1.6, color="#1f4e79", label="kayan ortalama (~1 ns)")

    # blok ortalamalari
    for b0, b1, ort, sd, _ in bloklar:
        ax.hlines(ort, b0, b1, color="#c0392b", lw=2.0, zorder=5)
    ax.hlines([], [], [], color="#c0392b", lw=2.0, label="blok ortalamasi (%g ns)" % a.blok)

    ax.set_xlabel("Zaman (ns)")
    ax.set_ylabel("RMSD (nm)")
    ax.set_title(baslik)
    ax.set_xlim(0, t_ns.max())
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25, ls=":")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(png, dpi=300)
    print("Grafik kaydedildi: %s\n" % png)


if __name__ == "__main__":
    main()
