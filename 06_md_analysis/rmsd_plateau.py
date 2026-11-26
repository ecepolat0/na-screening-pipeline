#!/usr/bin/env python3
"""
Reads an RMSD .xvg file, derives block statistics and draws a plot.

Usage:
    python3 rmsd_plateau.py rmsd_lig.xvg
    python3 rmsd_plateau.py rmsd_lig.xvg --block 5 --label "compound_4 / H274Y"
"""

import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_xvg(path):
    """Skips comment (#) and grace (@) lines, returns a (time, value) array."""
    t, y = [], []
    subtitle = ""
    for line in open(path):
        if line.startswith("@") and "subtitle" in line:
            subtitle = line.split('"')[1] if '"' in line else ""
            continue
        if line.startswith(("#", "@", "&")):
            continue
        parts = line.split()
        if len(parts) >= 2:
            t.append(float(parts[0]))
            y.append(float(parts[1]))
    return np.array(t), np.array(y), subtitle


def block_statistics(t_ns, y, blok_ns):
    """Computes the mean/sd in windows of block_ns length."""
    rows = []
    edges = np.arange(0, t_ns.max() + blok_ns, blok_ns)
    for a, b in zip(edges[:-1], edges[1:]):
        m = (t_ns >= a) & (t_ns < b)
        if m.sum() == 0:
            continue
        rows.append((a, b, y[m].mean(), y[m].std(), m.sum()))
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("xvg", help="gmx rms output file")
    p.add_argument("--block", type=float, default=10.0, help="block length (ns)")
    p.add_argument("--label", default=None, help="plot title")
    p.add_argument("--out", default=None, help="png filename")
    a = p.parse_args()

    t, y, subtitle = read_xvg(a.xvg)
    if len(t) == 0:
        sys.exit("Could not read any data: " + a.xvg)

    t_ns = t / 1000.0  # gmx writes ps
    title = a.label or (subtitle or a.xvg)
    png = a.out or a.xvg.rsplit(".", 1)[0] + ".png"

    # --- console summary ---
    print("\nFile       : %s" % a.xvg)
    print("Alt title : %s" % subtitle)
    print("Frames     : %d   Length: %.1f ns" % (len(t), t_ns.max()))
    print("Overall    : mean %.3f  sd %.3f  min %.3f  max %.3f nm\n"
          % (y.mean(), y.std(), y.min(), y.max()))

    print("  range (ns)      mean      sd    frames")
    print("  " + "-" * 38)
    blocks = block_statistics(t_ns, y, a.block)
    for i, (b0, b1, mean, sd, n) in enumerate(blocks):
        # flag a clear shift relative to the previous block
        mark = ""
        if i > 0:
            previous = blocks[i - 1][2]
            if abs(mean - previous) > max(0.05, 2 * blocks[i - 1][3]):
                mark = "  <-- shift"
        print("  %5.0f-%5.0f    %6.3f  %6.3f   %5d%s" % (b0, b1, mean, sd, n, mark))
    print()

    # --- plot ---
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(t_ns, y, lw=0.6, color="#888888", label="per-frame RMSD")

    # running mean (roughly a 1 ns window)
    w = max(1, int(len(t) / t_ns.max())) if t_ns.max() > 0 else 1
    if w > 1:
        smooth = np.convolve(y, np.ones(w) / w, mode="valid")
        ax.plot(t_ns[w - 1:], smooth, lw=1.6, color="#1f4e79", label="running mean (~1 ns)")

    # block means
    for b0, b1, mean, sd, _ in blocks:
        ax.hlines(mean, b0, b1, color="#c0392b", lw=2.0, zorder=5)
    ax.hlines([], [], [], color="#c0392b", lw=2.0, label="block mean (%g ns)" % a.block)

    ax.set_xlabel("Time (ns)")
    ax.set_ylabel("RMSD (nm)")
    ax.set_title(title)
    ax.set_xlim(0, t_ns.max())
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25, ls=":")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(png, dpi=300)
    print("Plot written: %s\n" % png)


if __name__ == "__main__":
    main()
