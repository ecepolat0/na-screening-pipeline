#!/usr/bin/env python3
"""
gmx_MMPBSA FINAL.csv dosyasından son X ns'lik bölümün enerjilerini hesaplar.

Kullanım örnekleri:
  # Simülasyon 100 ns, analiz edilen frame'ler tüm simülasyonu kapsıyor:
  python last_ns_energy.py FINAL.csv --total-ns 100 --last-ns 20

  # Frame'ler arası süre biliniyorsa (ör. 40 ps):
  python last_ns_energy.py FINAL.csv --dt-ps 40 --last-ns 20

  # Doğrudan son N frame:
  python last_ns_energy.py FINAL.csv --last-frames 500

Çıktı: ekrana tablo + <prefix>_summary.csv (+ isteğe bağlı grafik)
"""
import argparse
import sys
import numpy as np
import pandas as pd

KT_298 = 0.0019872041  # kcal/(mol*K)


def read_sections(path):
    """CSV'deki Complex / Receptor / Ligand / Delta bölümlerini DataFrame olarak okur."""
    sections, name, header, rows = {}, None, None, []

    def flush():
        if name and header and rows:
            df = pd.DataFrame(rows, columns=header).apply(pd.to_numeric, errors="coerce")
            sections[name] = df.dropna(how="all")

    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.endswith("Energy Terms"):
                flush()
                name = line.replace("Energy Terms", "").strip()
                header, rows = None, []
            elif line.startswith("Frame #"):
                header = [c.strip() for c in line.split(",")]
            elif header and line[0].isdigit() or (header and line[0] == "-"):
                parts = line.split(",")
                if len(parts) == len(header):
                    rows.append(parts)
            else:
                # başka bir yöntem bloğu (ör. "POISSON BOLTZMANN:") başlarsa
                flush()
                name, header, rows = None, None, []
    flush()
    if not sections:
        sys.exit("CSV içinde 'Energy Terms' bölümü bulunamadı.")
    return sections


def block_sem(x, n_blocks):
    x = np.asarray(x)
    size = len(x) // n_blocks
    if size < 2:
        return np.nan
    means = x[: size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return means.std(ddof=1) / np.sqrt(n_blocks)


def interaction_entropy(e_int, temp):
    """-TΔS = kT ln < exp(β ΔE_int) >  (Duan et al. 2016)."""
    kt = KT_298 * temp
    de = e_int - e_int.mean()
    a = de / kt
    amax = a.max()  # sayısal taşmayı önlemek için log-sum-exp
    return kt * (amax + np.log(np.mean(np.exp(a - amax)))), e_int.std()


def c2_entropy(e_int, temp):
    """C2 yaklaşımı: -TΔS = σ² / (2kT)."""
    kt = KT_298 * temp
    return e_int.var() / (2 * kt)


def main():
    p = argparse.ArgumentParser(description="gmx_MMPBSA CSV -> son X ns enerji ortalamaları")
    p.add_argument("csv")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--total-ns", type=float, help="Frame'lerin kapsadığı toplam simülasyon süresi (ns)")
    g.add_argument("--dt-ps", type=float, help="Ardışık iki frame arası süre (ps)")
    g.add_argument("--last-frames", type=int, help="Doğrudan son N frame'i kullan")
    p.add_argument("--last-ns", type=float, default=20.0, help="Son kaç ns (varsayılan 20)")
    p.add_argument("--temp", type=float, default=298.15, help="Sıcaklık K (varsayılan 298.15)")
    p.add_argument("--blocks", type=int, default=5, help="Block SEM için blok sayısı (varsayılan 5)")
    p.add_argument("--out", default="last_ns", help="Çıktı dosyası öneki")
    p.add_argument("--plot", action="store_true", help="ΔTOTAL zaman grafiği çiz (matplotlib gerekir)")
    a = p.parse_args()

    sec = read_sections(a.csv)
    n = len(next(iter(sec.values())))

    if a.last_frames:
        n_last = a.last_frames
        dt_ns = None
    else:
        dt_ns = a.dt_ps / 1000 if a.dt_ps else a.total_ns / n
        n_last = int(round(a.last_ns / dt_ns))
    n_last = min(max(n_last, 2), n)
    start = n - n_last

    print(f"Toplam frame: {n}")
    if dt_ns:
        print(f"Frame aralığı: {dt_ns*1000:.2f} ps  ->  son {a.last_ns:g} ns = {n_last} frame")
    print(f"Kullanılan frame'ler: {start + 1} - {n}  ({n_last} frame)\n")

    rows = []
    for name, df in sec.items():
        d = df.iloc[start:].drop(columns=["Frame #"])
        print(f"=== {name} (son {n_last} frame) ===")
        print(f"{'Term':<10}{'Average':>12}{'SD':>10}{'SEM':>10}{'BlockSEM':>10}")
        for col in d.columns:
            x = d[col].values
            avg, sd = x.mean(), x.std(ddof=0)
            sem, bsem = sd / np.sqrt(len(x)), block_sem(x, a.blocks)
            label = ("Δ" if name == "Delta" else "") + col
            print(f"{label:<10}{avg:>12.2f}{sd:>10.2f}{sem:>10.2f}{bsem:>10.2f}")
            rows.append(dict(Section=name, Term=col, Average=avg, SD=sd, SEM=sem, BlockSEM=bsem,
                             Frames=n_last))
        print()

    if "Delta" in sec:
        dl = sec["Delta"].iloc[start:]
        dtot = dl["TOTAL"].values
        dH, dH_sem = dtot.mean(), block_sem(dtot, a.blocks)
        # Gaz fazı etkileşim enerjisi (ΔVDW + ΔEEL = ΔGGAS; bağlı terimler sıfır)
        e_int = (dl["VDWAALS"] + dl["EEL"]).values
        ie, sigma = interaction_entropy(e_int, a.temp)
        c2 = c2_entropy(e_int, a.temp)

        print("=== Bağlanma serbest enerjisi (son bölüm) ===")
        print(f"ΔH (ΔTOTAL)            : {dH:8.2f} ± {dH_sem:.2f} (block SEM) kcal/mol")
        print(f"σ(ΔE_int)              : {sigma:8.2f} kcal/mol")
        print(f"-TΔS (Interaction Ent.): {ie:8.2f}")
        print(f"-TΔS (C2)              : {c2:8.2f}")
        print(f"ΔG (ΔH + IE)           : {dH + ie:8.2f}")
        print(f"ΔG (ΔH + C2)           : {dH + c2:8.2f}")
        if sigma > 3.6:
            print("\nUYARI: σ(ΔE_int) > 3.6 kcal/mol -> IE/C2 entropi değerleri güvenilir değil.\n"
                  "       Çoğu çalışmada bu durumda sadece ΔTOTAL (ΔH) raporlanır.")
        for t, v in [("ΔH", dH), ("-TΔS_IE", ie), ("-TΔS_C2", c2),
                     ("ΔG_IE", dH + ie), ("ΔG_C2", dH + c2), ("sigma_Eint", sigma)]:
            rows.append(dict(Section="Binding", Term=t, Average=v, Frames=n_last))

        if a.plot:
            import matplotlib.pyplot as plt
            full = sec["Delta"]["TOTAL"].values
            x = np.arange(n) * dt_ns if dt_ns else np.arange(1, n + 1)
            fig, ax = plt.subplots(figsize=(8, 4))
            ax.plot(x, full, lw=0.6, color="0.6", label="ΔTOTAL")
            ax.plot(x[start:], full[start:], lw=0.6, color="C0", label=f"son bölüm")
            ax.axhline(dH, color="C3", ls="--", label=f"ort. = {dH:.2f}")
            ax.set_xlabel("Zaman (ns)" if dt_ns else "Frame")
            ax.set_ylabel("ΔTOTAL (kcal/mol)")
            ax.legend()
            fig.tight_layout()
            fig.savefig(f"{a.out}_dTOTAL.png", dpi=200)
            print(f"\nGrafik: {a.out}_dTOTAL.png")

    pd.DataFrame(rows).to_csv(f"{a.out}_summary.csv", index=False, float_format="%.4f")
    print(f"Özet: {a.out}_summary.csv")

    # ---- Kompakt tablo: sadece bağlanma terimleri, "ortalama ± SD" ----
    if "Delta" in sec:
        dl = sec["Delta"].iloc[start:]
        terms = [("VDWAALS", "ΔE_vdW"), ("EEL", "ΔE_ele"), ("EGB", "ΔG_GB"),
                 ("ESURF", "ΔG_SA"), ("GGAS", "ΔG_gas"), ("GSOLV", "ΔG_solv"),
                 ("TOTAL", "ΔG_bind (ΔH)")]
        comp = [dict(Term=lab, Average=round(dl[c].mean(), 2), SD=round(dl[c].std(ddof=0), 2),
                     **{"Mean ± SD": f"{dl[c].mean():.2f} ± {dl[c].std(ddof=0):.2f}"})
                for c, lab in terms]
        comp_df = pd.DataFrame(comp)
        comp_df.to_csv(f"{a.out}_compact.csv", index=False, encoding="utf-8-sig")
        print(f"\n=== Kompakt tablo (kcal/mol, son {n_last} frame) ===")
        print(comp_df[["Term", "Mean ± SD"]].to_string(index=False))
        print(f"Kompakt tablo: {a.out}_compact.csv")


if __name__ == "__main__":
    main()
