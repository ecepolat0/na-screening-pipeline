#!/usr/bin/env python3
"""
na_consensus_filter.py -- Influenza NA aktif bolgesi konsensus etkilesim filtresi

PLIP'in ---xml ciktilarini okur, her ligand icin kanonik (N2 numaralandirmasi)
bir etkilesim parmak izi cikarir, referans inhibitorlerden turetilen konsensus
kriterine gore skorlar ve filtreler.

Iki alt komut:
  consensus  Referans kompleks XML'lerinden konsensus tablosunu yeniden turet
             (kriteri korukorune kabul etme -- kendi referanslarinla dogrula)
  filter     Top-500 docking XML'lerini parmak izine cevir, skorla, filtrele

Ornek:
  python na_consensus_filter.py consensus refs/*.xml
  python na_consensus_filter.py filter plip_out/*.xml -o top500_fp.csv --limit 5
  python na_consensus_filter.py filter plip_out/*.xml -o top500_fp.csv \
         --scheme auto --min-triad 2 --strict
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

# ---------------------------------------------------------------------------
# 1. KANONIK REZIDU HARITASI
# ---------------------------------------------------------------------------
# Butun mantik N2 numaralandirmasindaki kanonik etiketler uzerinden yurur.
# Her sema, kanonik etiketi (resnr, beklenen_restype) ciftine baglar.
#
# UYARI: N1 tablosundaki bazi satirlar 6G01 PLIP ciktisindan DOGRUDAN gozlendi
# (118,119,152,179,277,278,293,368,402 + Ca kabugu 294/298/324/342/344).
# Digerleri (D151, R156, I222, R224, E227, N294) bolgesel offsetten cikarildi
# ve DOGRULANMADI. --strict ile calistir: RESTYPE uyusmazsa hata verir.

SCHEMES: dict[str, dict[str, tuple[int, str]]] = {
    # 3TI3 / 3TI4 / 3TI5 / 3TI6 ve turevleri
    "N2": {
        "R118": (118, "ARG"), "E119": (119, "GLU"), "D151": (151, "ASP"),
        "R152": (152, "ARG"), "R156": (156, "ARG"), "W178": (178, "TRP"),
        "S179": (179, "SER"), "I222": (222, "ILE"), "R224": (224, "ARG"),
        "E227": (227, "GLU"), "S246": (246, "SER"), "E276": (276, "GLU"),
        "E277": (277, "GLU"), "R292": (292, "ARG"), "N294": (294, "ASN"),
        "R371": (371, "ARG"), "Y406": (406, "TYR"),
        "H274": (274, "HIS"),  # H274Y mutantta TYR olur -- ozel kural asagida
    },
    # 6G01 / 5NWE (N1 sequential)
    "N1": {
        "R118": (118, "ARG"), "E119": (119, "GLU"), "D151": (151, "ASP"),
        "R152": (152, "ARG"), "R156": (157, "ARG"), "W178": (179, "TRP"),
        "S179": (180, "SER"), "I222": (223, "ILE"), "R224": (225, "ARG"),
        "E227": (228, "GLU"), "S246": (247, "SER"), "E276": (277, "GLU"),
        "E277": (278, "GLU"), "R292": (293, "ARG"), "N294": (295, "ASN"),
        "R371": (368, "ARG"), "Y406": (402, "TYR"),
        "H274": (275, "HIS"),
    },
}

# H274Y mutant yapilarda 274/275 pozisyonu TYR'dir; RESTYPE kontrolu buna izin verir.
RESTYPE_ALIASES = {"H274": {"HIS", "TYR"}}

# Ca2+ koordinasyon kabugu -- sema otomatik tespiti ve checksum icin.
# Kimyasal olarak sabit, ligandan bagimsiz, her NA yapisinda var.
CA_SHELL = {
    "N2": {(293, "ASP"), (297, "GLY"), (324, "ASP"), (345, "GLY"), (347, "ASN")},
    "N1": {(294, "ASP"), (298, "GLY"), (324, "ASP"), (342, "GLY"), (344, "ASN")},
}

# ---------------------------------------------------------------------------
# 2. KONSENSUS KRITERI
# ---------------------------------------------------------------------------
# Kaynak: 5 referans kompleksin PLIP analizi (3TI3/LNV, 3TI4/LVO, 3TI5/ZMR,
# 3TI6/G39, 6G01/EEW) + literatur (8 katalitik + 11 framework korunmus rezidu;
# S1-S5 alt bolge tanimi).

# Kabul edilen etkilesim kodlari
HB, SB, HC, WB, PC, PS, XB = "HB", "SB", "HC", "WB", "PC", "PS", "XB"
POLAR = {HB, SB, PC}          # dogrudan polar temas
POLAR_W = {HB, SB, PC, WB}    # su araciliyi da sayarsak

TIERS = {
    # Tier 0 -- arginin triadi. 5/5 referansta var. Karboksilat/anyonik ankor.
    "triad": {
        "labels": ["R118", "R292", "R371"],
        "accept": POLAR,
        "weight": 3.0,
    },
    # Tier 1 -- asidik/polar ankor kumesi. E119 ve R152 5/5, D151 3/5.
    "polar_anchor": {
        "labels": ["E119", "D151", "R152"],
        "accept": POLAR,
        "weight": 2.0,
    },
    # Tier 2 -- S3 hidrofobik cep (N-asetil bolgesi). W178 5/5 temas.
    "hydrophobic": {
        "labels": ["W178", "I222", "R224"],
        "accept": {HC, PS},
        "weight": 1.0,
    },
    # Tier 3 -- gliserol / periferi. Bonus, zorunlu degil.
    "peripheral": {
        "labels": ["E227", "E276", "E277", "Y406", "N294", "S246", "R156"],
        "accept": POLAR_W,
        "weight": 1.0,
    },
}

# NA aktif bolgesi alt bolgeleri (S1-S5), kapsama vektoru icin
SUBSITES = {
    "S1": ["R118", "R292", "R371"],          # karboksilat
    "S2": ["E119", "D151", "E227"],          # amino / guanidino
    "S3": ["R152", "W178", "I222"],          # N-asetil
    "S4": ["I222", "R224", "S246"],          # hidrofobik cep
    "S5": ["E276", "E277", "N294", "Y406"],  # gliserol yan zinciri
}

# Ligand olmayan / ilgisiz heteroatom gruplari
DEFAULT_EXCLUDE = {
    "CA", "MG", "ZN", "MN", "NA", "K", "CL", "BR", "IOD", "HOH",
    "NAG", "MAN", "BMA", "FUC", "GAL", "NDG",
    "SO4", "PO4", "GOL", "EDO", "ACT", "DMS", "PEG", "TRS", "MES", "EPE",
}


# ---------------------------------------------------------------------------
# 3. XML AYRISTIRMA
# ---------------------------------------------------------------------------

# PLIP XML bolum adi -> (tekil eleman adi, etkilesim kodu)
SECTIONS = [
    ("hydrophobic_interactions", HC),
    ("hydrogen_bonds",           HB),
    ("water_bridges",            WB),
    ("salt_bridges",             SB),
    ("pi_stacks",                PS),
    ("pi_cation_interactions",   PC),
    ("halogen_bonds",            XB),
]


class SchemeError(Exception):
    pass


def _contacts(bindingsite) -> list[tuple[int, str, str, dict]]:
    """(resnr, restype, kod, ham_alanlar) listesi dondurur."""
    out = []
    interactions = bindingsite.find("interactions")
    if interactions is None:
        return out
    for sec_name, code in SECTIONS:
        sec = interactions.find(sec_name)
        if sec is None:
            continue
        for c in sec:
            resnr = c.findtext("resnr")
            restype = c.findtext("restype")
            if resnr is None or restype is None:
                continue
            fields = {ch.tag: (ch.text or "").strip() for ch in c if len(ch) == 0}
            out.append((int(resnr), restype.strip().upper(), code, fields))
    return out


def _metal_shell(root) -> set[tuple[int, str]]:
    """Ca2+ koordinasyon kabugunu topla (sema tespiti icin)."""
    shell = set()
    for bs in root.findall("bindingsite"):
        ident = bs.find("identifiers")
        if ident is None or (ident.findtext("hetid") or "").strip().upper() != "CA":
            continue
        inter = bs.find("interactions")
        if inter is None:
            continue
        mc = inter.find("metal_complexes")
        if mc is None:
            continue
        for c in mc:
            try:
                shell.add((int(c.findtext("resnr")), c.findtext("restype").strip().upper()))
            except (TypeError, ValueError, AttributeError):
                continue
    return shell


def detect_scheme(root) -> str | None:
    """Ca2+ kabugu imzasindan numaralandirma semasini tespit et."""
    shell = _metal_shell(root)
    if not shell:
        return None
    best, best_hit = None, 0
    for name, ref in CA_SHELL.items():
        hit = len(shell & ref)
        if hit > best_hit:
            best, best_hit = name, hit
    # 5 rezidulu kabuktan en az 4'u eslesmeli
    return best if best_hit >= 4 else None


def pick_ligand(root, hetid: str | None, exclude: set[str]):
    """Hedef ligandin bindingsite elemanini sec."""
    cands = []
    for bs in root.findall("bindingsite"):
        ident = bs.find("identifiers")
        if ident is None:
            continue
        hid = (ident.findtext("hetid") or "").strip().upper()
        ltype = (ident.findtext("ligtype") or "").strip().upper()
        if hetid:
            if hid == hetid.upper():
                cands.append((bs, hid))
            continue
        if ltype == "ION" or hid in exclude:
            continue
        cands.append((bs, hid))
    if not cands:
        return None, None
    if len(cands) > 1:
        # En cok agir atomu olani sec (docked ligand genelde en buyuk)
        cands.sort(
            key=lambda t: int(t[0].find("lig_properties").findtext("num_heavy_atoms") or 0),
            reverse=True,
        )
    return cands[0]


def fingerprint(bindingsite, scheme: str, strict: bool, path: str):
    """Kanonik etiket -> {etkilesim kodlari} sozlugu."""
    table = SCHEMES[scheme]
    rev = {}          # resnr -> (label, beklenen_restype)
    for label, (num, rtype) in table.items():
        rev.setdefault(num, (label, rtype))

    fp: dict[str, set[str]] = defaultdict(set)
    counts = Counter()
    warnings = []

    for resnr, restype, code, _fields in _contacts(bindingsite):
        counts[code] += 1
        if resnr not in rev:
            continue
        label, expected = rev[resnr]
        allowed = RESTYPE_ALIASES.get(label, {expected})
        if restype not in allowed:
            msg = (
                f"{os.path.basename(path)}: sema={scheme} etiket={label} "
                f"resnr={resnr} beklenen={'/'.join(sorted(allowed))} bulunan={restype}"
            )
            if strict:
                raise SchemeError(msg)
            warnings.append(msg)
            continue
        fp[label].add(code)
    return fp, counts, warnings


# ---------------------------------------------------------------------------
# 4. SKORLAMA
# ---------------------------------------------------------------------------

def score(fp: dict[str, set[str]], use_water: bool):
    """Tier isabetleri, agirlikli skor ve alt bolge kapsamini hesapla."""
    res = {}
    total = 0.0
    for tname, spec in TIERS.items():
        accept = set(spec["accept"])
        if not use_water:
            accept.discard(WB)
        hits = [lab for lab in spec["labels"] if fp.get(lab, set()) & accept]
        res[tname] = hits
        total += spec["weight"] * len(hits)

    coverage = {}
    any_accept = POLAR_W if use_water else POLAR
    for sname, labels in SUBSITES.items():
        coverage[sname] = int(any(fp.get(lab, set()) & (any_accept | {HC, PS}) for lab in labels))
    return res, total, coverage


def verdict(tiers, args):
    """Sert filtre: gecti mi?"""
    reasons = []
    if len(tiers["triad"]) < args.min_triad:
        reasons.append(f"triad<{args.min_triad}")
    if len(tiers["polar_anchor"]) < args.min_polar:
        reasons.append(f"polar<{args.min_polar}")
    if args.min_hydrophobic and len(tiers["hydrophobic"]) < args.min_hydrophobic:
        reasons.append(f"hydrophobic<{args.min_hydrophobic}")
    return (not reasons), ";".join(reasons)


# ---------------------------------------------------------------------------
# 5. ALT KOMUTLAR
# ---------------------------------------------------------------------------

ALL_LABELS = list(SCHEMES["N2"].keys())


def load_one(path, args):
    root = ET.parse(path).getroot()

    scheme = args.scheme
    if scheme == "auto":
        scheme = detect_scheme(root)
        if scheme is None:
            raise SchemeError(
                f"{os.path.basename(path)}: Ca2+ kabugundan sema tespit edilemedi. "
                f"--scheme N2 veya --scheme N1 ile acikca belirt."
            )

    bs, hetid = pick_ligand(root, args.hetid, DEFAULT_EXCLUDE)
    if bs is None:
        return None

    fp, counts, warns = fingerprint(bs, scheme, args.strict, path)
    lp = bs.find("lig_properties")

    def num(tag, cast=float):
        try:
            return cast(lp.findtext(tag))
        except (TypeError, ValueError, AttributeError):
            return None

    return {
        "path": path,
        "ligand_id": os.path.basename(path).replace("_complex_report.xml", "").replace(".xml", ""),
        "hetid": hetid,
        "scheme": scheme,
        "fp": fp,
        "counts": counts,
        "warnings": warns,
        "smiles": (bs.find("identifiers").findtext("smiles") or "").strip(),
        "heavy_atoms": num("num_heavy_atoms", int),
        "molweight": num("molweight"),
        "unpaired_hbd": num("num_unpaired_hbd", int),
        "unpaired_hba": num("num_unpaired_hba", int),
    }


def cmd_consensus(args):
    """Referans komplekslerden konsensus frekans tablosunu turet."""
    rows = []
    for path in args.files:
        rec = load_one(path, args)
        if rec is None:
            print(f"[atlandi] {path}: hedef ligand bulunamadi", file=sys.stderr)
            continue
        rows.append(rec)

    if not rows:
        sys.exit("Hicbir referans okunamadi.")

    n = len(rows)
    freq = Counter()
    typemap = defaultdict(set)
    for r in rows:
        for lab, codes in r["fp"].items():
            freq[lab] += 1
            typemap[lab] |= codes

    print(f"\nReferans sayisi: {n}")
    print(f"{'ETIKET':<8}{'FREK':>6}  {'ORAN':>6}  TIPLER")
    print("-" * 46)
    for lab in ALL_LABELS:
        f = freq.get(lab, 0)
        if f == 0:
            continue
        mark = " *" if f == n else ""
        print(f"{lab:<8}{f:>6}  {f/n:>6.2f}  {','.join(sorted(typemap[lab]))}{mark}")
    print("\n* = tum referanslarda mevcut (konsensus cekirdegi)")
    print("\nLigand basi ozet:")
    for r in rows:
        labs = ",".join(sorted(r["fp"], key=lambda l: ALL_LABELS.index(l)))
        print(f"  {r['ligand_id']:<28} [{r['scheme']}] {r['hetid']:<5} {labs}")


def cmd_filter(args):
    files = []
    for pat in args.files:
        files.extend(sorted(glob.glob(pat)) if any(c in pat for c in "*?[") else [pat])
    if args.limit:
        files = files[: args.limit]
    if not files:
        sys.exit("Girdi dosyasi bulunamadi.")

    header = (
        ["ligand_id", "hetid", "scheme", "pass", "fail_reason", "score"]
        + [f"n_{k}" for k in ("triad", "polar_anchor", "hydrophobic", "peripheral")]
        + [f"S{i}" for i in range(1, 6)]
        + [f"bit_{lab}" for lab in ALL_LABELS]
        + ["n_hb", "n_sb", "n_hc", "n_wb", "n_pc",
           "heavy_atoms", "molweight", "unpaired_hbd", "unpaired_hba",
           "polar_efficiency", "smiles", "path"]
    )

    out_rows, n_pass, n_skip, all_warns = [], 0, 0, []

    for path in files:
        try:
            rec = load_one(path, args)
        except (ET.ParseError, SchemeError) as e:
            print(f"[HATA] {e}", file=sys.stderr)
            n_skip += 1
            continue
        if rec is None:
            print(f"[atlandi] {path}: hedef ligand bulunamadi", file=sys.stderr)
            n_skip += 1
            continue

        all_warns.extend(rec["warnings"])
        fp = rec["fp"]
        tiers, sc, cov = score(fp, args.water_bridges)
        ok, reason = verdict(tiers, args)
        n_pass += ok

        pe = round(sc / rec["heavy_atoms"], 4) if rec["heavy_atoms"] else ""

        row = (
            [rec["ligand_id"], rec["hetid"], rec["scheme"], int(ok), reason, round(sc, 2)]
            + [len(tiers[k]) for k in ("triad", "polar_anchor", "hydrophobic", "peripheral")]
            + [cov[f"S{i}"] for i in range(1, 6)]
            + ["|".join(sorted(fp[lab])) if lab in fp else "" for lab in ALL_LABELS]
            + [rec["counts"][c] for c in (HB, SB, HC, WB, PC)]
            + [rec["heavy_atoms"], round(rec["molweight"], 2) if rec["molweight"] else "",
               rec["unpaired_hbd"], rec["unpaired_hba"], pe,
               rec["smiles"], rec["path"]]
        )
        out_rows.append((ok, sc, row))

    out_rows.sort(key=lambda t: (-t[0], -t[1]))

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for _, _, row in out_rows:
            w.writerow(row)

    if args.passed_only:
        base, ext = os.path.splitext(args.output)
        with open(base + "_PASS" + ext, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            for ok, _, row in out_rows:
                if ok:
                    w.writerow(row)

    print(f"\nIslenen: {len(out_rows)}   Atlanan: {n_skip}")
    print(f"Filtreyi gecen: {n_pass}  ({n_pass/max(len(out_rows),1)*100:.1f}%)")
    print(f"Su koprusu sayiliyor mu: {'EVET' if args.water_bridges else 'HAYIR'}")
    print(f"Cikti: {args.output}")
    if all_warns:
        print(f"\n[!] {len(all_warns)} RESTYPE uyusmazligi (ilk 10):", file=sys.stderr)
        for m in all_warns[:10]:
            print("   ", m, file=sys.stderr)
        print("    --strict ile calistirip haritayi duzelt.", file=sys.stderr)


# ---------------------------------------------------------------------------

def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp):
        sp.add_argument("files", nargs="+", help="PLIP XML dosyalari (glob desteklenir)")
        sp.add_argument("--scheme", default="auto", choices=["auto", "N2", "N1"],
                        help="Numaralandirma semasi (varsayilan: Ca2+ kabugundan otomatik)")
        sp.add_argument("--hetid", default=None,
                        help="Hedef ligand hetid'i (or. LIG). Verilmezse en buyuk non-ion ligand.")
        sp.add_argument("--strict", action="store_true",
                        help="RESTYPE uyusmazliginda uyarmak yerine hata ver")

    sc = sub.add_parser("consensus", help="Referanslardan konsensus tablosu turet")
    common(sc)
    sc.set_defaults(func=cmd_consensus)

    sf = sub.add_parser("filter", help="Top-500'u parmak izine cevir ve filtrele")
    common(sf)
    sf.add_argument("-o", "--output", default="na_fingerprints.csv")
    sf.add_argument("--limit", type=int, default=None, help="Ilk N dosya (pilot icin)")
    sf.add_argument("--min-triad", type=int, default=2,
                    help="Arginin triadindan minimum isabet (varsayilan 2/3)")
    sf.add_argument("--min-polar", type=int, default=1,
                    help="E119/D151/R152'den minimum isabet (varsayilan 1)")
    sf.add_argument("--min-hydrophobic", type=int, default=0,
                    help="W178/I222/R224'ten minimum isabet (varsayilan 0 = kapali)")
    sf.add_argument("--water-bridges", action="store_true",
                    help="Su koprulerini de say (SADECE ayni su konfigurasyonu icinde anlamli)")
    sf.add_argument("--passed-only", action="store_true",
                    help="Ayrica sadece gecenleri iceren *_PASS.csv yaz")
    sf.set_defaults(func=cmd_filter)
    return p


if __name__ == "__main__":
    args = build_parser().parse_args()
    args.func(args)
