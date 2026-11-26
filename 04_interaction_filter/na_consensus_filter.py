#!/usr/bin/env python3
"""
na_consensus_filter.py -- consensus interaction filter for the influenza NA active site

Reads PLIP --xml output, extracts a canonical interaction fingerprint (in N2
numbering) for every ligand, then scores and filters it against a consensus
criterion derived from reference inhibitors.

Two subcommands:
  consensus  Re-derive the consensus table from reference complex XMLs
             (do not take the criterion on faith -- validate it against your
             own references)
  filter     Turn the screening XMLs into fingerprints, score and filter them

Example:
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
# CONFIG 1. CANONICAL RESIDUE MAP
# ---------------------------------------------------------------------------
# All of the logic runs on canonical labels in N2 numbering.
# Each scheme maps a canonical label to an (resnr, expected_restype) pair.
#
# WARNING: some rows of the N1 table were observed DIRECTLY in 6G01 PLIP output
# (118,119,152,179,277,278,293,368,402 + the Ca shell 294/298/324/342/344).
# The others (D151, R156, I222, R224, E227, N294) were derived from a regional
# offset and are NOT VERIFIED. Run with --strict: it errors on a RESTYPE mismatch.

SCHEMES: dict[str, dict[str, tuple[int, str]]] = {
    # 3TI3 / 3TI4 / 3TI5 / 3TI6 and derivatives
    "N2": {
        "R118": (118, "ARG"), "E119": (119, "GLU"), "D151": (151, "ASP"),
        "R152": (152, "ARG"), "R156": (156, "ARG"), "W178": (178, "TRP"),
        "S179": (179, "SER"), "I222": (222, "ILE"), "R224": (224, "ARG"),
        "E227": (227, "GLU"), "S246": (246, "SER"), "E276": (276, "GLU"),
        "E277": (277, "GLU"), "R292": (292, "ARG"), "N294": (294, "ASN"),
        "R371": (371, "ARG"), "Y406": (406, "TYR"),
        "H274": (274, "HIS"),  # becomes TYR in the H274Y mutant -- special rule below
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

# In H274Y mutant structures position 274/275 is TYR; the RESTYPE check allows for that.
RESTYPE_ALIASES = {"H274": {"HIS", "TYR"}}

# The Ca2+ coordination shell -- for automatic scheme detection and the checksum.
# Chemically fixed, independent of the ligand, present in every NA structure.
CA_SHELL = {
    "N2": {(293, "ASP"), (297, "GLY"), (324, "ASP"), (345, "GLY"), (347, "ASN")},
    "N1": {(294, "ASP"), (298, "GLY"), (324, "ASP"), (342, "GLY"), (344, "ASN")},
}

# ---------------------------------------------------------------------------
# CONFIG 2. CONSENSUS CRITERION
# ---------------------------------------------------------------------------
# Source: PLIP analysis of 5 reference complexes (3TI3/LNV, 3TI4/LVO, 3TI5/ZMR,
# 3TI6/G39, 6G01/EEW) + the literature (8 catalytic + 11 framework conserved
# residues; the S1-S5 subsite definition).

# Accepted interaction codes
HB, SB, HC, WB, PC, PS, XB = "HB", "SB", "HC", "WB", "PC", "PS", "XB"
POLAR = {HB, SB, PC}          # direct polar contact
POLAR_W = {HB, SB, PC, WB}    # if water-mediated contacts are counted too

TIERS = {
    # Tier 0 -- the arginine triad. Present in 5/5 references. Carboxylate/anionic anchor.
    "triad": {
        "labels": ["R118", "R292", "R371"],
        "accept": POLAR,
        "weight": 3.0,
    },
    # Tier 1 -- acidic/polar anchor cluster. E119 and R152 are 5/5, D151 is 3/5.
    "polar_anchor": {
        "labels": ["E119", "D151", "R152"],
        "accept": POLAR,
        "weight": 2.0,
    },
    # Tier 2 -- the S3 hydrophobic pocket (N-acetyl region). W178 makes contact in 5/5.
    "hydrophobic": {
        "labels": ["W178", "I222", "R224"],
        "accept": {HC, PS},
        "weight": 1.0,
    },
    # Tier 3 -- glycerol / periphery. A bonus, not required.
    "peripheral": {
        "labels": ["E227", "E276", "E277", "Y406", "N294", "S246", "R156"],
        "accept": POLAR_W,
        "weight": 1.0,
    },
}

# Subsites of the NA active site (S1-S5), for the coverage vector
SUBSITES = {
    "S1": ["R118", "R292", "R371"],          # carboxylate
    "S2": ["E119", "D151", "E227"],          # amino / guanidino
    "S3": ["R152", "W178", "I222"],          # N-acetyl
    "S4": ["I222", "R224", "S246"],          # hydrophobic pocket
    "S5": ["E276", "E277", "N294", "Y406"],  # glycerol side chain
}

# Non-ligand / irrelevant heteroatom groups
DEFAULT_EXCLUDE = {
    "CA", "MG", "ZN", "MN", "NA", "K", "CL", "BR", "IOD", "HOH",
    "NAG", "MAN", "BMA", "FUC", "GAL", "NDG",
    "SO4", "PO4", "GOL", "EDO", "ACT", "DMS", "PEG", "TRS", "MES", "EPE",
}


# ---------------------------------------------------------------------------
# 3. XML PARSING
# ---------------------------------------------------------------------------

# PLIP XML section name -> (singular element name, interaction code)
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
    """Returns a list of (resnr, restype, code, raw_fields)."""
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
    """Collect the Ca2+ coordination shell (for scheme detection)."""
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
    """Detect the numbering scheme from the Ca2+ shell signature."""
    shell = _metal_shell(root)
    if not shell:
        return None
    best, best_hit = None, 0
    for name, ref in CA_SHELL.items():
        hit = len(shell & ref)
        if hit > best_hit:
            best, best_hit = name, hit
    # at least 4 of the 5 shell residues must match
    return best if best_hit >= 4 else None


def pick_ligand(root, hetid: str | None, exclude: set[str]):
    """Select the bindingsite element of the target ligand."""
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
        # pick the one with the most heavy atoms (the docked ligand is usually the largest)
        cands.sort(
            key=lambda t: int(t[0].find("lig_properties").findtext("num_heavy_atoms") or 0),
            reverse=True,
        )
    return cands[0]


def fingerprint(bindingsite, scheme: str, strict: bool, path: str):
    """Canonical label -> {interaction codes} dictionary."""
    table = SCHEMES[scheme]
    rev = {}          # resnr -> (label, expected_restype)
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
                f"{os.path.basename(path)}: scheme={scheme} label={label} "
                f"resnr={resnr} expected={'/'.join(sorted(allowed))} found={restype}"
            )
            if strict:
                raise SchemeError(msg)
            warnings.append(msg)
            continue
        fp[label].add(code)
    return fp, counts, warnings


# ---------------------------------------------------------------------------
# 4. SCORING
# ---------------------------------------------------------------------------

def score(fp: dict[str, set[str]], use_water: bool):
    """Compute the tier hits, the weighted score and the subsite coverage."""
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
    """Hard filter: did it pass?"""
    reasons = []
    if len(tiers["triad"]) < args.min_triad:
        reasons.append(f"triad<{args.min_triad}")
    if len(tiers["polar_anchor"]) < args.min_polar:
        reasons.append(f"polar<{args.min_polar}")
    if args.min_hydrophobic and len(tiers["hydrophobic"]) < args.min_hydrophobic:
        reasons.append(f"hydrophobic<{args.min_hydrophobic}")
    return (not reasons), ";".join(reasons)


# ---------------------------------------------------------------------------
# 5. SUBCOMMANDS
# ---------------------------------------------------------------------------

ALL_LABELS = list(SCHEMES["N2"].keys())


def load_one(path, args):
    root = ET.parse(path).getroot()

    scheme = args.scheme
    if scheme == "auto":
        scheme = detect_scheme(root)
        if scheme is None:
            raise SchemeError(
                f"{os.path.basename(path)}: the scheme could not be detected from the Ca2+ shell. "
                f"State it explicitly with --scheme N2 or --scheme N1."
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
    """Derive the consensus frequency table from the reference complexes."""
    rows = []
    for path in args.files:
        rec = load_one(path, args)
        if rec is None:
            print(f"[skipped] {path}: target ligand not found", file=sys.stderr)
            continue
        rows.append(rec)

    if not rows:
        sys.exit("No reference could be read.")

    n = len(rows)
    freq = Counter()
    typemap = defaultdict(set)
    for r in rows:
        for lab, codes in r["fp"].items():
            freq[lab] += 1
            typemap[lab] |= codes

    print(f"\nNumber of references: {n}")
    print(f"{'LABEL':<8}{'FREQ':>6}  {'RATIO':>6}  TYPES")
    print("-" * 46)
    for lab in ALL_LABELS:
        f = freq.get(lab, 0)
        if f == 0:
            continue
        mark = " *" if f == n else ""
        print(f"{lab:<8}{f:>6}  {f/n:>6.2f}  {','.join(sorted(typemap[lab]))}{mark}")
    print("\n* = present in every reference (the consensus core)")
    print("\nPer-ligand summary:")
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
        sys.exit("No input file found.")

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
            print(f"[skipped] {path}: target ligand not found", file=sys.stderr)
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

    print(f"\nProcessed: {len(out_rows)}   Skipped: {n_skip}")
    print(f"Passed the filter: {n_pass}  ({n_pass/max(len(out_rows),1)*100:.1f}%)")
    print(f"Water bridges counted: {'YES' if args.water_bridges else 'NO'}")
    print(f"Output: {args.output}")
    if all_warns:
        print(f"\n[!] {len(all_warns)} RESTYPE mismatches (first 10):", file=sys.stderr)
        for m in all_warns[:10]:
            print("   ", m, file=sys.stderr)
        print("    Run with --strict and fix the map.", file=sys.stderr)


# ---------------------------------------------------------------------------

def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp):
        sp.add_argument("files", nargs="+", help="PLIP XML files (globs supported)")
        sp.add_argument("--scheme", default="auto", choices=["auto", "N2", "N1"],
                        help="Numbering scheme (default: automatic, from the Ca2+ shell)")
        sp.add_argument("--hetid", default=None,
                        help="hetid of the target ligand (e.g. LIG). Defaults to the largest non-ion ligand.")
        sp.add_argument("--strict", action="store_true",
                        help="Error out on a RESTYPE mismatch instead of warning")

    sc = sub.add_parser("consensus", help="Derive the consensus table from the references")
    common(sc)
    sc.set_defaults(func=cmd_consensus)

    sf = sub.add_parser("filter", help="Turn the hit list into fingerprints and filter it")
    common(sf)
    sf.add_argument("-o", "--output", default="na_fingerprints.csv")
    sf.add_argument("--limit", type=int, default=None, help="First N files (for a pilot)")
    sf.add_argument("--min-triad", type=int, default=2,
                    help="Minimum hits from the arginine triad (default 2/3)")
    sf.add_argument("--min-polar", type=int, default=1,
                    help="Minimum hits from E119/D151/R152 (default 1)")
    sf.add_argument("--min-hydrophobic", type=int, default=0,
                    help="Minimum hits from W178/I222/R224 (default 0 = off)")
    sf.add_argument("--water-bridges", action="store_true",
                    help="Count water bridges too (only meaningful within the same water configuration)")
    sf.add_argument("--passed-only", action="store_true",
                    help="Also write a *_PASS.csv containing only the ones that passed")
    sf.set_defaults(func=cmd_filter)
    return p


if __name__ == "__main__":
    args = build_parser().parse_args()
    args.func(args)
