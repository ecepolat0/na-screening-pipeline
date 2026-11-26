"""
PLIP XML of re-docked complexes -> consensus interaction fingerprint

Input  : PLIP XML reports of 5 wild-type + 1 H274Y mutant reference
         ligand/receptor complexes (produced with plip -f complex.pdb -x)
Output : - reference_fingerprint_full.csv   (every observed pattern, ranked)
         - reference_fingerprint_core.json  (the "core" criterion set used in
                                             the hit-list screen)
         - to the console: a numbering consistency check + WT<->H274Y differences

Usage: fill in the COMPLEXES list below with your own file/hetid/variant
information and run `python3 reference_fingerprint.py`.
"""

from collections import defaultdict
import json
import pandas as pd
from plip.exchange.xml import PlipXML

# ----------------------------------------------------------------------
# CONFIG 1) FILL IN WITH YOUR OWN DATA
#    label   : a readable name (this is what appears in the output)
#    xml     : path to the .xml file PLIP produced
#    hetid   : the PLIP hetid of the reference ligand in that file (as you
#              see it in report.txt, e.g. "LNV"). One file can hold several
#              hetero groups (CA, GOL, ACT...); the script selects only
#              the hetid you name.
#    variant : "WT" or "H274Y"
# ----------------------------------------------------------------------
COMPLEXES = [
    {"label": "WT_1_zanamivir",   "xml": "xml/complex1.xml", "hetid": "ZMR", "variant": "WT"},
    {"label": "WT_2_oseltamivir", "xml": "xml/complex2.xml", "hetid": "G39", "variant": "WT"},
    {"label": "WT_3_peramivir",   "xml": "xml/complex3.xml", "hetid": "XXX", "variant": "WT"},
    {"label": "WT_4_laninamivir", "xml": "xml/complex4.xml", "hetid": "LNV", "variant": "WT"},
    {"label": "WT_5_DANA",        "xml": "xml/complex5.xml", "hetid": "DAN", "variant": "WT"},
    {"label": "H274Y_mutant",     "xml": "xml/complex6.xml", "hetid": "XXX", "variant": "H274Y"},
]

# Consensus threshold: in how many WT complexes must a pattern be seen to
# count as "core" (the criterion searched for in the screen)? 5/5 may be too
# strict - this is exactly why the amodiaquine paper used a ranking instead
# of a fixed "shared by all" filter (see its Fig. 3/4). Start at 4/5 and
# tune it by looking at reference_fingerprint_full.csv.
CORE_MIN_WT_COUNT = 4

# The H274Y mutation position - this position is excluded from the restype
# consistency check (HIS is expected in WT, TYR in the mutant; not an error).
MUTATION_RESNR = 274

OUTPUT_CSV = "reference_fingerprint_full.csv"
OUTPUT_JSON = "reference_fingerprint_core.json"


# ----------------------------------------------------------------------
# 2) XML -> BSite loading
# ----------------------------------------------------------------------
def load_bsite(xml_path, target_hetid):
    """Returns the binding site with the given hetid from a PLIP XML file.
    Even when the file holds other hetero groups such as CA/GOL/ACT, only the
    targeted ligand is selected."""
    parsed = PlipXML(xml_path)
    matches = [bs for bs in parsed.bsites.values() if bs.hetid == target_hetid]
    if not matches:
        available = sorted({bs.hetid for bs in parsed.bsites.values()})
        raise ValueError(
            f"{xml_path}: hetid='{target_hetid}' not found. "
            f"The hetids present in this file: {available}"
        )
    if len(matches) > 1:
        found = [bs.bsid for bs in matches]
        print(f"  WARNING: {xml_path} holds more than one binding "
              f"site for '{target_hetid}' ({found}); using the first.")
    return matches[0]


def load_all_complexes(complexes):
    loaded = []
    for c in complexes:
        print(f"Reading: {c['label']:<20s} <- {c['xml']}  (hetid={c['hetid']})")
        bsite = load_bsite(c["xml"], c["hetid"])
        loaded.append({"label": c["label"], "variant": c["variant"], "bsite": bsite})
    return loaded


# ----------------------------------------------------------------------
# 3) Extract (interaction_type, resnr) keys from a binding site
# ----------------------------------------------------------------------
def interaction_keys(bsite):
    """Returns a {(interaction_type, resnr): restype} dictionary.

    Note: metal_complexes are deliberately LEFT OUT. Ca2+ coordination is not
    part of the ligand pharmacophore but a separate structural question -- for
    this target the signature of a correct pose was that the ligand does NOT
    enter that region at all."""
    keys = {}

    def add(items, itype):
        for it in items:
            keys[(itype, it.resnr)] = it.restype

    add(bsite.hydrophobics, "hydrophobic")
    add(bsite.hbonds, "hbond")
    add(bsite.wbridges, "water_bridge")
    add(bsite.sbridges, "salt_bridge")
    add(bsite.pi_stacks, "pi_stack")
    add(bsite.pi_cations, "pi_cation")
    add(bsite.halogens, "halogen_bond")
    return keys


# ----------------------------------------------------------------------
# 4) Residue numbering consistency check
# ----------------------------------------------------------------------
def check_residue_numbering(loaded, mutation_resnr=MUTATION_RESNR):
    """Checks whether the same resnr carries a different restype (aa) in different
    complexes - an early warning for a numbering mismatch. bs_residues covers
    ALL residues near the pocket, not just the ones in an interaction, so it
    gives a more thorough check."""
    resnr_to_restypes = defaultdict(set)
    resnr_to_detail = defaultdict(lambda: defaultdict(list))
    for c in loaded:
        for res in c["bsite"].bs_res:
            resnr_to_restypes[res["resnr"]].add(res["aa"])
            resnr_to_detail[res["resnr"]][res["aa"]].append(c["label"])

    problems = {}
    for resnr, restypes in resnr_to_restypes.items():
        if resnr == mutation_resnr:
            continue
        if len(restypes) > 1:
            problems[resnr] = dict(resnr_to_detail[resnr])
    return problems


# ----------------------------------------------------------------------
# 5) Build the consensus table
# ----------------------------------------------------------------------
def build_consensus_table(loaded):
    wt = [c for c in loaded if c["variant"] == "WT"]
    mut = [c for c in loaded if c["variant"] != "WT"]
    n_wt_total = len(wt)

    per_label_keys = {c["label"]: interaction_keys(c["bsite"]) for c in loaded}
    restype_seen = defaultdict(set)
    for keys in per_label_keys.values():
        for k, rtype in keys.items():
            restype_seen[k].add(rtype)

    wt_labels = [c["label"] for c in wt]
    mut_labels = [c["label"] for c in mut]

    all_keys = set()
    for keys in per_label_keys.values():
        all_keys.update(keys.keys())

    rows = []
    for itype, resnr in all_keys:
        present_wt = [l for l in wt_labels if (itype, resnr) in per_label_keys[l]]
        present_mut = [l for l in mut_labels if (itype, resnr) in per_label_keys[l]]
        rows.append({
            "interaction_type": itype,
            "resnr": resnr,
            "restype": "/".join(sorted(restype_seen[(itype, resnr)])),
            "n_wt": len(present_wt),
            "n_wt_total": n_wt_total,
            "wt_complexes": ", ".join(present_wt),
            "in_mutant": len(present_mut) > 0,
            "mutant_complexes": ", ".join(present_mut),
            "is_core": len(present_wt) >= CORE_MIN_WT_COUNT,
        })

    df = pd.DataFrame(rows).sort_values(
        ["n_wt", "interaction_type", "resnr"], ascending=[False, True, True]
    ).reset_index(drop=True)
    return df


# ----------------------------------------------------------------------
# 6) Main workflow
# ----------------------------------------------------------------------
def main():
    loaded = load_all_complexes(COMPLEXES)
    n_wt = sum(1 for c in COMPLEXES if c["variant"] == "WT")

    print("\nResidue numbering check...")
    problems = check_residue_numbering(loaded)
    if problems:
        print(f"  WARNING: restype differs between complexes at the "
              f"positions below (except the mutation position {MUTATION_RESNR} - "
              f"this may be a numbering inconsistency, please check):")
        for resnr, detail in sorted(problems.items()):
            print(f"    {resnr}: {detail}")
    else:
        print("  All good - residue numbering is consistent across all complexes.")

    df = build_consensus_table(loaded)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nAll patterns written -> {OUTPUT_CSV}  ({len(df)} rows)")

    core = df[df["is_core"]]
    print(f"\nCore fingerprint (in >= {CORE_MIN_WT_COUNT}/{n_wt} WT complexes): "
          f"{len(core)} pattern")
    if len(core):
        print(core[["interaction_type", "resnr", "restype", "n_wt", "in_mutant"]]
              .to_string(index=False))

    core_records = core[["interaction_type", "resnr", "restype"]].to_dict("records")
    with open(OUTPUT_JSON, "w", encoding="utf-8") as f:
        json.dump(core_records, f, indent=2, ensure_ascii=False)
    print(f"\nCore fingerprint written for the hit-list screen -> {OUTPUT_JSON}")

    lost_in_mutant = core[~core["in_mutant"]]
    if len(lost_in_mutant):
        print(f"\n{len(lost_in_mutant)} interactions present in the WT core but LOST in the "
              f"mutant (potentially interesting for the resistance mechanism):")
        print(lost_in_mutant[["interaction_type", "resnr", "restype", "n_wt"]]
              .to_string(index=False))


if __name__ == "__main__":
    main()
