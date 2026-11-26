#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
interaction_analysis.py  version 4.3

Measures whether the protein-ligand interactions of a docked pose are maintained
along the MD, converts residue numbers to the numbering of a reference crystal
structure (e.g. N2) and draws a publication-ready interaction figure.

It is the merger of three scripts:
    interaction_occupancy_docked.py (version 3)   ->  "md" command
    residue_number_bridge.py (versions 1 and 2)        ->  "ref" command and the --ref options of the md command

==========================================================================================
USAGE
==========================================================================================

1) INSTALLATION (once)
    conda create -n prolif -c conda-forge python=3.11 prolif mdanalysis rdkit matplotlib pandas
    conda activate prolif

2) EVERYTHING IN ONE COMMAND: MD analysis + reference numbers + publication figure
    python3 interaction_analysis.py md -s prot_lig.pdb -f fit.xtc -l LIG \
        --docked docked_complex.pdb --begin 20 --step 10 \
        --ref 3TI4.pdb --ref-name N2 --short \
        --check R118 E119 D151 R152 R224 E276 R292 R371 Y406 \
        -o complex1

    Without --ref everything is written with MD numbers (like the old interaction_occupancy_docked.py).
    If no command name is given, "md" is assumed; the old command lines work unchanged.

3) REGENERATE ONLY THE FIGURE / NUMBERS (without recomputing the MD, takes seconds)
    Do not rerun the MD just to change figure settings (width, colour, ordering ...):
    python3 interaction_analysis.py ref --md prot_lig.pdb --ref 3TI4.pdb --ref-name N2 \
        --table complex1_occupancy.csv complex1_docked_comparison.csv \
        --time-series complex1_time_series.csv --figure --short -o complex1_v2

    Detailed option list:
        python3 interaction_analysis.py md -h
        python3 interaction_analysis.py ref -h

------------------------------------------------------------------------------------------
PREPARING THE INPUTS (md command)
------------------------------------------------------------------------------------------
-s  topology, the SAME atoms as the trajectory
      .tpr is recommended (charge check becomes possible). If MDAnalysis cannot read the
      tpr version ("tpx version 138 ... not support"), write a PDB with bond information:
          gmx trjconv -s prot_lig.tpr -f fit.xtc -dump 0 -conect -o prot_lig.pdb    (group: System)
      -conect is recommended. A PDB without CONECT lines also works: the script guesses the
      bonds once from the first analysed frame and writes a warning to the log (version 4.1).
-f  PBC-corrected trajectory (ligand and protein whole, ligand next to the protein):
          gmx trjconv -s md.tpr -f md.xtc -n index.ndx -o whole.xtc -pbc mol -center   (centre: Protein, output: Protein_LIG)
          gmx trjconv -s prot_lig.tpr -f whole.xtc -o fit.xtc -fit rot+trans            (fit: Backbone, output: System)
      Atom count check: gmx check -f fit.xtc  and  gmx check -s prot_lig.tpr  must give the same number.
-l  residue name of the ligand:  grep -A20 "\\[ molecules \\]" topol.top
--docked  the docked complex PDB you gave to PLIP (protein + ligand), or, if you started the MD
      from the docked pose, the .gro from BEFORE minimisation. It may lack hydrogens / use different numbers; it is mapped.
--plip    (optional) PLIP report.xml for the same docked file   (plip -f docked.pdb -x)
--begin   start after equilibration (ns), from the RMSD plateau. (Remaining frames / --step) must be >= 100.
--ref     the RAW crystal PDB downloaded from RCSB (curl -O https://files.rcsb.org/download/3TI4.pdb).
      Do not give a file you prepared/renumbered yourself.
--check the active site residues you expect in the reference numbering (one letter + number).
      All of them must show OK on screen; a "!!" means the alignment has shifted.

------------------------------------------------------------------------------------------
OUTPUTS (with the -o prefix)
------------------------------------------------------------------------------------------
md command:
    *_occupancy.csv               all interactions seen: present/absent in docked, MD occupancy for both criteria
                                (with --ref: residue_ref, <name>_no, <name>_residue columns are added)
    *_docked_comparison.csv  the MD fate of every interaction of the docked pose + those newly formed in the MD
    *_time_series.csv          frame-by-frame present/absent table (headers with the MD number), maintained fraction, Tanimoto
    *_interactions.pdf/.svg/.png/.tiff   publication figure (docked on the left, time in the middle, occupancy on the right)
    *_residue_bridge.csv        (with --ref) the reference counterpart of every MD residue
    *_docked_md_topology.pdb    the docked pose as evaluated by ProLIF; overlay it on the docked file in PyMOL
    *_log.txt                   parameters, criteria, mapping summary, number bridge, ALL WARNINGS
ref command:
    *_residue_bridge.csv, *_<table>_ref.csv, *_<time_series>_ref.csv, (with --figure) *_interactions.*

------------------------------------------------------------------------------------------
CHECK AFTER RUNNING
------------------------------------------------------------------------------------------
    1. the WARNINGS list inside *_log.txt
    2. whether the ligand SMILES and the net charge in the log are correct
    3. whether *_docked_md_topology.pdb overlays the docked file
    4. whether all of the --check list is OK; whether the reference identity is high (~95%+ for the same protein)

------------------------------------------------------------------------------------------
FIGURE SETTINGS (in both commands)
------------------------------------------------------------------------------------------
    --short                  R292 (default ARG292)
    --label ref_md         R292 (R212): reference + MD number
    --figure-width 8.5    single column (default 17 cm = double column)
    --figure-order residue    sort the rows by residue number (default: occupancy)
    --figure-colour black      black and white
    --figure-fontsize 8         font size (default 7 pt, Arial)
    --figure-min-occupancy 5   lowest MD occupancy that enters the figure (those in the docked pose always enter)
    --figure-no-occupancy     do not draw the occupancy panel on the right
    --figure-raw-name          keep the ProLIF names (HBAcceptor, Anionic ...)

------------------------------------------------------------------------------------------
ABOUT THE NUMBERING
------------------------------------------------------------------------------------------
The residues of the MD topology carry their own numbers (most often starting from 1). The crystal
structure and the literature instead use the position in the full protein (e.g. N2 numbering: R118,
R292, R371, Y406). The difference is not constant (it varies from region to region because of
insertions/deletions), so the numbers are matched by sequence alignment. When comparing structures
with different numbering (e.g. 6G01 with N1 numbering against 3TI4 with N2 numbering), give both as
--ref: in the bridge table the two names of every MD residue are written side by side.

------------------------------------------------------------------------------------------
CRITERIA
------------------------------------------------------------------------------------------
Two criterion sets are computed at the same time:
    prolif  the ProLIF defaults (primary; the 'status' column follows these)
    plip    PLIP's thresholds and hydrophobic atom definition (to place side by side with PLIP results)
    --primary plip changes the primary criterion.
Both the docked pose and the MD frames are evaluated with the same tool (ProLIF), the same criteria
and the same chemistry (the bond orders, charges and protonation of the MD topology); a "present in
docked / absent in MD" difference therefore cannot come from a difference of tool or of definition.

The --docked file is read in two ways:
    one_to_one : if the atoms are the same in number and name as in the MD system, the coordinates are used directly.
    matching   : if the file differs, the heavy atoms are mapped onto the MD topology (protein by
              sequence alignment, ligand by bond graph); missing hydrogens are built from the local MD geometry.
"""
import argparse
import collections
import csv
import difflib
import os
import re
import string
import sys
import warnings
import xml.etree.ElementTree as ET

# Heavy libraries needed for the MD analysis. The "ref" command works without them.
try:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)   # MDAnalysis.topology.tables warning
        import numpy as np
        import pandas as pd
        import MDAnalysis as mda
        from MDAnalysis.lib.distances import capped_distance, distance_array
        warnings.filterwarnings("ignore", category=DeprecationWarning)   # MDAnalysis adds its own filter
        import prolif as plf
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
    _MD_IMPORT_ERROR = None
except ImportError as _e:   # pragma: no cover
    _MD_IMPORT_ERROR = _e


# ======================================================================================
# PART 1: MD INTERACTION ANALYSIS (old interaction_occupancy_docked.py version 3)
# ======================================================================================

# --------------------------------------------------------------------------------------
# Criteria
# --------------------------------------------------------------------------------------
BASE_TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic",
              "CationPi", "PiCation", "XBDonor", "XBAcceptor"]
if _MD_IMPORT_ERROR is None:   # Interaction classes with PLIP thresholds (requires ProLIF)
    _I = plf.interactions


    class HydrophobicPLIP(_I.Hydrophobic):
        # PLIP: only carbons whose neighbours are C/H, <= 4.0 A (the ProLIF default does not count methyl groups)
        def __init__(self):
            super().__init__(hydrophobic="[#6;!$([#6]~[!#1;!#6])]", distance=4.0)


    class HBDonorPLIP(_I.HBDonor):
        def __init__(self):
            super().__init__(distance=4.1, DHA_angle=(100, 180))


    class HBAcceptorPLIP(_I.HBAcceptor):
        def __init__(self):
            super().__init__(distance=4.1, DHA_angle=(100, 180))


    class AnionicPLIP(_I.Anionic):
        def __init__(self):
            super().__init__(distance=5.5)


    class CationicPLIP(_I.Cationic):
        def __init__(self):
            super().__init__(distance=5.5)


    class CationPiPLIP(_I.CationPi):
        def __init__(self):
            super().__init__(distance=6.0)


    class PiCationPLIP(_I.PiCation):
        def __init__(self):
            super().__init__(distance=6.0)


    class PiStackingPLIP(_I.PiStacking):
        def __init__(self):
            super().__init__(ftf_kwargs={"distance": 5.5, "plane_angle": (0, 30)},
                             etf_kwargs={"distance": 5.5, "plane_angle": (60, 90)})


    class XBDonorPLIP(_I.XBDonor):
        def __init__(self):
            super().__init__(distance=4.0, AXD_angle=(135, 180), XAR_angle=(90, 150))


    class XBAcceptorPLIP(_I.XBAcceptor):
        def __init__(self):
            super().__init__(distance=4.0, AXD_angle=(135, 180), XAR_angle=(90, 150))


CRITERIA_TEXT = {
    "plip": [
        "Hydrophobic: between carbons with only C/H neighbours <= 4.0 A",
        "H-bond     : donor-acceptor <= 4.1 A, D-H...A angle >= 100 degrees",
        "Ionic      : between charged atoms <= 5.5 A (PLIP measures between the charge centres)",
        "Pi-stack   : ring centres <= 5.5 A, plane angle 0-30 (parallel) or 60-90 (T)",
        "Pi-cation  : cation-ring centre <= 6.0 A",
        "Halogen    : <= 4.0 A, angles 135-180 and 90-150 degrees",
    ],
    "prolif": [
        "Hydrophobic: ProLIF hydrophobic atom definition (methyl and ring CH2 excluded) <= 4.5 A",
        "H-bond     : donor-acceptor <= 3.5 A, D-H...A angle 130-180 degrees",
        "Ionic      : between charged atoms <= 4.5 A",
        "Pi-stack   : face-to-face <= 5.5 A (0-35 degrees), edge-to-face <= 6.5 A (50-90 degrees)",
        "Pi-cation  : <= 4.5 A, angle 0-30 degrees",
        "Halogen    : <= 3.5 A, angles 130-180 and 80-140 degrees",
    ],
}

# PLIP label -> ProLIF base type(s). The ProLIF names are from the ligand's point of view.
PLIP_MAP = {
    "hydrophobic_interaction": ["Hydrophobic"],
    "hydrogen_bond": ["HBDonor", "HBAcceptor"],
    "salt_bridge": ["Anionic", "Cationic"],
    "pi_stack": ["PiStacking"],
    "pi_cation_interaction": ["PiCation", "CationPi"],
    "halogen_bond": ["XBDonor", "XBAcceptor"],
    "water_bridge": [],
    "metal_complex": [],
}

RES_ALIASES = {}
for _std, _alts in {
    "HIS": "HID HIE HIP HSD HSE HSP HIN HISD HISE HISH HISA HISB HIS1 HIS2",
    "CYS": "CYX CYM CYS2 CYSH",
    "ASP": "ASH ASPH ASPP",
    "GLU": "GLH GLUH GLUP",
    "LYS": "LYN LYSH",
}.items():
    for _a in _alts.split():
        RES_ALIASES[_a] = _std
STD_AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
SOLVENT_ION = set("HOH WAT SOL H2O TIP3 TIP4 TIP5 SPC NA CL K MG CA ZN MN FE CU SOD CLA POT NA+ CL- K+ SO4 PO4".split())
# heavy atom names that differ between force fields -> PDB name
ATOM_ALIASES = {"OT1": "O", "OC1": "O", "O1": "O", "O'": "O", "OT2": "OXT", "OC2": "OXT", "O2": "OXT", "O''": "OXT"}

WARNINGS = []
LOG = []


def warn(msg):
    WARNINGS.append(msg)
    print(f"\nWARNING: {msg}", file=sys.stderr)


def info(msg=""):
    LOG.append(msg)
    print(msg)


def die(msg):
    sys.exit(f"\nERROR: {msg}")


def norm_res(name):
    n = name.strip().upper()
    n = RES_ALIASES.get(n, n)
    if len(n) == 4 and n[0] in "NC" and RES_ALIASES.get(n[1:], n[1:]) in STD_AA:
        n = RES_ALIASES.get(n[1:], n[1:])  # AMBER terminal residue names (NALA, CGLY ...)
    return n


def canon_atom(resname, name):
    n = name.strip().upper()
    if resname == "ILE" and n == "CD":
        return "CD1"
    return ATOM_ALIASES.get(n, n)


def res_chain(res):
    if hasattr(res.atoms, "chainIDs"):
        return str(res.atoms[0].chainID).strip()
    return ""



# --------------------------------------------------------------------------------------
# Loading and numbering
# --------------------------------------------------------------------------------------
def load_universe(top, traj):
    """Loads the topology. For a .tpr it also captures the PDB residue numbers.

    MDAnalysis throws the residue numbers (resinfo.nr) away when it reads a .tpr and assigns
    sequential numbers starting from 1. Here the integers read by MDAnalysis' own reader are
    tracked while it runs, so the real numbers are recovered.
    """
    captured, state = {}, {"last": None}
    patched = False
    if top.lower().endswith(".tpr"):
        try:
            import MDAnalysis.topology.tpr.utils as tu
            o_res, o_mol = tu.do_resinfo, tu.do_moltype

            def resinfo(data, symtab, fver, nres):
                ints, orig = [], data.unpack_int

                def spy():
                    v = orig()
                    ints.append(v)
                    return v
                data.unpack_int = spy
                try:
                    names = o_res(data, symtab, fver, nres)
                finally:
                    del data.unpack_int
                state["last"] = ints[1::2] if len(ints) == 2 * nres else None
                return names

            def moltype(*a, **k):
                state["last"] = None
                mt = o_mol(*a, **k)
                name = mt.name.decode() if isinstance(mt.name, bytes) else str(mt.name)
                captured[name] = state["last"]
                return mt
            tu.do_resinfo, tu.do_moltype = resinfo, moltype
            patched = True
        except Exception:
            patched = False
    try:
        u = mda.Universe(top, traj)
    except Exception as e:
        die(f"files could not be read: {e}\n      if the .tpr version is not supported:  gmx trjconv -s prot_lig.tpr -f fit.xtc "
            f"-dump 0 -o prot_lig.pdb   and give that PDB as -s.")
    finally:
        if patched:
            tu.do_resinfo, tu.do_moltype = o_res, o_mol

    if not hasattr(u.atoms, "elements"):
        warn("no element information in the topology, elements are guessed from atom names (e.g. CA may be taken for calcium). "
             "Use a .tpr or give a PDB with a filled element column.")
        u.guess_TopologyAttrs(to_guess=["elements"])

    pdb_no, source = None, None
    if top.lower().endswith(".tpr"):
        try:
            nos = np.zeros(u.residues.n_residues, dtype=int)
            molnums, moltypes = u.residues.molnums, u.residues.moltypes
            for m in np.unique(molnums):
                idx = np.where(molnums == m)[0]
                nrs = captured.get(str(moltypes[idx[0]]))
                if nrs is None or len(nrs) != len(idx):
                    raise ValueError
                nos[idx] = nrs
            pdb_no, source = nos, "tpr (resinfo.nr)"
        except Exception:
            pdb_no = None
    if pdb_no is None:
        pdb_no = u.residues.resids.copy()
        if top.lower().endswith(".tpr"):
            source = "SEQUENTIAL (PDB numbers could not be read from the tpr)"
            warn("could not read the PDB residue numbers from the tpr; the numbers in the tables are sequential numbers starting from 1. "
                 "For the real numbers give a PDB written by gmx with --numbering. (The docked mapping does not depend "
                 "on the numbers, so it is unaffected.)")
        else:
            source = "topology file"
    return u, pdb_no, source


def apply_numbering_pdb(u, pdb_no, path):
    ref = mda.Universe(path)
    if ref.atoms.n_atoms != u.atoms.n_atoms:
        die(f"the --numbering file has {ref.atoms.n_atoms} atoms, the topology {u.atoms.n_atoms}. Generate it from the same system: "
            f"gmx trjconv -s <tpr> -f <xtc> -dump 0 -o ref.pdb")
    same = np.mean(np.char.strip(ref.atoms.names.astype(str)) == np.char.strip(u.atoms.names.astype(str)))
    if same < 0.95:
        die(f"the atom names of the --numbering file do not match the topology ({100*same:.0f}% identical).")
    first = np.array([r.atoms[0].index for r in u.residues])
    chains = None
    if hasattr(ref.atoms, "chainIDs"):
        chains = np.array([str(c).strip() for c in ref.atoms.chainIDs[first]], dtype=object)
    return ref.atoms.resids[first].astype(int), chains


def build_residue_table(u, pdb_no, ref_chains, prot_all):
    """For every residue: name, the number ProLIF sees, PDB number, chain letter, display label."""
    res = u.residues
    n = res.n_residues
    is_prot = np.zeros(n, dtype=bool)
    is_prot[prot_all.residues.resindices] = True
    mda_chain = np.array([""] * n, dtype=object)
    if hasattr(u.atoms, "chainIDs"):
        mda_chain = np.array([str(r.atoms[0].chainID).strip() for r in res], dtype=object)
    if hasattr(res, "molnums"):
        mol = res.molnums
    else:
        mol = res.segindices
    # chain letter: first the reference PDB, then the single-letter MDAnalysis chain, otherwise A, B, ... by molecule order
    letters = np.array([""] * n, dtype=object)
    prot_idx = np.where(is_prot)[0]
    if ref_chains is not None and all(len(c) == 1 for c in ref_chains[prot_idx]):
        letters = ref_chains.copy()
    elif all(len(c) == 1 for c in mda_chain[prot_idx]):
        letters = mda_chain.copy()
    else:
        order = list(dict.fromkeys(mol[prot_idx]))
        lut = {m: string.ascii_uppercase[i % 26] for i, m in enumerate(order)}
        for i in prot_idx:
            letters[i] = lut[mol[i]]
    multi = len(set(letters[prot_idx])) > 1
    tab = pd.DataFrame({
        "resindex": np.arange(n), "resname": res.resnames.astype(str), "seq_no": res.resids.astype(int),
        "pdb_no": np.asarray(pdb_no, dtype=int), "chain": letters, "mda_chain": mda_chain, "protein": is_prot,
    })
    tab["label"] = [f"{r}{no}" + (f".{c}" if multi and c else "")
                    for r, no, c in zip(tab["resname"], tab["pdb_no"], tab["chain"])]
    dup = tab[tab["protein"]].duplicated("label", keep=False)
    if dup.any():
        d = tab[tab["protein"]][dup]
        warn(f"{d['label'].nunique()} residue labels correspond to more than one residue (e.g. {d['label'].iloc[0]}): "
             "the chains carry the same numbers and there is no chain information. '~seq no' was appended to the labels.")
        for i in d.index:
            tab.loc[i, "label"] = f"{tab.loc[i, 'label']}~{tab.loc[i, 'seq_no']}"
    return tab


# --------------------------------------------------------------------------------------
# Selection and preliminary checks
# --------------------------------------------------------------------------------------
def select_groups(u, a):
    prot_all = u.select_atoms("protein")
    if len(prot_all) == 0:
        die("no protein found in the topology.")
    sel = a.ligand_sel if a.ligand_sel else f"resname {a.ligand}"
    lig = u.select_atoms(sel)
    if len(lig) == 0:
        names = sorted(set(u.select_atoms("not protein").resnames))
        die(f"the '{sel}' selection is empty. Non-protein residues: {names}")
    if len(lig & prot_all):
        die("the ligand selection contains protein atoms.")
    if hasattr(u.atoms, "bonds") and len(lig.fragments) > 1:
        ids = [f"{r.resname} (seq no {r.resid})" for r in lig.residues]
        die(f"the ligand selection contains {len(lig.fragments)} separate molecules: {ids}. "
            f"Select one with --ligand-sel (e.g. --ligand-sel 'resname {lig.residues[0].resname} and resid {lig.residues[0].resid}').")
    if not np.any(lig.elements == "H"):
        die("the ligand has no hydrogens. ProLIF needs explicit hydrogens; use a .tpr or a PDB with hydrogens.")
    hfrac = float(np.mean(prot_all.elements == "H"))
    if hfrac < 0.35:
        die(f"only {100*hfrac:.0f}% of the protein atoms are hydrogen: the non-polar hydrogens are missing "
            "(united-atom force field or a PDB without hydrogens). In that case bond orders and charges are inferred wrongly.")
    return prot_all, lig


def ensure_bonds(u, prot_all, lig):
    """Guesses the bonds ONCE for protein + ligand when the topology has no bonds (PDB without CONECT lines).

    Without this step the RDKit converter of MDAnalysis guesses the ligand bonds first; from that
    moment on the universe is assumed to have a 'bonds' attribute, so the protein bonds are NEVER
    guessed and ProLIF sees every residue as fragmented (FragmentedResidueError). Here the bonds are
    guessed from the first analysed frame, taking the periodic box into account.
    """
    if hasattr(u.atoms, "bonds") and len(u.bonds):
        return False
    sel = prot_all | lig
    try:
        # S radius 1.8 -> 2.0: with the default the S-S threshold is 1.98 A, while a disulfide bond is ~2.05 A and gets skipped
        sel.guess_bonds(vdwradii={"S": 2.0})
    except Exception as e:
        die(f"the topology has no bond information and it could not be guessed ({e}). Write a PDB that carries bonds:\n"
            "      gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect -o prot_lig.pdb   (group: System)")
    # is every residue a single connected fragment?
    bad = []
    for r in prot_all.residues:
        idx = set(int(i) for i in r.atoms.indices)
        if len(idx) < 2:
            continue
        nb = collections.defaultdict(set)
        for i, j in r.atoms.intra_bonds.indices:
            nb[int(i)].add(int(j))
            nb[int(j)].add(int(i))
        start = next(iter(idx))
        seen, stack = {start}, [start]
        while stack:
            for k in nb[stack.pop()] - seen:
                seen.add(k)
                stack.append(k)
        if len(seen) != len(idx):
            bad.append(f"{r.resname}{r.resid}")
    sg = sel.select_atoms("element S")
    n_ss = sum(1 for b in sg.intra_bonds)
    info(f"Bond guessing: {len(u.bonds)} bonds, {n_ss} disulfide bridges")
    warn(f"the topology has no bond information (PDB without CONECT lines); {len(u.bonds)} bonds were guessed from the "
         "coordinates of the first analysed frame. Using a .tpr or a PDB written with 'gmx trjconv ... -conect' is safer.")
    if bad:
        die(f"after bond guessing {len(bad)} protein residues are still fragmented (e.g. {', '.join(bad[:6])}). In these residues "
            "the atoms are disconnected from each other: either the atom order of the file given with -s does not match the trajectory, or the structure "
            "is broken. Generate the -s file from the same trajectory:\n"
            "      gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect -o prot_lig.pdb   (group: System)")
    return True


def pocket_selection(u, prot_all, lig, cutoff):
    prot = u.select_atoms(f"protein and byres around {cutoff} group ligand", ligand=lig)
    if len(prot) == 0:
        die("there is no protein atom around the ligand. Check the PBC correction (the ligand may be in another box image).")
    other = u.select_atoms("(around 5.0 group ligand) and not protein and not group ligand", ligand=lig)
    if len(other):
        cnt = collections.Counter(other.residues.resnames)
        warn("there are residues within 5 A of the ligand that do not count as protein and are NOT INCLUDED in the analysis: "
             + ", ".join(f"{k} x{v}" for k, v in cnt.most_common(8))
             + ". They may be a cofactor/ion/water or an amino acid with a non-standard name.")
    return prot


def residue_label_map(u, sel, mol):
    """ProLIF residue label -> MDAnalysis resindex (via the atom indices of the selection)."""
    out = {}
    for rid, r in mol.residues.items():
        idx = sel.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        out[str(rid)] = int(u.atoms[idx].resindex)
    return out


MAX_DEG = {"H": 1, "C": 4, "N": 4, "O": 2, "S": 6, "P": 5, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 4, "Si": 4, "Se": 2}


def ligand_diagnosis(lig):
    """Lists the inconsistencies in the ligand bond graph (when bond order inference fails)."""
    lines = []
    el = [str(e).strip().capitalize() for e in lig.elements]
    nm = [str(n).strip() for n in lig.names]
    pos = lig.positions
    loc = {int(ix): k for k, ix in enumerate(lig.indices)}
    nb = collections.defaultdict(set)
    if hasattr(lig, "bonds"):
        for i, j in lig.intra_bonds.indices:
            nb[loc[int(i)]].add(loc[int(j)])
            nb[loc[int(j)]].add(loc[int(i)])
    cnt = collections.Counter(el)
    lines.append("ligand elements: " + " ".join(f"{k}{v}" for k, v in sorted(cnt.items()))
                 + f"  ({len(lig)} atoms, {sum(len(v) for v in nb.values()) // 2} bonds)")
    unknown = [f"{nm[k]}={el[k]}" for k in range(len(el)) if el[k] not in MAX_DEG]
    if unknown:
        lines.append("unexpected element (may have been guessed wrongly from the atom name): " + ", ".join(unknown[:10]))
    bad = []
    for k in range(len(el)):
        d, nh = len(nb[k]), sum(1 for x in nb[k] if el[x] == "H")
        mx = MAX_DEG.get(el[k])
        if d == 0 or (mx is not None and d > mx) or (el[k] == "C" and d < 2) or (el[k] == "O" and d == 0):
            bad.append(f"{nm[k]}({el[k]}): {d} bag ({nh} H) -> " + ", ".join(nm[x] for x in sorted(nb[k])))
    if bad:
        lines.append("atoms with an unexpected number of bonds:")
        lines += ["    " + b for b in bad[:15]]
    # atom pairs that are not bonded but very close (candidate for a missed bond)
    near = []
    for a in range(len(el)):
        for b in range(a + 1, len(el)):
            if b in nb[a]:
                continue
            dd = float(np.linalg.norm(pos[a] - pos[b]))
            lim = 1.35 if "H" in (el[a], el[b]) else 2.1
            if dd < lim:
                near.append(f"{nm[a]}({el[a]})-{nm[b]}({el[b]}) {dd:.2f} A")
    if near:
        lines.append("atoms very close but with no bond defined (missed bond?): " + "; ".join(near[:10]))
    return lines


def chemistry_check(u, lig, prot, tab):
    """Are the bond orders/charges RDKit inferred from the topology correct? Compare with the partial charge sum."""
    frag_err = getattr(getattr(plf, "exceptions", None), "FragmentedResidueError", None) or ()
    try:
        lm = plf.Molecule.from_mda(lig)
    except Exception as e:
        diag = ligand_diagnosis(lig)
        die("ligand could not be converted to an RDKit molecule (bond order/charge inference failed: "
            f"{type(e).__name__}: {e}).\n      This usually shows that the bond graph of the ligand is missing or wrong "
            "(missed bond, wrong element, missing hydrogen).\n      DIAGNOSIS:\n        " + "\n        ".join(diag)
            + "\n      SOLUTION: take the bond information from the topology:  gmx trjconv -s prot_lig.tpr -f fit.xtc -dump 0 -conect "
            "-o prot_lig.pdb  (group: System)")
    try:
        pm = plf.Molecule.from_mda(prot)
    except frag_err as e:
        die("ProLIF sees some residues as fragmented (FragmentedResidueError): bond information is missing, or residues "
            "are broken by PBC in the trajectory.\n      Give a .tpr as -s, or a PDB written with 'gmx trjconv -s <tpr> -f fit.xtc -dump 0 -conect "
            f"-o prot_lig.pdb'.\n      ProLIF message: {str(e)[:300]}")
    if len(pm.residues) != prot.residues.n_residues:
        die(f"ProLIF sees {len(pm.residues)} residues instead of {prot.residues.n_residues}: residues with the same name+number+chain "
            "have been merged. The topology must carry chain information (use a .tpr).")
    label2res = residue_label_map(u, prot, pm)

    diag = ligand_diagnosis(lig)
    if len(diag) > 1:
        warn("the bond graph of the ligand is inconsistent; the structure RDKit inferred (SMILES below) may be wrong:\n    "
             + "\n    ".join(diag[1:]))
    n_q = sum(1 for at in lm.GetAtoms() if at.GetFormalCharge())
    if n_q > 4:
        warn(f"{n_q} atoms of the ligand came out charged; the bond/element information may be corrupt. Check the SMILES.")
    smiles = Chem.MolToSmiles(Chem.RemoveHs(lm))
    lig_formal = sum(at.GetFormalCharge() for at in lm.GetAtoms())
    n_arom = sum(1 for ring in lm.GetRingInfo().AtomRings() if all(lm.GetAtomWithIdx(i).GetIsAromatic() for i in ring))
    chem = {"lm": lm, "pm": pm}
    info(f"Ligand (as ProLIF/RDKit sees it): {smiles}")
    info(f"  net formal charge {lig_formal:+d}, aromatic rings {n_arom}, heavy atoms {lm.GetNumHeavyAtoms()}")
    info("  -> Is this SMILES the same as the expected structure of the ligand? Are the aromatic rings and charges correct? If not, "
         "the pi-stacking/ionic results are unreliable.")
    if hasattr(u.atoms, "charges"):
        q = float(lig.charges.sum())
        info(f"  partial charge sum in the topology {q:+.3f}")
        if abs(q - round(q)) > 0.05:
            warn(f"the partial charge sum of the ligand is not an integer ({q:+.3f}); there may be a problem in the topology.")
        elif round(q) != lig_formal:
            warn(f"the net charge of the ligand does not match: {round(q):+d} in the topology, {lig_formal:+d} by RDKit inference. "
                 "Bond orders/charges have been inferred wrongly; do not trust the ionic and H-bond results.")
        # residues in the interior of the pocket (a backbone cut at the selection boundary gives an artificial charge, those are excluded)
        near = u.select_atoms("protein and byres around 8.0 group ligand", ligand=lig).residues
        formal = collections.Counter()
        for at in pm.GetAtoms():
            if at.GetFormalCharge():
                formal[int(u.atoms[prot.indices[at.GetIntProp("_MDAnalysis_index")]].resindex)] += at.GetFormalCharge()
        bad = []
        for r in near:
            qq = float(r.atoms.charges.sum())
            if abs(qq - round(qq)) < 0.05 and round(qq) != formal.get(r.resindex, 0):
                bad.append(f"{tab.loc[r.resindex, 'label']} (topology {round(qq):+d}, inference {formal.get(r.resindex, 0):+d})")
        if bad:
            warn("residues within 8 A of the ligand whose charge inference disagrees with the topology: " + ", ".join(bad[:10])
                 + ". The ionic/H-bond results of these residues may be wrong.")
    else:
        warn("no partial charges in the topology (PDB); charge/bond order inference could not be validated. With a .tpr it is validated.")
    return label2res, chem


# --------------------------------------------------------------------------------------
# Frames and geometry check
# --------------------------------------------------------------------------------------
def frame_indices(u, begin_ns, end_ns, step):
    n = len(u.trajectory)
    t0 = u.trajectory[0].time
    dt = u.trajectory.dt if n > 1 else 1.0
    if dt <= 0:
        die("the time step in the trajectory is zero or negative.")
    start = max(0, int(np.ceil((begin_ns * 1000.0 - t0) / dt - 1e-6)))
    stop = n if end_ns is None else min(n, int(np.floor((end_ns * 1000.0 - t0) / dt + 1e-6)) + 1)
    if start >= stop:
        die(f"no frames in the selected time range (trajectory {t0/1000:.2f}-{(t0 + (n - 1) * dt)/1000:.2f} ns, {n} frames).")
    # explicit index list: in parallel mode ProLIF returns the u.trajectory[0:n:1] slice empty
    return list(range(start, stop, step))


def geometry_qc(u, idx, lig, prot, prot_all, begin_ns, end_ns):
    """For every analysed frame: real time, broken molecules, ligand-protein contact."""
    lig_heavy = lig.select_atoms("not element H")
    prot_heavy = prot_all.select_atoms("not element H")
    in_pocket = np.isin(prot_heavy.indices, prot.indices)
    has_bonds = hasattr(u.atoms, "bonds")
    lig_b = lig.intra_bonds if has_bonds else None
    prot_b = prot.intra_bonds if has_bonds else None
    times, broken_l, broken_p, nocontact, outside = [], [], [], [], []
    for i in idx:
        ts = u.trajectory[i]
        times.append(ts.time)
        if has_bonds:
            if len(lig_b) and lig_b.values().max() > 2.5:
                broken_l.append(ts.time)
            if len(prot_b) and prot_b.values().max() > 2.5:
                broken_p.append(ts.time)
        d = distance_array(lig_heavy.positions, prot_heavy.positions)
        j = np.unravel_index(np.argmin(d), d.shape)
        if d[j] > 5.0:
            nocontact.append(ts.time)
        elif not in_pocket[j[1]]:
            outside.append(ts.time)
    times = np.array(times) / 1000.0
    n = len(idx)

    def ex(lst):
        return ", ".join(f"{t/1000:.1f}" for t in lst[:5]) + (" ..." if len(lst) > 5 else "") + " ns"
    if np.any(np.diff(times) <= 0):
        warn("frame times are not in increasing order (a concatenated trajectory may contain repeated frames). "
             "Fix it with gmx trjcat using -settime; the first/second half comparison would be wrong.")
    elif len(times) > 2 and not np.allclose(np.diff(times), np.diff(times)[0], rtol=1e-3, atol=1e-6):
        warn("the time interval between frames is not constant; occupancy percentages are per frame count, not per time.")
    if times[0] < begin_ns - 1e-6 or (end_ns is not None and times[-1] > end_ns + 1e-6):
        warn(f"the selected frames reach outside the requested time range ({times[0]:.2f}-{times[-1]:.2f} ns).")
    if broken_l:
        warn(f"the ligand is broken by PBC in {len(broken_l)}/{n} frames (bond > 2.5 A): {ex(broken_l)}. "
             "Interactions are computed wrongly in these frames; correct the trajectory again with -pbc mol/whole.")
    if broken_p:
        warn(f"pocket residues are broken by PBC in {len(broken_p)}/{n} frames: {ex(broken_p)}. "
             "Correct the trajectory again with -pbc mol/whole.")
    if nocontact:
        warn(f"in {len(nocontact)}/{n} frames the ligand heavy atom closest to the protein is farther than 5 A: {ex(nocontact)}. "
             "Either the ligand came off or it is in another box image (PBC). These frames lower the occupancies; "
             "view the trajectory to confirm which it is.")
    if outside:
        warn(f"in {len(outside)}/{n} frames the ligand touches residues outside the initial {len(prot.residues)}-residue pocket "
             f"selection: {ex(outside)}. These contacts were not counted; increase the --cutoff value.")
    if n < 100:
        warn(f"only {n} frames are being analysed; the percentages will be coarse. Decrease the --step value.")
    return times, {"broken_ligand": len(broken_l), "broken_protein": len(broken_p),
                   "no_contact": len(nocontact), "outside_pocket": len(outside)}


# --------------------------------------------------------------------------------------
# Docked pose: placing it into the MD topology
# --------------------------------------------------------------------------------------
def kabsch(P, Q):
    """Rotation that takes P onto Q: x' = (x - Pc) @ R.T + Qc"""
    Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0])
    return Vt.T @ D @ U.T, Pc, Qc


def kabsch_batch(P, Q):
    """For K frames at once: P (K,n,3) -> Q (n,3). x' = R @ (x - Pc) + Qc"""
    Pc, Qc = P.mean(axis=1), Q.mean(axis=0)
    H = np.einsum("kni,nj->kij", P - Pc[:, None, :], Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    V, Ut = np.transpose(Vt, (0, 2, 1)), np.transpose(U, (0, 2, 1))
    D = np.tile(np.eye(3), (len(P), 1, 1))
    D[:, 2, 2] = np.where(np.linalg.det(V @ Ut) < 0, -1.0, 1.0)
    return V @ D @ Ut, Pc, Qc


def reference_stack(u, idx, k=25):
    """At most k frames spread over the analysis range, for the hydrogen geometry; the first one is the first analysed frame."""
    pick = sorted(set(np.linspace(0, len(idx) - 1, min(k, len(idx))).round().astype(int)))
    st = np.empty((len(pick), len(u.atoms), 3), dtype=np.float32)
    for j, i in enumerate(pick):
        st[j] = u.trajectory[idx[i]].positions
    u.trajectory[idx[0]]
    return st


def load_docked(path):
    try:
        d = mda.Universe(path)
    except Exception as e:
        die(f"--docked file could not be read: {e}")
    if len(d.trajectory) > 1:
        warn(f"the --docked file holds {len(d.trajectory)} models; only the first one was used. "
             "If the pose you gave to PLIP is another model, write that one to a separate file.")
    return d


def docked_elements(d):
    ok = hasattr(d.atoms, "elements") and all(str(e).strip() for e in d.atoms.elements)
    if not ok:
        warn("the element column of the --docked file is empty; elements were guessed from the atom names "
             "(e.g. 'CL1' may be taken for chlorine, 'CA' for calcium). If the ligand mapping fails, fill in the element column.")
        d.guess_TopologyAttrs(to_guess=["elements"], force_guess=["elements"])
    return np.array([str(e).strip().capitalize() for e in d.atoms.elements], dtype=object)


def docked_selection(d, a, lig_names, d_el):
    dprot = d.select_atoms("protein")
    if len(dprot) == 0:
        die("no protein found in the --docked file. This file must be a complex containing protein + ligand.")
    if a.docked_ligand_sel:
        dlig = d.select_atoms(a.docked_ligand_sel)
        if len(dlig) == 0:
            die(f"the --docked-ligand-sel '{a.docked_ligand_sel}' selection is empty.")
    else:
        dlig = d.select_atoms("not protein and resname " + " ".join(sorted(lig_names)))
        if len(dlig) == 0:
            cands = [r for r in d.select_atoms("not protein").residues
                     if r.resname.strip().upper() not in SOLVENT_ION and np.sum(d_el[r.atoms.indices] != "H") >= 5]
            if len(cands) == 1:
                dlig = cands[0].atoms
                info(f"Ligand in the docked file: {cands[0].resname} {cands[0].resid} (name differs from the MD one, single candidate)")
            else:
                die("no ligand found in the --docked file, or there is more than one candidate: "
                    + (", ".join(f"{r.resname} {r.resid}" for r in cands) or "no candidate")
                    + ". Select it with --docked-ligand-sel (e.g. --docked-ligand-sel 'resname UNL').")
    if len(dlig & dprot):
        die("the docked ligand selection contains protein atoms.")
    if dlig.residues.n_residues > 1:
        die("the docked ligand selection contains more than one residue: "
            + ", ".join(f"{r.resname} {r.resid}" for r in dlig.residues[:6])
            + ". Select a single ligand with --docked-ligand-sel.")
    return dprot, dlig


def neighbor_lists(u, sel):
    if not hasattr(u.atoms, "bonds"):
        try:
            sel.guess_bonds()
        except Exception as e:
            die(f"the topology has no bond information and it could not be guessed ({e}). Use a .tpr for the mapping mode.")
    nbr = collections.defaultdict(list)
    for i, j in sel.intra_bonds.indices:
        nbr[int(i)].append(int(j))
        nbr[int(j)].append(int(i))
    return nbr


def align_residues(md_res, dk_res):
    """Residue mapping independent of the numbers: alignment of the two sequences (residue names)."""
    a = [norm_res(r.resname) for r in md_res]
    b = [norm_res(r.resname) for r in dk_res]
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    pairs = []
    for blk in sm.get_matching_blocks():
        if blk.size >= min(3, len(a), len(b)):   # do not take sporadic accidental matches
            pairs += [(blk.a + k, blk.b + k) for k in range(blk.size)]
    return pairs


def map_ligand(lig, lm, dlig, d_el, dpos, dk_children, ref_sup):
    """MD ligand heavy atom -> docked atom. Based on the bond graph, not on atom names."""
    md_local = [at.GetIdx() for at in lm.GetAtoms() if at.GetAtomicNum() > 1]
    md_global = [int(lig.indices[lm.GetAtomWithIdx(i).GetIntProp("_MDAnalysis_index")]) for i in md_local]
    pos = {i: k for k, i in enumerate(md_local)}
    md_nh = [sum(1 for nb in lm.GetAtomWithIdx(i).GetNeighbors() if nb.GetAtomicNum() == 1) for i in md_local]
    q = Chem.RWMol()
    for i in md_local:
        q.AddAtom(Chem.Atom(lm.GetAtomWithIdx(i).GetAtomicNum()))
    for b in lm.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in pos and j in pos:
            q.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)

    dk_heavy = [int(i) for i in dlig.indices if d_el[i] != "H"]
    f_md = collections.Counter(a.GetSymbol() for a in q.GetAtoms())
    f_dk = collections.Counter(d_el[i] for i in dk_heavy)
    if f_md != f_dk:
        def fmt(c):
            return " ".join(f"{k}{v}" for k, v in sorted(c.items()))
        die(f"the docked ligand is not the same molecule as the MD ligand (heavy atoms: MD {fmt(f_md)}; docked {fmt(f_dk)}). "
            "The element column may be empty/wrong, or --docked-ligand-sel selects another molecule.")
    t = Chem.RWMol()
    try:
        for i in dk_heavy:
            t.AddAtom(Chem.Atom(str(d_el[i])))
    except Exception as e:
        die(f"unrecognised element in the docked ligand ({e}).")
    conf = Chem.Conformer(len(dk_heavy))
    for k, i in enumerate(dk_heavy):
        conf.SetAtomPosition(k, [float(x) for x in dpos[i]])
    t.AddConformer(conf)
    rdDetermineBonds.DetermineConnectivity(t)
    for m in (q, t):
        m.UpdatePropertyCache(strict=False)
    matches = t.GetSubstructMatches(q.GetMol(), uniquify=False, maxMatches=5000) \
        if t.GetNumBonds() == q.GetNumBonds() else ()
    if not matches:
        die(f"the bond graph of the docked ligand does not match the MD ligand ({q.GetNumBonds()} heavy atom bonds in MD, "
            f"{t.GetNumBonds()} bonds from the docked coordinates). The docked ligand may be a different molecule/tautomer "
            "or its coordinates may be broken.")
    has_h = any(dk_children.get(i) for i in dk_heavy)
    polar = [k for k, i in enumerate(md_local) if lm.GetAtomWithIdx(i).GetSymbol() in ("N", "O", "S")]
    ref = ref_sup(md_global)
    best, best_key = None, None
    for m in matches:
        hm = sum(abs(md_nh[k] - len(dk_children.get(dk_heavy[m[k]], ()))) for k in polar) if has_h else 0
        rms = float(np.sqrt(np.mean(np.sum((ref - dpos[[dk_heavy[x] for x in m]]) ** 2, axis=1))))
        key = (hm, rms)
        if best_key is None or key < best_key:
            best, best_key = m, key
    if has_h and best_key[0]:
        warn(f"the ligand hydrogens in the docked file disagree with the MD protonation at {best_key[0]} polar atoms "
             "(different tautomer/protonation). At these atoms the MD protonation was used instead of the docked hydrogens.")
    return {md_global[k]: dk_heavy[best[k]] for k in range(len(md_local))}, len(matches)


def map_docked(u, d, a, prot_all, lig, tab, chem, ref_xyz, stack, xyz, el, out):
    """Mapping mode: carries the docked heavy atom coordinates onto the MD topology and builds the missing hydrogens."""
    is_h = el == "H"
    d_el = docked_elements(d)
    d_h = d_el == "H"
    dpos = d.atoms.positions.astype(float)
    lig_names = {str(x).strip().upper() for x in lig.residues.resnames}
    dprot, dlig = docked_selection(d, a, lig_names, d_el)
    sel = prot_all | lig
    nbr = neighbor_lists(u, sel)
    names_md = np.array([str(x) for x in u.atoms.names], dtype=object)
    names_dk = np.array([str(x) for x in d.atoms.names], dtype=object)

    # 1) protein residues and their heavy atoms
    md_res, dk_res = list(prot_all.residues), list(dprot.residues)
    pairs = align_residues(md_res, dk_res)
    if len(pairs) < 0.5 * min(len(md_res), len(dk_res)):
        die(f"the protein in the docked file could not be aligned with the MD protein (of {len(md_res)} / {len(dk_res)} residues only "
            f"{len(pairs)} matched). Is it the same protein? Is the chain order the same?")
    heavy = {}
    missing = collections.defaultdict(list)
    for i, j in pairs:
        mr, dr = md_res[i], dk_res[j]
        rn = norm_res(mr.resname)
        byname = {}
        for k in dr.atoms.indices:
            if not d_h[k]:
                byname.setdefault(canon_atom(rn, names_dk[k]), int(k))
        for k in mr.atoms.indices:
            if is_h[k]:
                continue
            m = byname.get(canon_atom(rn, names_md[k]))
            if m is None:
                missing[int(mr.resindex)].append(names_md[k])
            else:
                heavy[int(k)] = m
        out["resmap"][(int(dr.resid), res_chain(dr))] = int(mr.resindex)
    n_res_unmatched = len(md_res) - len(pairs)

    # 2) superpose the MD reference frame onto the docked frame (only to break ties in the ligand mapping and for the RMSD)
    dlig_heavy = [int(i) for i in dlig.indices if not d_h[i]]
    cen = dpos[dlig_heavy].mean(axis=0)
    ca = [(k, m) for k, m in heavy.items() if names_md[k].strip() == "CA"]
    near = [(k, m) for k, m in ca if np.linalg.norm(dpos[m] - cen) <= 15.0]
    use = near if len(near) >= 4 else ca
    if len(use) < 3:
        die("not enough CA atoms matched to superpose the docked and the MD structure.")
    R, Pc, Qc = kabsch(ref_xyz[[k for k, _ in use]], dpos[[m for _, m in use]])

    def ref_sup(idx):
        return (ref_xyz[idx] - Pc) @ R.T + Qc

    # 3) the heavy atoms the hydrogens in the docked file are bonded to
    both = (dprot | dlig).indices
    h_idx, hv_idx = both[d_h[both]], both[~d_h[both]]
    children = collections.defaultdict(list)
    if len(h_idx):
        pr, dist = capped_distance(dpos[h_idx], dpos[hv_idx], 1.4, return_distances=True)
        nearest = {}
        for (i, j), dd in zip(pr, dist):
            if i not in nearest or dd < nearest[i][1]:
                nearest[i] = (j, dd)
        for i, (j, _) in nearest.items():
            children[int(hv_idx[j])].append(int(h_idx[i]))

    # 4) ligand heavy atoms
    lig_map, n_sym = map_ligand(lig, chem["lm"], dlig, d_el, dpos, children, ref_sup)
    heavy.update(lig_map)
    for k, m in heavy.items():
        xyz[k] = dpos[m]

    # 5) validate the mapping with bond lengths
    bad_res = set()
    lig_set = set(int(i) for i in lig.indices)
    for k in list(heavy):
        for nb in nbr[k]:
            if nb > k and nb in heavy:
                if abs(np.linalg.norm(xyz[k] - xyz[nb]) - np.linalg.norm(ref_xyz[k] - ref_xyz[nb])) > 0.5:
                    if k in lig_set or nb in lig_set:
                        die(f"inconsistent ligand mapping: the {names_md[k]}-{names_md[nb]} bond is "
                            f"{np.linalg.norm(xyz[k] - xyz[nb]):.2f} A in the docked coordinates. The geometry of the docked ligand may be broken.")
                    bad_res.update((int(u.atoms[k].resindex), int(u.atoms[nb].resindex)))
    if bad_res:
        warn(f"in {len(bad_res)} protein residues the docked bond lengths differ from the MD ones by > 0.5 A (chain break, "
             "missing neighbouring residue or wrong mapping): "
             + ", ".join(tab.loc[r, "label"] for r in sorted(bad_res)[:10]) + ". These residues were not evaluated in the docked pose.")
        for r in bad_res:
            xyz[u.residues[r].atoms.indices] = np.nan

    # 6) hydrogens: from the file if it holds the same number, otherwise from the local MD geometry.
    #    Non-rotatable hydrogens (amide N-H, ring C-H/N-H, CH2 ...) are built from the AVERAGE of the reference frames:
    #    the thermal deviation of a single frame is not carried over and the result does not depend on the first frame chosen.
    n_file = n_built = n_badfit = 0
    rot_groups = []
    for A in sel.indices:
        A = int(A)
        if is_h[A] or not np.isfinite(xyz[A, 0]):
            continue
        hs = [x for x in nbr[A] if is_h[x]]
        if not hs:
            continue
        dk_hs = children.get(heavy[A], [])
        if len(dk_hs) == len(hs):
            xyz[hs] = dpos[dk_hs]
            n_file += len(hs)
            continue
        hv = [x for x in nbr[A] if not is_h[x] and np.isfinite(xyz[x, 0])]
        anchors = [A] + hv
        if len(anchors) < 3:
            for p in list(anchors[1:]):
                anchors += [x for x in nbr[p] if not is_h[x] and x not in anchors and np.isfinite(xyz[x, 0])]
        Pk, Q = stack[:, anchors, :].astype(float), xyz[anchors]
        Hk = stack[:, hs, :].astype(float)
        if len(anchors) == 1:
            new = Hk - Pk[:, :1, :] + Q[0]
            good = np.ones(len(stack), dtype=bool)
        else:
            Rk, Pb, Qb = kabsch_batch(Pk, Q)          # (not to be confused with the R/Pc/Qc used by ref_sup)
            fit = np.einsum("kij,knj->kni", Rk, Pk - Pb[:, None, :]) + Qb
            good = np.sqrt(np.mean(np.sum((fit - Q) ** 2, axis=-1), axis=-1)) <= 0.3
            new = np.einsum("kij,knj->kni", Rk, Hk - Pb[:, None, :]) + Qb + (Q[0] - fit[:, 0])[:, None, :]
        if not good.any():
            n_badfit += 1
            good[0] = True
        v = (new - xyz[A])[good]                      # (frame, nH, 3): vectors from A to the hydrogens
        blen = np.linalg.norm(v, axis=-1).mean(axis=0)
        planar_nh2 = False
        if el[A] == "N" and len(hv) == 1 and len(hs) == 2:
            a0, h1, h2 = (stack[:, x, :].astype(float) - stack[:, A, :] for x in (hv[0], hs[0], hs[1]))

            def ang(x, y):
                c = np.sum(x * y, axis=-1) / (np.linalg.norm(x, axis=-1) * np.linalg.norm(y, axis=-1))
                return np.degrees(np.arccos(np.clip(c, -1, 1)))
            planar_nh2 = float(np.mean(ang(a0, h1) + ang(a0, h2) + ang(h1, h2))) >= 345.0
            if planar_nh2:                                # bring frames rotated by 180 degrees into the same order as the first frame
                swap = (np.linalg.norm(v - v[0], axis=-1).sum(axis=-1)
                        > np.linalg.norm(v[:, ::-1] - v[0], axis=-1).sum(axis=-1))
                v[swap] = v[swap][:, ::-1]
        if len(hv) >= 2 or planar_nh2:
            vm = v.mean(axis=0)
            nrm = np.linalg.norm(vm, axis=-1)
            vm = v[0] if np.any(nrm < 0.5) else vm / nrm[:, None] * blen[:, None]
        else:
            vm = v[0]
            if len(hv) == 1 and ((el[A] in ("O", "S") and len(hs) == 1) or (el[A] == "N" and len(hs) in (2, 3))):
                rot_groups.append((A, hv[0], hs))        # freely rotating polar hydrogens: -OH, -SH, -NH3+, sp3 -NH2
        xyz[hs] = xyz[A] + vm
        n_built += len(hs)
    if n_badfit:
        warn(f"at {n_badfit} atoms the docked local geometry differs markedly from the MD one (in no reference frame is the fit < 0.3 A"
             "); the hydrogens built for these atoms are approximate. Make sure there is no broken molecule (PBC) in the trajectory.")

    info(f"Docked pose: MAPPING mode ({a.docked})")
    info(f"  protein: {len(pairs)}/{len(md_res)} MD residues matched by sequence alignment"
         + (f"; {n_res_unmatched} MD residues are absent from or different in the docked file" if n_res_unmatched else ""))
    if missing:
        ex = [f"{tab.loc[r, 'label']} ({','.join(v)})" for r, v in list(missing.items())[:6]]
        info(f"  {len(missing)} residues have heavy atoms that are absent from the docked file: " + "; ".join(ex)
             + (" ..." if len(missing) > 6 else ""))
    info(f"  ligand: {len(lig_map)} heavy atoms matched by the bond graph"
         + (f" (chosen among {n_sym} equivalent mappings)" if n_sym > 1 else ""))
    info(f"  hydrogens: {n_file} taken from the docked file, {n_built} built from the local MD geometry "
         f"({len(stack)} reference frames)")
    out["mode"] = "matching"
    out["rot_groups"] = rot_groups
    out["n_built"] = n_built
    lig_heavy = [k for k in lig_map]
    out["lig_rmsd"] = float(np.sqrt(np.mean(np.sum((ref_sup(lig_heavy) - xyz[lig_heavy]) ** 2, axis=1))))
    return out


def best_rotamer(xyz, A, P, hs, b):
    """Rotates the hydrogens bonded to A around the P-A axis and finds the position that gives the best A-H...b angle to acceptor b."""
    axis = xyz[A] - xyz[P]
    axis /= np.linalg.norm(axis)
    v0 = xyz[hs] - xyz[A]
    best_score, best_pos = -1.0, xyz[hs].copy()
    for th in range(0, 360, 10):
        c, s = np.cos(np.deg2rad(th)), np.sin(np.deg2rad(th))
        H = xyz[A] + v0 * c + np.cross(axis, v0) * s + np.outer(v0 @ axis, axis) * (1 - c)
        ha, hb = xyz[A] - H, b - H
        cosang = np.sum(ha * hb, axis=1) / (np.linalg.norm(ha, axis=1) * np.linalg.norm(hb, axis=1))
        score = float(np.degrees(np.arccos(np.clip(cosang, -1, 1))).max())
        if score > best_score + 1e-6:
            best_score, best_pos = score, H
    return best_pos


def prepare_docked(u, a, prot_all, lig, tab, chem, crit_list, idx):
    """Places the docked pose into the MD topology and computes the ProLIF fingerprint."""
    d = load_docked(a.docked)
    ref_xyz = u.atoms.positions.astype(float).copy()       # first analysed frame
    xyz = np.full((len(u.atoms), 3), np.nan)
    el = np.array([str(e).strip().capitalize() for e in u.atoms.elements], dtype=object)
    is_h = el == "H"
    sel = prot_all | lig
    out = {"resmap": {}, "rot_groups": [], "n_built": 0, "lig_rmsd": None, "n_scanned": 0, "path": a.docked}

    # one-to-one mode only if the atom names are COMPLETELY identical and the ligand bond lengths agree (otherwise mapping)
    ag = None
    for cand in (u.atoms, sel):
        if len(cand) == d.atoms.n_atoms and np.array_equal(np.char.strip(d.atoms.names.astype(str)),
                                                           np.char.strip(cand.names.astype(str))):
            trial = np.full((len(u.atoms), 3), np.nan)
            trial[cand.indices] = d.atoms.positions
            ok = True
            if hasattr(u.atoms, "bonds") and len(lig.intra_bonds):
                bi = lig.intra_bonds.indices
                dd = np.linalg.norm(trial[bi[:, 0]] - trial[bi[:, 1]], axis=1)
                dr = np.linalg.norm(ref_xyz[bi[:, 0]] - ref_xyz[bi[:, 1]], axis=1)
                ok = bool(np.all(np.abs(dd - dr) <= 0.5))
            if ok:
                ag, xyz = cand, trial
                break
    if ag is not None:
        out["mode"] = "one_to_one"
        if d.residues.n_residues == ag.residues.n_residues:
            for dr, mr in zip(d.residues, ag.residues):
                if tab.loc[mr.resindex, "protein"]:
                    out["resmap"][(int(dr.resid), res_chain(dr))] = int(mr.resindex)
        info(f"Docked pose: ONE-TO-ONE mode ({a.docked}): the atoms are identical to the MD "
             + ("system" if ag is u.atoms else "protein+ligand selection")
             + "; coordinates and hydrogens were taken from the file as they are")
    else:
        map_docked(u, d, a, prot_all, lig, tab, chem, ref_xyz, reference_stack(u, idx), xyz, el, out)

    if not np.all(np.isfinite(xyz[lig.indices])):
        die("docked coordinates could not be assigned to some atoms of the ligand.")

    # pocket evaluable in the docked pose: residues whose atoms are all placed and that lie within --cutoff of the ligand
    p_idx = prot_all.indices
    finite = np.isfinite(xyz[p_idx]).all(axis=1)
    resix = prot_all.resindices
    lig_heavy = lig.indices[~is_h[lig.indices]]
    dmin = np.full(len(p_idx), np.inf)
    dmin[finite] = distance_array(xyz[p_idx][finite], xyz[lig_heavy]).min(axis=1)
    per = pd.DataFrame({"res": resix, "ok": finite, "d": dmin}).groupby("res").agg(ok=("ok", "all"), d=("d", "min"))
    eval_res = set(per.index[per["ok"] & (per["d"] <= a.cutoff)])
    known_far = set(per.index[per["ok"] & (per["d"] > a.cutoff)])
    partial_near = sorted(per.index[~per["ok"] & (per["d"] <= 8.0)])
    out["known_res"] = eval_res | known_far
    if not eval_res:
        die("no protein residue around the ligand can be evaluated in the docked pose.")
    if float(per["d"].min()) > 5.0:
        warn(f"in the docked pose the ligand heavy atom closest to the protein is {float(per['d'].min()):.1f} A away; "
             "the ligand in the file does not look as if it were in the pocket of this protein.")
    if partial_near:
        warn(f"in the docked pose {len(partial_near)} residues within 8 A of the ligand were NOT EVALUATED because of missing atoms"
             ": " + ", ".join(tab.loc[r, "label"] for r in partial_near[:12])
             + ". The docked column of these residues is written as 'unknown' (unknown). If these residues are missing from the docking receptor, "
             "PLIP will have seen them as missing too.")
    if out["mode"] == "matching":
        near_ok = per.index[per["ok"] & (per["d"] <= 8.0)]
        info(f"  {len(near_ok)} residues within 8 A of the ligand matched completely, {len(partial_near)} residues could not be matched")
        info(f"  ligand heavy atom RMSD between the docked pose and the first analysed MD frame: {out['lig_rmsd']:.2f} A "
             "(superposed on the pocket CA atoms)")

    usable = np.zeros(len(u.atoms), dtype=bool)
    usable[lig.indices] = True
    usable[p_idx[np.isin(resix, list(eval_res))]] = True
    prot_d = u.atoms[p_idx[np.isin(resix, list(eval_res))]]
    lig_set = set(int(i) for i in lig.indices)

    def place(x):
        u.atoms.positions = np.where(np.isfinite(x), x, ref_xyz).astype(np.float32)

    place(xyz)
    pm_d = plf.Molecule.from_mda(prot_d)
    if len(pm_d.residues) != prot_d.residues.n_residues:
        die("residues with the same label merged in the docked pocket selection; the topology must carry chain information.")
    lab_d = residue_label_map(u, prot_d, pm_d)

    # Freely rotating polar hydrogens whose orientation is not defined in the file (rebuilt): for every nearby acceptor
    # the rotamer best suited to that acceptor is tried separately; an interaction seen in any of them counts as present in docked.
    variants, scanned = [], []
    if out["rot_groups"] and not a.oh_fixed:
        lm = chem["lm"]
        acc_lig = np.array([int(lig.indices[lm.GetAtomWithIdx(m[0]).GetIntProp("_MDAnalysis_index")])
                            for m in lm.GetSubstructMatches(_I.HBAcceptor().lig_pattern)], dtype=int)
        acc_prot = np.array([int(prot_d.indices[pm_d.GetAtomWithIdx(m[0]).GetIntProp("_MDAnalysis_index")])
                             for m in pm_d.GetSubstructMatches(_I.HBDonor().prot_pattern)], dtype=int)
        opts = []
        for A, P, hs in out["rot_groups"]:
            partners = acc_prot if A in lig_set else acc_lig
            if not usable[A] or not len(partners):
                continue
            dist = np.linalg.norm(xyz[partners] - xyz[A], axis=1)
            near = partners[dist <= 4.1][np.argsort(dist[dist <= 4.1])]
            if len(near):
                opts.append((A, hs, [best_rotamer(xyz, A, P, hs, xyz[b]) for b in near]))
        for k in range(max((len(o[2]) for o in opts), default=0)):
            x = xyz.copy()
            for A, hs, pos in opts:
                x[hs] = pos[min(k, len(pos) - 1)]
            variants.append(x)
        scanned = [A for A, _, _ in opts]
        out["n_scanned"] = len(scanned)
        if scanned:
            names = [f"{'ligand' if A in lig_set else tab.loc[u.atoms[A].resindex, 'label']} {u.atoms[A].name}" for A in scanned]
            info(f"  rotamer scan: hydrogen orientations were tried for {len(scanned)} -OH/-SH/-NH3+/-NH2 groups having an acceptor within 4.1 A of the ligand/protein "
                 f"({len(variants)} extra states): {', '.join(names[:12])}"
                 + (" ..." if len(names) > 12 else ""))

    fp = plf.Fingerprint(crit_list, vicinity_cutoff=7.0)
    seen = {}

    def evaluate(x, base):
        place(x)
        lmol, pmol = plf.Molecule.from_mda(lig), plf.Molecule.from_mda(prot_d)
        for (_, pres), inter in fp.generate(lmol, pmol, metadata=True).items():
            ri = lab_d[str(pres)]
            for kind, metas in inter.items():
                crit = "plip" if kind.endswith("PLIP") else "prolif"
                key = (ri, kind[:-4] if crit == "plip" else kind, crit)
                e = seen.setdefault(key, {"base": False, "pairs": set()})
                e["base"] |= base
                if key[1] in ("HBDonor", "HBAcceptor"):
                    for m in metas:
                        li = [i for i in m["parent_indices"]["ligand"] if lmol.GetAtomWithIdx(i).GetAtomicNum() > 1]
                        pi = [i for i in m["parent_indices"]["protein"] if pmol.GetAtomWithIdx(i).GetAtomicNum() > 1]
                        e["pairs"].add((int(lig.indices[lmol.GetAtomWithIdx(li[0]).GetIntProp("_MDAnalysis_index")]),
                                        int(prot_d.indices[pmol.GetAtomWithIdx(pi[0]).GetIntProp("_MDAnalysis_index")])))

    evaluate(xyz, True)
    for x in variants:
        evaluate(x, False)
    out["seen"] = seen
    # H-bond in both directions between the same two heavy atoms: hydroxyl-hydroxyl pair, direction undefined in the docked pose
    out["ambig"] = {(r, c) for (r, t, c), e in seen.items()
                    if t == "HBDonor" and (r, "HBAcceptor", c) in seen and e["pairs"] & seen[(r, "HBAcceptor", c)]["pairs"]}
    added = sorted({f"{tab.loc[r, 'label']} {t}" for (r, t, c), e in seen.items() if not e["base"]})
    if added:
        info("  docked interactions seen only in the rotamer scan: " + ", ".join(added))

    place(variants[0] if variants else xyz)
    path = f"{a.out}_docked_md_topology.pdb"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        (prot_d | lig).write(path)
    out["pdb"] = path
    for crit in ("prolif", "plip"):
        if any(c.endswith("PLIP") == (crit == "plip") for c in crit_list):
            info(f"  {sum(1 for k in seen if k[2] == crit)} interactions in the docked pose ('{crit}' criteria)")
    return out


# --------------------------------------------------------------------------------------
# Fingerprint
# --------------------------------------------------------------------------------------
def interaction_list(criteria):
    out = []
    if criteria in ("both", "plip"):
        out += [t + "PLIP" for t in BASE_TYPES]
    if criteria in ("both", "prolif"):
        out += list(BASE_TYPES)
    return out


def run_fingerprint(traj, lig, prot, crit_list, jobs, label2res, n_expected):
    fp = plf.Fingerprint(crit_list, vicinity_cutoff=7.0)
    fp.run(traj, lig, prot, n_jobs=jobs, progress=False)
    df = fp.to_dataframe()
    if df.empty:
        die("no interaction found in the MD at all. Check the ligand selection and the PBC correction.")
    if len(df) != n_expected:
        die(f"{n_expected} frames were requested, {len(df)} frames were processed. Try again with --jobs 1.")
    df = df.T.groupby(level=["protein", "interaction"]).any().T.astype(bool)
    cols = []
    for lab, kind in df.columns:
        if str(lab) not in label2res:
            die(f"ProLIF label '{lab}' is not in the residue table (unexpected situation).")
        crit = "plip" if kind.endswith("PLIP") else "prolif"
        cols.append((label2res[str(lab)], kind[:-4] if crit == "plip" else kind, crit))
    df.columns = pd.MultiIndex.from_tuples(cols, names=["resindex", "type", "criterion"])
    return df


def occupancy_table(df, tab, crits, primary, extra_keys):
    n = len(df)
    half = n // 2
    keys = sorted({(r, t) for r, t, _ in df.columns} | set(extra_keys))
    rows = []
    for r, t in keys:
        row = {"resindex": r, "residue": tab.loc[r, "label"], "residue_name": tab.loc[r, "resname"],
               "residue_no": int(tab.loc[r, "pdb_no"]), "chain": tab.loc[r, "chain"], "interaction": t}
        for crit in crits:
            row[f"occupancy_{crit}_%"] = 100.0 * df[(r, t, crit)].mean() if (r, t, crit) in df.columns else 0.0
        col = df[(r, t, primary)] if (r, t, primary) in df.columns else pd.Series(np.zeros(n, dtype=bool))
        row["first_half_%"] = 100.0 * col.iloc[:half].mean() if half else np.nan
        row["second_half_%"] = 100.0 * col.iloc[half:].mean()
        rows.append(row)
    occ = pd.DataFrame(rows)
    return occ.sort_values(f"occupancy_{primary}_%", ascending=False).reset_index(drop=True)


def add_docked_columns(occ, dock, crits, primary, threshold):
    pcol = f"occupancy_{primary}_%"
    seen, ambig = dock["seen"], dock["ambig"]
    for crit in crits:
        occ[f"docked_{crit}"] = ["unknown" if r not in dock["known_res"]
                                 else ("yes" if (r, t, crit) in seen else "no")
                                 for r, t in zip(occ["resindex"], occ["interaction"])]
    occ_of = {(r, t): o for r, t, o in zip(occ["resindex"], occ["interaction"], occ[pcol])}
    HB = ("HBDonor", "HBAcceptor")
    status, notes = [], []
    other = [c for c in crits if c != primary]
    for r, t, o, dk in zip(occ["resindex"], occ["interaction"], occ[pcol], occ[f"docked_{primary}"]):
        note = []
        if t in HB and (r, primary) in ambig:
            o = max(occ_of.get((r, x), 0.0) for x in HB)
            note.append("H-bond between the hydroxyls of the ligand and the residue: direction undefined in the docked pose (two rows, one bond); "
                        "the status follows whichever of the two directions has the higher MD occupancy")
        elif dk == "yes" and not seen[(r, t, primary)]["base"]:
            note.append("hydrogen orientation undefined in the docked pose: counted as present assuming a suitable rotamer")
        if dk == "unknown":
            st = "docked'da degerlendirilemedi"
        elif dk == "yes":
            st = "conserved" if o >= threshold else ("weak/transient" if o >= 10 else "lost")
        else:
            st = "new in MD" if o >= threshold else ("transient in MD" if o >= 10 else "")
        if other and dk != "unknown":
            odk = "yes" if (r, t, other[0]) in seen else "no"
            if odk != dk:
                note.append(f"present in the docked pose only with the '{primary if dk == 'yes' else other[0]}' criteria")
        status.append(st)
        notes.append("; ".join(note))
    occ["status"] = status
    occ["note"] = notes
    return occ


def docked_similarity(df, dock, primary):
    """For every frame: the maintained fraction of the docked interactions and the Tanimoto similarity (primary criterion).
    Hydroxyl-hydroxyl H-bonds with an undefined direction count as a single interaction."""
    def k(r, t):
        return (r, "HB") if (t in ("HBDonor", "HBAcceptor") and (r, primary) in dock["ambig"]) else (r, t)
    dk = {k(r, t) for r, t, c in dock["seen"] if c == primary}
    merged = collections.OrderedDict()
    for r, t, c in df.columns:
        if c == primary:
            col = df[(r, t, c)].to_numpy()
            merged[k(r, t)] = merged[k(r, t)] | col if k(r, t) in merged else col
    if not merged:
        return None, None, len(dk)
    arr = np.column_stack(list(merged.values()))
    in_d = np.array([key in dk for key in merged])
    inter = arr[:, in_d].sum(axis=1)
    union = arr.sum(axis=1) + len(dk) - inter
    tan = np.where(union > 0, inter / np.maximum(union, 1), np.nan)
    rec = inter / len(dk) if dk else np.full(len(arr), np.nan)
    return rec, tan, len(dk)


# --------------------------------------------------------------------------------------
# PLIP (optional cross-check)
# --------------------------------------------------------------------------------------
def read_plip(xml_path, want, lig_names):
    root = ET.parse(xml_path).getroot()
    sites = []
    for s in root.findall(".//bindingsite"):
        ident = {c.tag: (c.text or "").strip() for c in s.find("identifiers")} if s.find("identifiers") is not None else {}
        inter = []
        for el in s.iter():
            if el.tag in PLIP_MAP and el.find("resnr") is not None:
                inter.append(el)
        sites.append({"hetid": ident.get("hetid", ""), "chain": ident.get("chain", ""),
                      "position": ident.get("position", ""), "smiles": ident.get("smiles", ""), "inter": inter})
    if not sites:
        die("no <bindingsite> in the PLIP XML file. Is this the right file (report.xml)?")

    def tag(s):
        return f"{s['hetid']}:{s['chain']}:{s['position']}"
    fake = [s for s in sites if norm_res(s["hetid"]) in STD_AA or s["hetid"].upper() in ("ACE", "NME", "NMA", "NH2")]
    if fake:
        cnt = collections.Counter(s["hetid"] for s in fake)
        warn("PLIP " + ", ".join(f"{v} x {k}" for k, v in cnt.items()) + " taken as LIGAND (non-standard name). "
             "These residues were not evaluated as protein by PLIP; the ligand's interactions with them are ABSENT from the PLIP report.")
    if want:
        parts = want.split(":")
        pick = [s for s in sites if s["hetid"] == parts[0]
                and (len(parts) < 2 or s["chain"] == parts[1]) and (len(parts) < 3 or s["position"] == parts[2])]
    else:
        pick = [s for s in sites if s["hetid"].upper() in lig_names]
        if not pick:
            real = [s for s in sites if s not in fake and s["inter"]]
            if len(real) == 1:
                pick = real
                info(f"the ligand name in PLIP differs from the MD one ({real[0]['hetid']}); it was selected as the only candidate")
    if len(pick) != 1:
        die(("no binding site in the PLIP report matches the selection." if not pick else
             f"{len(pick)} binding sites in the PLIP report match the selection.")
            + " Select one with --plip-hetid. Those in the report: " + ", ".join(f"{tag(s)} ({len(s['inter'])} interactions)" for s in sites))
    site = pick[0]
    found = []
    for el in site["inter"]:
        def flag(name):
            return (el.findtext(name) or "").strip().lower()
        kinds = list(PLIP_MAP[el.tag])
        if el.tag == "hydrogen_bond" and flag("protisdon"):
            kinds = ["HBAcceptor"] if flag("protisdon") == "true" else ["HBDonor"]
        elif el.tag == "salt_bridge" and flag("protispos"):
            kinds = ["Anionic"] if flag("protispos") == "true" else ["Cationic"]
        elif el.tag == "pi_cation_interaction" and flag("protcharged"):
            kinds = ["PiCation"] if flag("protcharged") == "true" else ["CationPi"]
        found.append({"no": int(el.findtext("resnr")), "name": (el.findtext("restype") or "").strip(),
                      "chain": (el.findtext("reschain") or "").strip(), "plip_type": el.tag, "types": tuple(kinds)})
    if not found:
        die(f"no interaction inside PLIP binding site {tag(site)}.")
    plip = pd.DataFrame(found).drop_duplicates().reset_index(drop=True)
    return plip, tag(site)


def plip_keys(plip, dock, tab):
    """Links the PLIP interactions to the MD residues via the residue numbers of the docked file."""
    resmap = dock["resmap"]
    by_no = collections.defaultdict(set)
    for (no, _), ri in resmap.items():
        by_no[no].add(ri)
    keys, skipped, miss = [], [], []
    for r in plip.itertuples():
        ri = resmap.get((r.no, r.chain))
        if ri is not None and norm_res(tab.loc[ri, "resname"]) != norm_res(r.name):
            ri = None
        if ri is None:
            c = [x for x in by_no.get(r.no, ()) if norm_res(tab.loc[x, "resname"]) == norm_res(r.name)]
            ri = c[0] if len(c) == 1 else None
        if ri is None:
            miss.append(f"{r.name}{r.no}{r.chain}")
        elif not r.types:
            skipped.append(f"{tab.loc[ri, 'label']} {r.plip_type}")
        else:
            keys.append((ri, r.types))
    if len(miss) > 0.1 * len(plip):
        warn(f"of the {len(plip)} interactions in the PLIP report, the residue of {len(miss)} could not be found in the --docked file with the same number "
             f"and name (e.g. {', '.join(miss[:5])}). The PLIP report does not look as if it had been produced from this docked file; "
             "the PLIP column was not added. Give the PDB you gave to PLIP as --docked.")
        return None
    if miss:
        warn("these PLIP residues did not match the docked file and did not enter the PLIP column: " + ", ".join(miss))
    if skipped:
        info("these water bridge/metal interactions of PLIP are not computed on the ProLIF side: " + "; ".join(skipped))
    return keys


# ======================================================================================
# PART 2: NUMBER BRIDGE AND PUBLICATION FIGURE (old residue_number_bridge.py versions 1-2)
# ======================================================================================

# -----------------------------------------------------------------------------
# amino acid names (including the Amber/CHARMM protonation variants)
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
    """Extracts chain -> [Res] from the CA atoms. Takes ATOM records and HETATM ones such as MSE."""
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
# chain selection + bridge construction
# -----------------------------------------------------------------------------
def best_chain_map(md_res, ref_chains, forced=None):
    """Selects whichever chain of the reference aligns best with the MD."""
    sa = "".join(r.one for r in md_res)
    best = None
    cands = [forced] if forced else sorted(ref_chains)
    for ch in cands:
        if ch not in ref_chains:
            sys.exit("ERROR: no chain '%s' in the reference. The existing ones: %s"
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


class Bridge(dict):
    """{md_no: (ref_no, ref_name, is_same_aa)}. chain: the MD chain the bridge was built on
    (None if the MD has a single chain: the chain letter is then ignored)."""
    chain = None


def bget(bridge, num, chain=None):
    """The counterpart of the residue from the bridge; None if it belongs to another chain."""
    if num is None or bridge is None:
        return None
    bc = getattr(bridge, "chain", None)
    if bc and chain and chain not in ("_", bc):
        return None
    return bridge.get(num)


ROW_RE = re.compile(r"^([A-Za-z]{2,4})(\d+)(?:\.([A-Za-z0-9]))?(?:~\d+)?$")


def row_residue(r):
    """From a table row: (residue name, MD number, chain). The residue_no / residue_name / chain
    columns are used if present, otherwise the 'residue' column in 'ARG212' or 'ARG212.A' format."""
    txt = str(r.get("residue") or "").strip()
    mt = ROW_RE.match(txt)
    num = None
    if str(r.get("residue_no") or "").strip():
        try:
            num = int(float(r["residue_no"]))
        except ValueError:
            num = None
    rn = str(r.get("residue_name") or "").strip().upper()
    ch = str(r.get("chain") or "").strip()
    if mt:
        rn = rn or mt.group(1).upper()
        if num is None:
            num = int(mt.group(2))
        ch = ch or (mt.group(3) or "")
    if not rn:
        rn = txt[:3].upper()
    return rn, num, ch


def make_labeler(bridge, style, short):
    """md_no + md_resname (+ chain) -> display label. Returns the MD label when there is no counterpart."""
    def lab(md_num, md_resname, md_chain=None):
        g = bget(bridge, md_num, md_chain)
        md_txt = _nm(md_resname, md_num, short)
        if getattr(bridge, "chain", None) and md_chain:   # multi-chain system: keep the chain
            md_txt += ".%s" % md_chain
        if not g:
            return md_txt
        ref_txt = _nm(g[1], g[0], short)
        if style == "ref":
            return ref_txt
        if style == "ref_md":
            return "%s (%s)" % (ref_txt, md_txt)
        return "%s (%s)" % (md_txt, ref_txt)
    lab.bridge = bridge
    return lab


HDR_RE = re.compile(r"^([A-Za-z]{2,4})(\d+)(?:\.([A-Za-z0-9]))?(?:~\d+)?\|(.+)$")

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
        rn, num, ch, rest = mt.group(1).upper(), int(mt.group(2)), mt.group(3), mt.group(4)
        txt = lab(num, rn, ch)
        new.append("%s|%s" % (txt, rest))
        if bget(getattr(lab, "bridge", None), num, ch):
            changed += 1
        else:
            miss.append(h)
    rows[0] = new
    base = os.path.splitext(os.path.basename(path))[0]
    dst = "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows(rows)
    note = ", %d columns without a counterpart" % len(miss) if miss else ""
    print("written: %s  (%d columns renamed%s)" % (dst, changed, note))
    if miss:
        print("   without a counterpart: %s" % ", ".join(miss[:8]))
    return dst


# ProLIF type names -> publication wording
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
    """Publication-ready barcode figure from the time series + occupancy table (with ref labels)."""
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

    resnum = row_residue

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
        print("note: font '%s' not found, '%s' was used instead" % (font, fam))
    plt.rcParams.update({"font.family": fam, "font.size": fontsize, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6})

    times = np.array([fnum(r["time_ns"]) for r in ts])
    tscols = ts[0].keys()
    vecs, res_lbl, tips, occs, dock = [], [], [], [], []
    for r in keep:
        rn, num, ch = resnum(r)
        # first by the residue label in the table (ARG212 / ARG212.A), then by name+number
        key = "%s|%s|%s" % (r.get("residue", "").strip(), r["interaction"], primary)
        if key not in tscols:
            key2 = "%s%d|%s|%s" % (rn, num, r["interaction"], primary) if num is not None else None
            key = key2 if key2 in tscols else None
        vecs.append(np.array([str(x[key]).strip().lower() == "true" for x in ts], dtype=bool)
                    if key else np.zeros(len(ts), dtype=bool))
        res_lbl.append(lab(num, rn, ch) if num is not None else r.get("residue", "?"))
        tips.append(r["interaction"])
        occs.append(fnum(r[pcol]))
        dock.append(r.get(dcol, "unknown") if has_docked else None)

    # displayed type name; if two types fall on the same name for the same residue, add the direction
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

    # separator between the groups: present in docked / only in the MD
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

    # legend (only the types that occur)
    if color_mode != "black":
        used = []
        for d in base_disp:
            if d not in used:
                used.append(d)
        handles = [Patch(facecolor=TYPE_COLOUR.get(d, "#444444"), label=d) for d in used]
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
                  ncol=len(handles), frameon=False, handlelength=1.0, handleheight=0.8,
                  columnspacing=1.2, borderaxespad=0.2)

    fn = "%s_interactions" % out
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


def enrich_table(path, bridges, names, out, lab=None, dst=None):
    """Adds reference number columns to the table. Without dst it writes <out>_<table>_ref.csv."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = accept_legacy(list(csv.DictReader(fh)))
    if not rows:
        print("skipped (empty): %s" % path)
        return
    cols = list(rows[0].keys())
    miss = 0
    for r in rows:
        aa, num, ch = row_residue(r)
        if lab is not None:
            r["residue_ref"] = lab(num, aa, ch) if num is not None else r.get("residue", "")
        for nm in names:
            g = bget(bridges[nm], num, ch)
            if g:
                r["%s_no" % nm] = g[0]
                r["%s_residue" % nm] = "%s%s" % (g[1], g[0])
            else:
                r["%s_no" % nm] = ""
                r["%s_residue" % nm] = ""
                miss += 1
    newcols = cols[:]
    extra = (["residue_ref"] if lab is not None else []) + \
        [c for nm in names for c in ("%s_no" % nm, "%s_residue" % nm)]
    newcols += [c for c in extra if c not in newcols]
    base = os.path.splitext(os.path.basename(path))[0]
    dst = dst or "%s_%s_ref.csv" % (out, base)
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=newcols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("written: %s  (%d rows%s)"
          % (dst, len(rows), ", %d cells without a counterpart" % miss if miss else ""))
    return dst


# ======================================================================================
# PART 3: LOG FILE
# ======================================================================================
def write_log(a, path, crits, primary, extra, dock):
    lines = ["interaction_analysis.py version 4.3", f"command: {' '.join(sys.argv)}",
             f"ProLIF {plf.__version__}, MDAnalysis {mda.__version__}, RDKit {Chem.rdBase.rdkitVersion}", ""]
    lines += LOG + [""]
    for crit in crits:
        lines.append(f"Criterion set '{crit}'" + (" (primary: the 'status' status column follows this one)" if crit == primary else "") + ":")
        lines += ["  " + t for t in CRITERIA_TEXT[crit]]
    lines += ["", f"Status: present in docked and MD occupancy >= {a.threshold:.0f}% -> conserved (maintained), 10-{a.threshold:.0f}% weak/transient (weak/transient), "
              f"< 10% lost (lost); absent in docked and >= {a.threshold:.0f}% -> new in MD (new in MD)", ""]
    lines += extra + [""]
    lines.append(f"WARNINGS ({len(WARNINGS)}):")
    lines += [f"  {i + 1}. {w}" for i, w in enumerate(WARNINGS)] or ["  none"]
    lines += ["", "LIMITS (not corrected by the script, to be kept in mind when interpreting):"]
    if dock is not None:
        lines += [
            "  - The docked pose is evaluated with the chemistry of the MD topology (bond orders, charges, protonation).",
            "    If the docking was done with a different protonation/tautomer, the docked column does not answer what the docking",
            "    program saw, but the question 'what do the same atom positions give with the MD chemistry'. For the comparison that is the right one.",
        ]
        if dock["mode"] == "matching" and dock["n_built"]:
            lines += [
                "  - Hydrogens absent from the docked file were built from the local MD geometry. Non-rotatable hydrogens",
                "    (amide N-H, ring N-H/C-H ...) are set by the heavy atoms; since the average of reference frames spread over",
                "    the analysis range is used, they do not carry the thermal deviation of a single frame.",
            ]
            if a.oh_fixed:
                lines += ["  - --oh-fixed: the orientation of the freely rotating -OH/-SH/-NH3+/-NH2 hydrogens was taken from the first analysed frame.",
                          "    That orientation is unrelated to the docked pose; the docked H-bonds of these groups may come out missing."]
            else:
                lines += [
                    "  - The orientation of freely rotating -OH/-SH/-NH3+/-NH2 hydrogens is not defined in a docked file without hydrogens.",
                    "    For these groups the assumption 'if a suitable rotamer exists, the H-bond is present' was made (optimistic upper bound); such rows",
                    "    are marked in the 'note' (note) column. The bond between the ligand and residue hydroxyls appears present in both directions (HBDonor and",
                    "    HBAcceptor); in reality it is a single bond, and the status is computed from the higher occupancy of the two directions.",
                    "    PLIP, too, adds the hydrogens itself for input without hydrogens; the orientation it picks is arbitrary as well.",
                ]
        elif dock["mode"] == "one_to_one":
            lines += ["  - In one-to-one mode the hydrogen positions are as in the file; the -OH hydrogen orientations placed by",
                      "    pdb2gmx/ligand tools may be arbitrary, so interpret the hydroxyl H-bonds of the docked column accordingly."]
        lines += ["  - The docked pose is a single structure: if an interaction falls just outside the threshold it comes out as absent in docked, but",
                  "    it may be seen with high occupancy in the MD. Interpret the 'new in MD' (new in MD) interactions together with the docked distances."]
    lines += ["  - The comparison is at residue level: a different ligand atom on the same residue, or a backbone/side chain",
              "    change, counts as 'conserved' (maintained).",
              "  - Water bridges and metal coordination are not computed.",
              "  - Residues not recognised as protein (cofactor, non-standard amino acid) do not enter the analysis.",
              "  - The 'plip' criterion set uses PLIP's thresholds and hydrophobic atom definition but is not identical to PLIP:",
              "    PLIP does not additionally report an H-bond between groups that form a salt bridge, it removes the hydrophobic",
              "    contacts between pi-stacking rings and counts some groups as charged without looking at the protonation. With --plip",
              "    the 'in_PLIP_report' column shows where the two tools diverge on the same docked structure."]
    open(path, "w").write("\n".join(lines) + "\n")


# ======================================================================================
# NUMBER BRIDGE: core steps (shared by the md and ref commands)
# ======================================================================================
def ref_names(a):
    names = a.ref_name or [os.path.splitext(os.path.basename(x))[0] for x in a.ref]
    if len(names) != len(a.ref):
        sys.exit("ERROR: the number of --ref-name values must equal the number of --ref values.")
    if len(set(names)) != len(names):
        sys.exit("ERROR: the --ref-name names must differ from each other.")
    refch = a.ref_chain or [None] * len(a.ref)
    if len(refch) != len(a.ref):
        sys.exit("ERROR: the number of --ref-chain values must equal the number of --ref values.")
    return names, refch


def pick_md_chain(md_chains, forced, src_name, say=print):
    if forced:
        if forced not in md_chains:
            sys.exit("ERROR: no chain '%s' in the MD. The existing ones: %s"
                     % (forced, ", ".join(sorted(md_chains))))
        md_res = md_chains[forced]
    else:
        md_res = max(md_chains.values(), key=len)
    md_res = sorted(md_res, key=lambda r: (r.num, r.icode))
    say("MD : %s  ->  %d residues, number range %d-%d, chain '%s'"
        % (src_name, len(md_res), md_res[0].num, md_res[-1].num, md_res[0].chain))
    if len(md_chains) > 1:
        say("     (warning: %d chains present, '%s' was used; change it with --md-chain)"
            % (len(md_chains), md_res[0].chain))
    return md_res


def build_bridges(md_res, ref_paths, names, refch, min_identity, say=print, md_chain=None):
    """Builds a {md_no: (ref_no, ref_name, is_same_aa)} dictionary for every reference."""
    bridges, report = {}, []
    for path, nm, fch in zip(ref_paths, names, refch):
        if not os.path.isfile(path):
            sys.exit("ERROR: reference file not found: %s" % path)
        rc = read_pdb_chains(path)
        sc, ch, ref_res, pairs = best_chain_map(md_res, rc, fch)
        ident, npair = pair_stats(md_res, ref_res, pairs)
        pct = 100.0 * ident / npair if npair else 0.0
        mp, shifts = Bridge(), {}
        mp.chain = md_chain
        for i, j in pairs:
            m, r = md_res[i], ref_res[j]
            mp[m.num] = (r.numstr, r.name, m.one == r.one)
            if not r.icode.strip():
                shifts[r.num - m.num] = shifts.get(r.num - m.num, 0) + 1
        bridges[nm] = mp
        top = sorted(shifts.items(), key=lambda kv: -kv[1])[:4]
        shift_txt = ", ".join("%+d (%d residues)" % (k, v) for k, v in top)
        say("REF: %-10s %s  chain '%s'  %d/%d matches, identity %%%.1f"
            % (nm, os.path.basename(path), ch, npair, len(ref_res), pct))
        say("     shift distribution: %s" % (shift_txt or "-"))
        if pct < min_identity:
            say("     !! WARNING: identity is low, do not trust this alignment. Use a structural alignment.")
        if len(shifts) > 1:
            say("     note: the shift is not constant -> converting with a fixed offset would be WRONG.")
        report.append((nm, pct, npair))
    return bridges, report


def write_bridge_table(md_res, bridges, names, path, say=print):
    cols = ["md_no", "md_residue"]
    for nm in names:
        cols += ["%s_no" % nm, "%s_residue" % nm, "%s_same_aa" % nm]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for m in md_res:
            row = [m.num, m.name]
            for nm in names:
                g = bridges[nm].get(m.num)
                row += [g[0], g[1], "yes" if g[2] else "no"] if g else ["", "", ""]
            w.writerow(row)
    say("written: %s" % path)


def run_check(md_res, bridges, names, check, check_ref, say=print):
    """Checks the MD counterpart of the residues expected in the reference numbering. Returns the number of problematic rows."""
    knm = check_ref or names[0]
    if knm not in bridges:
        sys.exit("ERROR: --check-ref '%s' is not among the references." % knm)
    rev = {}
    for mnum, (rnum, rname, same) in bridges[knm].items():
        rev[rnum] = (mnum, rname, same)
    md_by_num = {r.num: r for r in md_res}
    say("")
    say("ACTIVE SITE CHECK LIST (%s numbering)" % knm)
    bad = 0
    for tok in check:
        mt = re.match(r"^([A-Za-z])(\d+[A-Za-z]?)$", tok.strip())
        if not mt:
            say("  %-7s  ? format not recognised (example: R118)" % tok)
            bad += 1
            continue
        exp_one, rnum = mt.group(1).upper(), mt.group(2)
        hit = rev.get(rnum)
        if not hit:
            say("  !! %-7s -> NO counterpart in the MD (gap in the alignment)" % tok)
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
            extra += "  [%s in the MD -> a mutation?]" % mres.name
        say("  %s%-7s -> MD %s%d%s" % (flag, tok, mres.name, mres.num, extra))
    if bad:
        say("  %d rows have a problem. Review the alignment or the --check list." % bad)
    else:
        say("  all of them match; the alignment is reliable in the active site.")
    return bad


def figure_kwargs(a):
    return dict(width_cm=a.figure_width, color_mode=a.figure_colour, order=a.figure_order,
                dpi=a.figure_dpi, font=a.figure_font, fontsize=a.figure_fontsize,
                show_occ=not a.figure_no_occupancy, raw_names=a.figure_raw_name)


# ======================================================================================
# COMMAND: ref  (number bridge from existing tables + figure)
# ======================================================================================
def cmd_ref(a):
    names, refch = ref_names(a)
    md_chains = read_pdb_chains(a.md)
    md_res = pick_md_chain(md_chains, a.md_chain, os.path.basename(a.md))
    one = md_res[0].chain if len(md_chains) > 1 else None
    bridges, _ = build_bridges(md_res, a.ref, names, refch, a.min_identity, md_chain=one)
    print("")
    write_bridge_table(md_res, bridges, names, "%s_residue_bridge.csv" % a.out)
    if a.check:
        run_check(md_res, bridges, names, a.check, a.check_ref)

    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("ERROR: --main-ref '%s' is not among the references." % anm)
    lab = make_labeler(bridges[anm], a.label, a.short)
    if len(names) > 1 or a.label != "ref" or a.short:
        print("\nlabels follow the '%s' reference, format '%s'%s"
              % (anm, a.label, ", single letter" if a.short else ""))

    for t in a.table:
        enrich_table(t, bridges, names, a.out, lab)
    for t in a.time_series:
        rewrite_timeseries(t, lab, a.out)

    if a.figure:
        if not a.time_series:
            print("figure skipped: --time-series was not given")
        elif not a.table:
            print("figure skipped: the occupancy table (--table) was not given")
        else:
            src = next((t for t in a.table if "occupancy" in os.path.basename(t).lower()), a.table[0])
            # the figure is drawn from the ORIGINAL tables with MD numbers; the labels are converted with lab
            plot_barcode(a.time_series[0], src, lab, a.out, a.figure_primary, a.figure_min_occupancy,
                         **figure_kwargs(a))


# ======================================================================================
# COMMAND: md  (full MD analysis; with --ref also the number bridge and a figure with ref labels)
# ======================================================================================
def md_chains_from_tab(tab):
    """From the MD residue table (with the numbers used in the tables): chain -> [Res]."""
    chains = {}
    for r in tab[tab["protein"]].itertuples():
        ch = str(r.chain) or "_"
        chains.setdefault(ch, []).append(Res(norm_res(r.resname), int(r.pdb_no), " ", ch))
    return chains


def md_bridge_step(a, tab, out_files):
    """If --ref was given, builds the bridge, adds the ref columns to the tables and returns the labeller."""
    if not a.ref:
        return make_labeler({}, "ref", a.short)
    names, refch = ref_names(a)
    info("")
    info("NUMBER BRIDGE")
    md_chains = md_chains_from_tab(tab)
    md_res = pick_md_chain(md_chains, a.md_chain, "MD topology", say=info)
    one = md_res[0].chain if len(md_chains) > 1 else None
    bridges, report = build_bridges(md_res, a.ref, names, refch, a.min_identity, say=info, md_chain=one)
    for nm, pct, _ in report:
        if pct < a.min_identity:
            warn("sequence identity with reference '%s' is low (%%%.0f); the number conversion is unreliable." % (nm, pct))
    write_bridge_table(md_res, bridges, names, "%s_residue_bridge.csv" % a.out, say=info)
    if a.check:
        bad = run_check(md_res, bridges, names, a.check, a.check_ref, say=info)
        if bad:
            warn("%d residues in the --check list did not match; the reference numbers may be shifted in the active site. "
                 "Examine the file %s_residue_bridge.csv." % (bad, a.out))
    anm = a.main_ref or names[0]
    if anm not in bridges:
        sys.exit("ERROR: --main-ref '%s' is not among the references." % anm)
    info("Labels were written according to the '%s' numbering (format '%s'%s)."
         % (anm, a.label, ", single letter" if a.short else ""))
    lab = make_labeler(bridges[anm], a.label, a.short)
    for path in out_files:
        if os.path.isfile(path):
            enrich_table(path, bridges, names, a.out, lab, dst=path)
    return lab


def cmd_md(a):
    if _MD_IMPORT_ERROR is not None:
        sys.exit("ERROR: the md command requires MDAnalysis, ProLIF, RDKit, numpy and pandas (%s).\n"
                 "      conda activate prolif   or   pip install prolif MDAnalysis rdkit matplotlib pandas"
                 % _MD_IMPORT_ERROR)
    if a.criteria != "both":
        a.primary = a.criteria
    if a.plip and not a.docked:
        sys.exit("ERROR: --plip can only be used together with --docked (the PLIP report is matched via the numbers of the docked file)")
    if a.ref:
        for pth in a.ref:
            if not os.path.isfile(pth):
                sys.exit("ERROR: reference file not found: %s" % pth)
    u, pdb_no, src = load_universe(a.top, a.traj)
    ref_chains = None
    if a.numbering:
        pdb_no, ref_chains = apply_numbering_pdb(u, pdb_no, a.numbering)
        src = f"reference PDB ({a.numbering})"
    prot_all, lig = select_groups(u, a)
    tab = build_residue_table(u, pdb_no, ref_chains, prot_all)
    crits = ["prolif", "plip"] if a.criteria == "both" else [a.criteria]
    primary = a.primary
    crit_list = interaction_list(a.criteria)

    idx = frame_indices(u, a.begin, a.end, a.step)
    u.trajectory[idx[0]]
    ensure_bonds(u, prot_all, lig)
    prot = pocket_selection(u, prot_all, lig, a.cutoff)
    pr = tab[tab["protein"]]
    info(f"System: {len(u.atoms)} atoms, {len(u.trajectory)} frames; protein {prot_all.residues.n_residues} residues "
         f"({pr['label'].iloc[0]} ... {pr['label'].iloc[-1]}), pocket selection {prot.residues.n_residues} residues")
    info(f"Residue numbers: {src}" + (f"; ProLIF internal numbers are sequential ({pr['seq_no'].iloc[0]}-{pr['seq_no'].iloc[-1]})"
                                        if not np.array_equal(pr["seq_no"], pr["pdb_no"]) else ""))
    label2res, chem = chemistry_check(u, lig, prot, tab)
    times_ns, qc = geometry_qc(u, idx, lig, prot, prot_all, a.begin, a.end)
    info(f"Analysed frames: {len(idx)}  ({times_ns[0]:.2f}-{times_ns[-1]:.2f} ns)")

    dock = None
    if a.docked:
        u.trajectory[idx[0]]
        dock = prepare_docked(u, a, prot_all, lig, tab, chem, crit_list, idx)
        u.trajectory[idx[0]]    # drop the docked coordinates, go back to the trajectory
    else:
        warn("--docked was not given: only MD occupancies are computed, there is no comparison with a docked pose.")

    df = run_fingerprint(u.trajectory[idx], lig, prot, crit_list, a.jobs, label2res, len(idx))
    pcol = f"occupancy_{primary}_%"
    extra = [f"Geometry check: broken ligand {qc['broken_ligand']}, broken protein {qc['broken_protein']}, "
             f"no contact {qc['no_contact']}, outside the pocket {qc['outside_pocket']} frames (total {len(idx)})"]

    extra_keys = set()
    pkeys = None
    if dock is not None:
        extra_keys |= {(r, t) for r, t, _ in dock["seen"]}
        if a.plip:
            lig_names = {str(x).upper() for x in lig.residues.resnames}
            plip, site_tag = read_plip(a.plip, a.plip_hetid, lig_names)
            info(f"PLIP report: binding site {site_tag}, {len(plip)} distinct interactions")
            pkeys = plip_keys(plip, dock, tab)
            if pkeys is not None:
                have = {(r, t) for r, t, _ in df.columns} | extra_keys
                for ri, kinds in pkeys:
                    if not any((ri, t) in have for t in kinds):
                        extra_keys.add((ri, kinds[0]))
    occ = occupancy_table(df, tab, crits, primary, extra_keys)

    ts = pd.DataFrame({f"{tab.loc[r, 'label']}|{t}|{c}": df[(r, t, c)].to_numpy() for r, t, c in df.columns})
    ts.insert(0, "time_ns", times_ns)
    ts.insert(0, "frame", idx)

    if dock is not None:
        occ = add_docked_columns(occ, dock, crits, primary, a.threshold)
        if pkeys is not None:
            pset = {(ri, t) for ri, kinds in pkeys for t in kinds}
            occ.insert(list(occ.columns).index("status"), "in_PLIP_report",
                       ["yes" if (r, t) in pset else "no" for r, t in zip(occ["resindex"], occ["interaction"])])
            salt = {ri for ri, kinds in pkeys if set(kinds) & {"Anionic", "Cationic"}}
            for i in occ.index:
                if (occ.loc[i, "resindex"] in salt and occ.loc[i, "interaction"] in ("HBDonor", "HBAcceptor")
                        and occ.loc[i, "in_PLIP_report"] == "no"):
                    occ.loc[i, "note"] = "; ".join(x for x in (occ.loc[i, "note"], "PLIP counts this H-bond as part of the salt bridge "
                                                              "and does not report it separately") if x)
        rec, tan, n_dk = docked_similarity(df, dock, primary)
        if rec is not None:
            ts.insert(2, "tanimoto_docked", np.round(tan, 3))
            ts.insert(2, "docked_conserved_fraction", np.round(rec, 3))
        dcol = f"docked_{primary}"
        in_d = occ[dcol] == "yes"
        new = (occ[dcol] == "no") & (occ[pcol] >= a.threshold)
        other_d = pd.Series(False, index=occ.index)
        for c in crits:
            other_d |= occ[f"docked_{c}"] == "yes"
        if "in_PLIP_report" in occ.columns:
            other_d |= occ["in_PLIP_report"] == "yes"
        unk = (occ[dcol] == "unknown") & (occ[pcol] >= 10)
        cmp_df = occ[in_d | new | other_d | unk].copy()
        cmp_df["_o"] = np.where(cmp_df[dcol] == "yes", 0, np.where(cmp_df[pcol] >= a.threshold, 1, 2))
        cmp_df = cmp_df.sort_values(["_o", pcol], ascending=[True, False]).drop(columns=["_o"])
        show_cols = (["residue", "interaction"] + [f"docked_{c}" for c in crits]
                     + (["in_PLIP_report"] if "in_PLIP_report" in occ.columns else [])
                     + [f"occupancy_{c}_%" for c in crits] + ["first_half_%", "second_half_%", "status"])
        cmp_df[show_cols + ["note"]].to_csv(f"{a.out}_docked_comparison.csv", index=False, float_format="%.1f")

        print(f"\nStatus in the MD of the interactions of the docked pose (primary criterion: {primary}):")
        print(cmp_df[cmp_df[dcol] == "yes"][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        if new.any():
            print(f"\nInteractions absent from the docked pose but seen in >= {a.threshold:.0f}% of the MD:")
            print(occ[new][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        if unk.any():
            print("\nInteractions with residues that could not be evaluated in the docked pose, seen in >= 10% of the MD:")
            print(occ[unk][show_cols].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        for _, r in cmp_df.iterrows():
            if r["note"]:
                print(f"  * {r['residue']} {r['interaction']}: {r['note']}")
        # a hydroxyl-hydroxyl bond with undefined direction is two rows but a single interaction
        one = in_d & ~pd.Series([(r, primary) in dock["ambig"] and t == "HBAcceptor"
                                 for r, t in zip(occ["resindex"], occ["interaction"])], index=occ.index)
        counts = occ.loc[one, "status"].value_counts()
        summ = (f"{int(one.sum())} interactions in the docked pose ('{primary}'): "
                + (", ".join(f"{k} {v}" for k, v in counts.items()) or "none")
                + f"; new in the MD {int(new.sum())}")
        if rec is not None and n_dk:
            half = len(rec) // 2
            summ += (f". Maintained docked interactions per frame: on average {100 * np.mean(rec):.0f}% "
                     f"(first half {100 * np.mean(rec[:half]) if half else float('nan'):.0f}%, second half "
                     f"{100 * np.mean(rec[half:]):.0f}%); mean Tanimoto to the docked fingerprint {np.nanmean(tan):.2f}")
        info("")
        info(summ)
        if pkeys is not None:
            dk_any = {(r, t) for r, t, c in dock["seen"] if c == "plip"} if "plip" in crits else \
                {(r, t) for r, t, c in dock["seen"]}
            pl_hit = sum(1 for ri, kinds in pkeys if any((ri, t) in dk_any for t in kinds))
            s2 = (f"PLIP cross-check (same docked structure): of PLIP's {len(pkeys)} interactions, {pl_hit} are "
                  f"also seen by ProLIF ('{'plip' if 'plip' in crits else primary}' criteria)")
            info(s2)
    else:
        print("\nMost frequent interactions:")
        print(occ.head(15)[["residue", "interaction"] + [f"occupancy_{c}_%" for c in crits]
                           + ["first_half_%", "second_half_%"]].to_string(index=False, float_format=lambda x: f"{x:.1f}"))

    ts.to_csv(f"{a.out}_time_series.csv", index=False)
    occ.drop(columns=["resindex"]).to_csv(f"{a.out}_occupancy.csv", index=False, float_format="%.1f")

    out_files = [f"{a.out}_occupancy.csv"] + ([f"{a.out}_docked_comparison.csv"] if dock is not None else [])
    lab = md_bridge_step(a, tab, out_files)
    print("")
    plot_barcode(f"{a.out}_time_series.csv", f"{a.out}_occupancy.csv", lab, a.out, primary,
                 a.figure_min_occupancy, **figure_kwargs(a))
    write_log(a, f"{a.out}_log.txt", crits, primary, extra, dock)
    print(f"\nWritten: {a.out}_occupancy.csv, {a.out}_time_series.csv, {a.out}_interactions.pdf/.svg/.png/.tiff, "
          f"{a.out}_log.txt"
          + (f", {a.out}_docked_comparison.csv, {dock['pdb']}" if dock is not None else "")
          + (f", {a.out}_residue_bridge.csv" if a.ref else ""))
    if WARNINGS:
        print(f"\n{len(WARNINGS)} WARNINGS; read the list in {a.out}_log.txt before using the results.")
    else:
        print("\nNo warnings.")


# ======================================================================================
# Arguments
# ======================================================================================
def _fig_parent():
    p = argparse.ArgumentParser(add_help=False)
    g = p.add_argument_group("figure and labels")
    g.add_argument("--label", choices=["ref", "ref_md", "md_ref"], default="ref",
                   help="label format: ref=ARG292, ref_md=ARG292 (ARG212), md_ref=ARG212 (ARG292). "
                        "without --ref always the MD number")
    g.add_argument("--short", action="store_true", help="single-letter display (R292 instead of ARG292)")
    g.add_argument("--figure-min-occupancy", type=float, default=10.0,
                   help="lowest occupancy %% that enters the figure (those present in docked enter in any case; default 10)")
    g.add_argument("--figure-width", type=float, default=17.0,
                   help="figure width in cm (single column ~8.5, double column ~17; default 17)")
    g.add_argument("--figure-colour", choices=["type", "black"], default="type",
                   help="tip=coloured by interaction type (default), black=black and white")
    g.add_argument("--figure-order", choices=["occupancy", "residue"], default="occupancy",
                   help="row order: by occupancy (default) or by residue number")
    g.add_argument("--figure-dpi", type=int, default=600, help="PNG/TIFF resolution (default 600)")
    g.add_argument("--figure-font", default="Arial", help="font (default Arial)")
    g.add_argument("--figure-fontsize", type=float, default=7.0, help="font size in pt (default 7)")
    g.add_argument("--figure-no-occupancy", action="store_true", help="do not draw the occupancy bar on the right")
    g.add_argument("--figure-raw-name", action="store_true",
                   help="write the ProLIF type names as they are (HBAcceptor, Anionic ...)")
    return p


def _ref_parent(required):
    p = argparse.ArgumentParser(add_help=False)
    g = p.add_argument_group("reference numbering")
    g.add_argument("--ref", nargs="+", required=required, default=[] if not required else None,
                   help="reference crystal PDB(s), the raw file downloaded from RCSB" +
                        ("" if required else " (without it the MD numbers are used)"))
    g.add_argument("--ref-name", nargs="+", default=None,
                   help="short name for every reference, e.g. N2 (default: the file name)")
    g.add_argument("--ref-chain", nargs="+", default=None,
                   help="chain for every reference (default: the best aligning one)")
    g.add_argument("--md-chain", default=None, help="protein chain to use in the MD (default: the longest)")
    g.add_argument("--check", nargs="*", default=[],
                   help="residues expected in the reference numbering, e.g. R118 D151 R292 R371 Y406")
    g.add_argument("--check-ref", default=None, help="which reference --check refers to (default: the first)")
    g.add_argument("--main-ref", default=None,
                   help="reference for the labels and the 'residue_ref' column (default: the first)")
    g.add_argument("--min-identity", type=float, default=25.0,
                   help="below this percentage the alignment is considered unreliable (default 25)")
    return p


def build_parser():
    top = argparse.ArgumentParser(prog="interaction_analysis.py", description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = top.add_subparsers(dest="command", metavar="{md,ref}")

    m = sub.add_parser("md", parents=[_ref_parent(False), _fig_parent()],
                       help="MD analysis (+ optionally reference numbers and the publication figure)",
                       description="Computes interaction occupancies from the trajectory and compares them with the docked pose; "
                                   "with --ref it converts the numbers to the reference structure; it draws the publication figure.")
    g = m.add_argument_group("MD inputs")
    g.add_argument("-s", "--top", required=True, help="topology: .tpr (recommended) or a .pdb carrying bonds (-conect)")
    g.add_argument("-f", "--traj", required=True, help="trajectory (.xtc), PBC corrected, same atoms as the topology")
    lg = g.add_mutually_exclusive_group(required=True)
    lg.add_argument("-l", "--ligand", help="residue name of the ligand in the MD (e.g. LIG, UNL, MOL)")
    lg.add_argument("--ligand-sel", help="MDAnalysis selection for the ligand (e.g. 'resname LIG and resid 301')")
    g.add_argument("--numbering", default=None,
                   help="PDB for the residue numbers/chains (same atoms as the topology); not needed for a .tpr")
    g = m.add_argument_group("docked pose and PLIP")
    g.add_argument("--docked", default=None,
                   help="docked complex (protein + ligand): the PDB given to PLIP or the starting structure of the MD")
    g.add_argument("--docked-ligand-sel", default=None,
                   help="ligand selection in the docked file (e.g. 'resname UNL'); found automatically if not given")
    g.add_argument("--oh-fixed", action="store_true",
                   help="do not run the rotamer scan for the freely rotating -OH/-SH/-NH3+ hydrogens in the docked pose (not recommended)")
    g.add_argument("--plip", default=None, help="(optional) PLIP report.xml for the --docked file")
    g.add_argument("--plip-hetid", default=None, help="binding site in the PLIP report: HETID or HETID:CHAIN:NUMBER")
    g = m.add_argument_group("analysis")
    g.add_argument("--begin", type=float, default=0.0, help="start of the analysis, ns")
    g.add_argument("--end", type=float, default=None, help="end of the analysis, ns")
    g.add_argument("--step", type=int, default=10, help="analyse every Nth frame (default 10)")
    g.add_argument("--cutoff", type=float, default=20.0, help="radius of protein to take around the ligand, A")
    g.add_argument("--threshold", type=float, default=30.0, help="'conserved' (maintained) threshold, %% (default 30)")
    g.add_argument("--criteria", choices=["both", "plip", "prolif"], default="both",
                   help="which criterion set to compute (default: both of them)")
    g.add_argument("--primary", choices=["prolif", "plip"], default="prolif",
                   help="primary criterion for the 'status' status column and the figure (default: prolif)")
    g.add_argument("--jobs", type=int, default=None, help="number of processors (default: automatic)")
    m.add_argument("-o", "--out", default="interaction", help="output prefix")

    r = sub.add_parser("ref", parents=[_ref_parent(True), _fig_parent()],
                       help="number bridge and figure from existing tables (does not recompute the MD)",
                       description="converts the tables written by the md command to the reference numbering and "
                                   "redraws the figure. Only Python + matplotlib are required.")
    g = r.add_argument_group("inputs")
    g.add_argument("--md", required=True,
                   help="PDB of the MD system; its numbers must be the SAME as in the tables (the PDB you gave to the md command with -s)")
    g.add_argument("--table", nargs="*", default=[],
                   help="CSV tables to add the ref number to (*_occupancy.csv, *_docked_comparison.csv)")
    g.add_argument("--time-series", nargs="*", default=[], help="*_time_series.csv (required for the figure)")
    g.add_argument("--figure", action="store_true", help="draw the figure (requires --time-series and the occupancy table)")
    g.add_argument("--figure-primary", choices=["prolif", "plip"], default="prolif",
                   help="criterion set to use in the figure (default: prolif)")
    r.add_argument("-o", "--out", default="bridge", help="output prefix")
    return top


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    if not argv:
        parser.print_help()
        sys.exit(0)
    # if no command name was given, old interaction_occupancy_docked.py usage: md
    if argv[0] not in ("md", "ref", "-h", "--help"):
        argv = ["md"] + argv
    a = parser.parse_args(argv)
    if a.command == "ref":
        cmd_ref(a)
    else:
        cmd_md(a)


if __name__ == "__main__":
    main()
