#!/usr/bin/env python3
"""
Protein-ligand interaction occupancy along an MD trajectory, compared with PLIP (version 2).

Installation:
    pip install prolif MDAnalysis rdkit matplotlib pandas

Recommended workflow:
    1) Write the frame to be given to PLIP with this script (numbers, chains, HETATM and HIS names come out right):
         python interaction_occupancy.py -s prot_lig.tpr -f fit.xtc -l LIG --write-frame 85.0 -o complex1
    2) Run PLIP on that PDB:
         plip -f complex1_frame.pdb -x -o plip_out
    3) Compare:
         python interaction_occupancy.py -s prot_lig.tpr -f fit.xtc -l LIG --begin 20 --step 10 \
             --plip plip_out/complex1_frame_report.xml --plip-pdb complex1_frame.pdb -o complex1

Two criteria sets are computed at the same time:
    plip    PLIP thresholds and hydrophobic atom definition (PLIP bonds are tracked with this one)
    prolif  ProLIF defaults (stricter H-bond/ionic criteria)

Outputs (with the -o prefix):
    *_plip_comparison.csv  the MD status of every interaction reported by PLIP
    *_occupancy.csv             all interactions seen in the MD, occupancy percentage for both criteria
    *_time_series.csv        frame-by-frame present/absent table
    *_interactions.pdf / .png    interaction barcode over time
    *_log.txt                 parameters used, criteria, checks and all warnings

What the script fixes itself and what it cannot fix:  see the
'LIMITATIONS' section at the end of the *_log.txt file.
"""
import argparse
import collections
import string
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
import prolif as plf
from rdkit import Chem

# --------------------------------------------------------------------------------------
# Criteria
# --------------------------------------------------------------------------------------
BASE_TYPES = ["Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic",
              "CationPi", "PiCation", "XBDonor", "XBAcceptor"]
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
        "Hydrophobic: <= 4.0 A between carbons whose neighbours are only C/H",
        "H-bond     : donor-acceptor <= 4.1 A, D-H...A angle >= 100 degrees",
        "Ionic      : <= 5.5 A between charged atoms (PLIP measures between charge centres)",
        "Pi-stack   : ring centres <= 5.5 A, plane angle 0-30 (parallel) or 60-90 (T)",
        "Pi-cation  : cation-ring centre <= 6.0 A",
        "Halogen    : <= 4.0 A, angles 135-180 and 90-150 degrees",
    ],
    "prolif": [
        "Hydrophobic: ProLIF hydrophobic atom definition (methyl and ring CH2 excluded) <= 4.5 A",
        "H-bond     : donor-acceptor <= 3.5 A, D-H...A angle 130-180 degrees",
        "Ionic      : <= 4.5 A between charged atoms",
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


# --------------------------------------------------------------------------------------
# Arguments
# --------------------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-s", "--top", required=True, help="topology: .tpr (recommended) or a .pdb with hydrogens")
    p.add_argument("-f", "--traj", required=True, help="trajectory (.xtc), PBC corrected, same atoms as the topology")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("-l", "--ligand", help="residue name of the ligand (e.g. LIG, UNL, MOL)")
    g.add_argument("--ligand-sel", help="MDAnalysis selection for the ligand (e.g. 'resname LIG and resid 301')")
    p.add_argument("--begin", type=float, default=0.0, help="start of the analysis, ns")
    p.add_argument("--end", type=float, default=None, help="end of the analysis, ns")
    p.add_argument("--step", type=int, default=10, help="analyse every Nth frame")
    p.add_argument("--cutoff", type=float, default=20.0, help="radius of protein kept around the ligand, A")
    p.add_argument("--threshold", type=float, default=30.0, help="'conserved' threshold, %%")
    p.add_argument("--criteria", choices=["both", "plip", "prolif"], default="both",
                   help="which criteria set to compute (default: both)")
    p.add_argument("--numbering", default=None,
                   help="reference PDB for residue numbers/chains (same atoms as the topology); "
                        "not needed for .tpr, the numbers are read from the tpr")
    p.add_argument("--plip", default=None, help="PLIP report.xml")
    p.add_argument("--plip-hetid", default=None,
                   help="binding site in the PLIP report: HETID or HETID:CHAIN:NUMBER")
    p.add_argument("--plip-pdb", default=None,
                   help="structure given to PLIP (a frame taken from the MD). If given, it is tested whether ProLIF "
                        "sees the PLIP bonds in that same structure (definition-difference check)")
    p.add_argument("--offset", type=int, default=0, help="MD residue no = PLIP residue no + offset")
    p.add_argument("--write-frame", type=float, default=None, metavar="NS",
                   help="write the frame closest to the given time as a PLIP-ready PDB and exit")
    p.add_argument("-o", "--out", default="interaction", help="output prefix")
    p.add_argument("--jobs", type=int, default=None, help="number of processors (default: automatic)")
    return p.parse_args()


# --------------------------------------------------------------------------------------
# Loading and numbering
# --------------------------------------------------------------------------------------
def load_universe(top, traj):
    """Loads the topology. If it is a .tpr, the PDB residue numbers are captured too.

    When MDAnalysis reads a .tpr it throws the residue numbers (resinfo.nr) away and assigns sequential
    numbers starting from 1; that is why they do not match the PLIP/PDB numbers. Here the integers that
    are read while MDAnalysis' own reader runs are spied on, so the real numbers are recovered.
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
            f"-dump 0 -o prot_lig.pdb   and pass that PDB as -s.")
    finally:
        if patched:
            tu.do_resinfo, tu.do_moltype = o_res, o_mol

    if not hasattr(u.atoms, "elements"):
        warn("no element information in the topology, elements are guessed from atom names (e.g. CA may be taken for calcium). "
             "use a .tpr, or give a PDB with a filled element column.")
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
            warn("PDB residue numbers could not be read from the tpr; the numbers are sequential numbers starting from 1. "
                 "To make them match PLIP, pass a PDB written by gmx with --numbering.")
        else:
            source = "topology file"
    return u, pdb_no, source


def apply_numbering_pdb(u, pdb_no, path):
    ref = mda.Universe(path)
    if ref.atoms.n_atoms != u.atoms.n_atoms:
        die(f"the --numbering file has {ref.atoms.n_atoms} atoms, the topology has {u.atoms.n_atoms}. Produce it from the same system: "
            f"gmx trjconv -s <tpr> -f <xtc> -dump 0 -o ref.pdb")
    same = np.mean(np.char.strip(ref.atoms.names.astype(str)) == np.char.strip(u.atoms.names.astype(str)))
    if same < 0.95:
        die(f"the atom names of the --numbering file do not match the topology (%{100*same:.0f} identical).")
    first = np.array([r.atoms[0].index for r in u.residues])
    chains = None
    if hasattr(ref.atoms, "chainIDs"):
        chains = np.array([str(c).strip() for c in ref.atoms.chainIDs[first]], dtype=object)
    return ref.atoms.resids[first].astype(int), chains


def build_residue_table(u, pdb_no, ref_chains, prot_all):
    """For each residue: name, the number ProLIF sees, PDB number, chain letter, display label."""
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
    # chain letter: reference PDB first, then the single-letter MDAnalysis chain, otherwise A, B, ... by molecule order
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
        warn(f"{d['label'].nunique()} residue labels map to more than one residue (e.g. {d['label'].iloc[0]}): "
             "the chains carry the same numbers and there is no chain information. '~seq no' was appended to the labels; "
             "for these residues the PLIP matching will be done by proximity to the ligand.")
        for i in d.index:
            tab.loc[i, "label"] = f"{tab.loc[i, 'label']}~{tab.loc[i, 'seq_no']}"
    return tab


# --------------------------------------------------------------------------------------
# Selection and pre-checks
# --------------------------------------------------------------------------------------
def select_groups(u, a):
    prot_all = u.select_atoms("protein")
    if len(prot_all) == 0:
        die("no protein found in the topology.")
    sel = a.ligand_sel if a.ligand_sel else f"resname {a.ligand}"
    lig = u.select_atoms(sel)
    if len(lig) == 0:
        names = sorted(set(u.select_atoms("not protein").resnames))
        die(f"the selection '{sel}' is empty. Non-protein residues: {names}")
    if len(lig & prot_all):
        die("the ligand selection contains protein atoms.")
    if hasattr(u.atoms, "bonds") and len(lig.fragments) > 1:
        ids = [f"{r.resname} (seq no {r.resid})" for r in lig.residues]
        die(f"the ligand selection contains {len(lig.fragments)} separate molecules: {ids}. "
            f"Select one of them with --ligand-sel (e.g. --ligand-sel 'resname {lig.residues[0].resname} and resid {lig.residues[0].resid}').")
    if not np.any(lig.elements == "H"):
        die("no hydrogens in the ligand. ProLIF needs explicit hydrogens; use a .tpr or a PDB with hydrogens.")
    hfrac = float(np.mean(prot_all.elements == "H"))
    if hfrac < 0.35:
        die(f"only %{100*hfrac:.0f} of the protein atoms are hydrogens: the non-polar hydrogens are missing "
            "(united-atom force field or a PDB without hydrogens). In that case bond orders and charges come out wrong.")
    return prot_all, lig


def pocket_selection(u, prot_all, lig, cutoff):
    prot = u.select_atoms(f"protein and byres around {cutoff} group ligand", ligand=lig)
    if len(prot) == 0:
        die("there are no protein atoms around the ligand. Check the PBC correction (the ligand may be in another box image).")
    other = u.select_atoms("(around 5.0 group ligand) and not protein and not group ligand", ligand=lig)
    if len(other):
        cnt = collections.Counter(other.residues.resnames)
        warn("there are residues within 5 A of the ligand that do not count as protein and are NOT part of the analysis: "
             + ", ".join(f"{k} x{v}" for k, v in cnt.most_common(8))
             + ". It may be a cofactor/ion/water, or an amino acid with a non-standard name.")
    return prot


def chemistry_check(u, lig, prot, tab):
    """Are the bond orders/charges RDKit inferred from the topology correct? Compare them with the partial charge sum."""
    lm = plf.Molecule.from_mda(lig)
    pm = plf.Molecule.from_mda(prot)
    if len(pm.residues) != prot.residues.n_residues:
        die(f"ProLIF sees {len(pm.residues)} residues instead of {prot.residues.n_residues}: residues with the same name+number+chain "
            "have been merged. The topology must carry chain information (use a .tpr).")
    label2res = {}
    for rid, r in pm.residues.items():
        idx = prot.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        label2res[str(rid)] = int(u.atoms[idx].resindex)

    smiles = Chem.MolToSmiles(Chem.RemoveHs(lm))
    lig_formal = sum(at.GetFormalCharge() for at in lm.GetAtoms())
    n_arom = sum(1 for ring in lm.GetRingInfo().AtomRings() if all(lm.GetAtomWithIdx(i).GetIsAromatic() for i in ring))
    cat, ani = _I.Cationic().lig_pattern, _I.Cationic().prot_pattern
    chem = {"lm": lm, "pm": pm, "cat": cat, "anion": ani,
            "lig_cation": lm.HasSubstructMatch(cat), "lig_anion": lm.HasSubstructMatch(ani)}
    info(f"Ligand (as ProLIF/RDKit sees it): {smiles}")
    info(f"  net formal charge {lig_formal:+d}, aromatic rings {n_arom}, heavy atoms {lm.GetNumHeavyAtoms()}")
    info("  -> Is this SMILES the same as the expected structure of the ligand? Are the aromatic rings and the charges right? If not, "
         "the pi-stacking/ionic results are unreliable.")
    if hasattr(u.atoms, "charges"):
        q = float(lig.charges.sum())
        info(f"  partial charge sum in the topology {q:+.3f}")
        if abs(q - round(q)) > 0.05:
            warn(f"the partial charge sum of the ligand is not an integer ({q:+.3f}); there may be a problem in the topology.")
        elif round(q) != lig_formal:
            warn(f"the net charge of the ligand does not match: {round(q):+d} in the topology, {lig_formal:+d} from the RDKit inference. "
                 "Bond orders/charges were inferred wrongly; do not trust the ionic and H-bond results.")
        # residues in the interior of the pocket (a backbone cut at the selection boundary creates an artificial charge, those are excluded)
        near = u.select_atoms("protein and byres around 8.0 group ligand", ligand=lig).residues
        formal = collections.Counter()
        for at in pm.GetAtoms():
            if at.GetFormalCharge():
                formal[int(u.atoms[prot.indices[at.GetIntProp("_MDAnalysis_index")]].resindex)] += at.GetFormalCharge()
        bad = []
        for r in near:
            qq = float(r.atoms.charges.sum())
            if abs(qq - round(qq)) < 0.05 and round(qq) != formal.get(r.resindex, 0):
                bad.append(f"{tab.loc[r.resindex, 'label']} (topology {round(qq):+d}, inferred {formal.get(r.resindex, 0):+d})")
        if bad:
            warn("residues within 8 A of the ligand whose charge inference does not match the topology: " + ", ".join(bad[:10])
                 + ". The ionic/H-bond results of these residues may be wrong.")
        chem["charge_checked"] = True
    else:
        warn("no partial charges in the topology (PDB); the charge/bond-order inference could not be validated. It is validated if you use a .tpr.")
        chem["charge_checked"] = False
    return label2res, chem, {"smiles": smiles, "formal": lig_formal, "n_arom": n_arom}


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
    # explicit index list: in parallel mode ProLIF returns the slice u.trajectory[0:n:1] empty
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
        warn("the frame times are not in increasing order (a concatenated trajectory may contain repeated frames). "
             "Fix it with gmx trjcat using -settime; otherwise the first/second half comparison comes out wrong.")
    elif len(times) > 2 and not np.allclose(np.diff(times), np.diff(times)[0], rtol=1e-3, atol=1e-6):
        warn("the time interval between frames is not constant; occupancy percentages are per frame count, not per time.")
    if times[0] < begin_ns - 1e-6 or (end_ns is not None and times[-1] > end_ns + 1e-6):
        warn(f"the selected frames run outside the requested time range ({times[0]:.2f}-{times[-1]:.2f} ns).")
    if broken_l:
        warn(f"in {len(broken_l)}/{n} frames the ligand is broken by PBC (bond > 2.5 A): {ex(broken_l)}. "
             "Interactions are computed wrongly in these frames; re-correct the trajectory with -pbc mol/whole.")
    if broken_p:
        warn(f"in {len(broken_p)}/{n} frames the pocket residues are broken by PBC: {ex(broken_p)}. "
             "Re-correct the trajectory with -pbc mol/whole.")
    if nocontact:
        warn(f"in {len(nocontact)}/{n} frames the ligand heavy atom closest to the protein is more than 5 A away: {ex(nocontact)}. "
             "Either the ligand came off, or it is in another box image (PBC). These frames lower the occupancies; "
             "view the trajectory to confirm which of the two it is.")
    if outside:
        warn(f"in {len(outside)}/{n} frames the ligand touches residues outside the initial {len(prot.residues)}-residue pocket "
             f"selection: {ex(outside)}. These contacts were not counted; increase the --cutoff value.")
    if n < 100:
        warn(f"only {n} frames are being analysed; the percentages will be coarse. Reduce the --step value.")
    return times, {"broken_ligand": len(broken_l), "broken_protein": len(broken_p),
                   "no_contact": len(nocontact), "outside_pocket": len(outside)}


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


def run_fingerprint(traj, lig, prot, criteria, jobs, label2res, n_expected):
    fp = plf.Fingerprint(interaction_list(criteria), vicinity_cutoff=7.0)
    fp.run(traj, lig, prot, n_jobs=jobs, progress=False)
    df = fp.to_dataframe()
    if df.empty:
        die("no interactions found at all. Check the ligand selection and the PBC correction.")
    if len(df) != n_expected:
        die(f"{n_expected} frames requested, {len(df)} frames processed. Try again with --jobs 1.")
    df = df.T.groupby(level=["protein", "interaction"]).any().T.astype(bool)
    cols = []
    for lab, kind in df.columns:
        if str(lab) not in label2res:
            die(f"ProLIF label '{lab}' is not in the residue table (unexpected situation).")
        crit = "plip" if kind.endswith("PLIP") else "prolif"
        cols.append((label2res[str(lab)], kind[:-4] if crit == "plip" else kind, crit))
    df.columns = pd.MultiIndex.from_tuples(cols, names=["resindex", "type", "criterion"])
    return df


def occupancy_table(df, tab, primary):
    n = len(df)
    half = n // 2
    keys = sorted({(r, t) for r, t, _ in df.columns})
    rows = []
    for r, t in keys:
        row = {"resindex": r, "residue": tab.loc[r, "label"], "residue_name": tab.loc[r, "resname"],
               "residue_no": int(tab.loc[r, "pdb_no"]), "chain": tab.loc[r, "chain"], "interaction": t}
        for crit in ("plip", "prolif"):
            if (r, t, crit) in df.columns:
                row[f"occupancy_{crit}_%"] = 100.0 * df[(r, t, crit)].mean()
            elif crit in set(df.columns.get_level_values("criterion")):
                row[f"occupancy_{crit}_%"] = 0.0
        col = df[(r, t, primary)] if (r, t, primary) in df.columns else pd.Series(np.zeros(n, dtype=bool))
        row["first_half_%"] = 100.0 * col.iloc[:half].mean() if half else np.nan
        row["second_half_%"] = 100.0 * col.iloc[half:].mean()
        rows.append(row)
    occ = pd.DataFrame(rows)
    return occ.sort_values(f"occupancy_{primary}_%", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------------------
# PLIP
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
        bsres = []
        for b in s.findall(".//bs_residue"):
            txt = (b.text or "").strip()
            k = len(txt)
            while k > 0 and not (txt[k - 1].isdigit()):
                k -= 1
            try:
                bsres.append((int(txt[:k]), txt[k:], b.attrib.get("aa", "")))
            except ValueError:
                pass
        sites.append({"hetid": ident.get("hetid", ""), "chain": ident.get("chain", ""),
                      "position": ident.get("position", ""), "smiles": ident.get("smiles", ""),
                      "inter": inter, "bsres": bsres})
    if not sites:
        die("no <bindingsite> in the PLIP XML file. Is this the right file (report.xml)?")

    def tag(s):
        return f"{s['hetid']}:{s['chain']}:{s['position']}"
    fake = [s for s in sites if norm_res(s["hetid"]) in STD_AA or s["hetid"].upper() in ("ACE", "NME", "NMA", "NH2")]
    if fake:
        cnt = collections.Counter(s["hetid"] for s in fake)
        warn("PLIP " + ", ".join(f"{v} {k}" for k, v in cnt.items()) + " residues as LIGAND (non-standard name). "
             "These residues were not treated as protein by PLIP; the ligand's interactions with them are NOT in the PLIP report. "
             "Re-run PLIP on the PDB written with --write-frame.")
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
                info(f"PLIP binding site: {tag(real[0])} (its name differs from the ligand name, selected because it was the only candidate)")
    if len(pick) != 1:
        die(("no binding site in the PLIP report matches the selection." if not pick else
             f"{len(pick)} binding sites in the PLIP report match the selection.")
            + " Select one with --plip-hetid. The ones in the report: " + ", ".join(f"{tag(s)} ({len(s['inter'])} interactions)" for s in sites))
    site = pick[0]
    others = [s for s in sites if s is not site and s not in fake and s["inter"]]
    if others:
        info("other binding sites in the PLIP report were ignored: " + ", ".join(tag(s) for s in others))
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
        die(f"no interactions inside the PLIP binding site {tag(site)}.")
    plip = pd.DataFrame(found)
    plip["n_contacts"] = plip.groupby(["no", "name", "chain", "plip_type", "types"])["no"].transform("size")
    plip = plip.drop_duplicates().reset_index(drop=True)
    return plip, site, tag(site)


def make_matcher(tab, offset, lig, u):
    prot = tab[tab["protein"]]
    by_no = collections.defaultdict(list)
    for r in prot.itertuples():
        by_no[r.pdb_no].append(r)
    lig_pos = lig.positions.copy()

    def match(no, name, chain):
        cands = by_no.get(no + offset, [])
        exact = [c for c in cands if norm_res(c.resname) == norm_res(name)]
        if not exact:
            return None
        if len(exact) > 1 and chain:
            byc = [c for c in exact if chain in (c.chain, c.mda_chain)]
            if byc:
                exact = byc
        if len(exact) > 1:
            d = [distance_array(u.residues[c.resindex].atoms.positions, lig_pos).min() for c in exact]
            exact = [exact[int(np.argmin(d))]]
            warn(f"PLIP residue {name}{no}{chain} matches more than one residue in the MD; the one closest to the ligand was selected.")
        return int(exact[0].resindex)
    return match, by_no


def verify_numbering(plip, site, tab, offset, match, by_no):
    """Are the PLIP residue names at the same numbers in the MD? If not, stop instead of silently reporting 'lost'."""
    check = {(n, c, a) for n, c, a in site["bsres"]} | {(r.no, r.chain, r.name) for r in plip.itertuples()}
    check = [(n, c, a) for n, c, a in check if a]
    ok = sum(1 for n, c, a in check if any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + offset, [])))
    frac = ok / max(1, len(check))
    info(f"Numbering check: {ok} of the {len(check)} PLIP residues were found in the MD at the same number with the same name.")
    if frac >= 0.9:
        if ok < len(check):
            miss = [f"{a}{n}{c}" for n, c, a in check
                    if not any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + offset, []))]
            warn("the following PLIP residues were not found at the same number in the MD: " + ", ".join(sorted(miss)[:10]))
        return
    best, best_ok = None, 0
    for d in range(-3000, 3001):
        k = sum(1 for n, c, a in check if any(norm_res(x.resname) == norm_res(a) for x in by_no.get(n + d, [])))
        if k > best_ok:
            best, best_ok = d, k
    msg = (f"PLIP and MD residue numbers do not match: only {ok} of {len(check)} residues matched. "
           "As it stands, every PLIP bond would be judged against the wrong residue and reported as 'lost'.")
    if best is not None and best_ok >= 0.9 * len(check):
        msg += f"\n      --offset {best} matches {best_ok}/{len(check)}; re-run with that."
    else:
        msg += ("\n      No single shift fits either (best is " + (f"--offset {best}: {best_ok}/{len(check)}" if best is not None else "none")
                + "). Run PLIP on the PDB written with --write-frame, or give the PDB of the same system with --numbering.")
    die(msg)


def baseline_frame(u, a, lig, prot, prot_all, label2res):
    """What does ProLIF see with the same criteria in the structure PLIP analysed?"""
    try:
        ref = mda.Universe(a.plip_pdb)
    except Exception as e:
        warn(f"--plip-pdb could not be read ({e}); the definition-difference check was not done.")
        return None
    ag = None
    for cand in (u.atoms, prot_all | lig):
        if len(cand) == ref.atoms.n_atoms:
            ag = cand
            break
    if ag is None:
        warn(f"--plip-pdb contains {ref.atoms.n_atoms} atoms; this does not match the topology (whole system {u.atoms.n_atoms}, protein+ligand "
             f"{len(prot_all | lig)}). This is not a frame taken from the MD (e.g. a docking pose); "
             "the definition-difference check could not be done.")
        return None
    same = np.mean(np.char.strip(ref.atoms.names.astype(str)) == np.char.strip(ag.names.astype(str)))
    if same < 0.95:
        warn(f"--plip-pdb atom names do not match the topology (%{100*same:.0f} identical); the definition-difference check was not done.")
        return None
    from MDAnalysis.coordinates.memory import MemoryReader
    ub = mda.Merge(ag)
    ub.load_new(ref.atoms.positions[None, :, :].copy(), format=MemoryReader)
    pos = {int(i): k for k, i in enumerate(ag.indices)}
    lig_b = ub.atoms[[pos[int(i)] for i in lig.indices]]
    prot_b = ub.atoms[[pos[int(i)] for i in prot.indices]]
    # Merge preserves the residue/atom order; the labels are the same as in the main universe
    lab_b = {}
    pm = plf.Molecule.from_mda(prot_b)
    for rid, r in pm.residues.items():
        k = prot_b.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
        lab_b[str(rid)] = int(u.atoms[int(ag.indices[k])].resindex)
    fp = plf.Fingerprint(interaction_list(a.criteria), vicinity_cutoff=7.0)
    fp.run(ub.trajectory[[0]], lig_b, prot_b, n_jobs=1, progress=False)
    df = fp.to_dataframe()
    seen = set()
    if not df.empty:
        df = df.T.groupby(level=["protein", "interaction"]).any().T
        for (lab, kind), v in df.iloc[0].items():
            if v:
                crit = "plip" if kind.endswith("PLIP") else "prolif"
                seen.add((lab_b[str(lab)], kind[:-4] if crit == "plip" else kind, crit))
    return seen


def compare_with_plip(plip, occ, tab, match, threshold, primary, chem, baseline, u, prot):
    pcol = f"occupancy_{primary}_%"
    other_crit = "prolif" if primary == "plip" else "plip"
    ocol = f"occupancy_{other_crit}_%"
    out, keys = [], set()
    res_formal_cache = {}

    def residue_has(resindex, pattern):
        key = (resindex, id(pattern))
        if key not in res_formal_cache:
            hit = False
            for rid, r in chem["pm"].residues.items():
                idx = prot.indices[r.GetAtomWithIdx(0).GetIntProp("_MDAnalysis_index")]
                if int(u.atoms[idx].resindex) == resindex:
                    hit = r.HasSubstructMatch(pattern)
                    break
            res_formal_cache[key] = hit
        return res_formal_cache[key]

    for r in plip.itertuples():
        row = {"PLIP_residue": f"{r.name}{r.no}{r.chain}", "PLIP_type": r.plip_type, "PLIP_contact_count": r.n_contacts,
               "MD_residue": "", "MD_interaction": "", pcol: np.nan}
        if ocol in occ.columns:
            row[ocol] = np.nan
        row.update({"first_half_%": np.nan, "second_half_%": np.nan, "seen_in_PLIP_structure": "",
                    "other_on_same_residue": "", "status": "", "note": ""})
        ri = match(r.no, r.name, r.chain)
        if ri is None:
            row["status"] = "NO MATCH"
            row["note"] = "there is no residue with this name at this number in the MD; check the numbering"
            out.append(row)
            continue
        row["MD_residue"] = tab.loc[ri, "label"]
        if not r.types:
            row["status"] = "not computed (water/metal)"
            out.append(row)
            continue
        for t in r.types:
            keys.add((ri, t))
        sub = occ[occ["resindex"] == ri]
        hit = sub[sub["interaction"].isin(r.types)].sort_values(pcol, ascending=False)
        other = sub[~sub["interaction"].isin(r.types)]
        row["other_on_same_residue"] = "; ".join(f"{k} {o:.0f}%" for k, o in zip(other["interaction"], other[pcol]) if o >= 10)
        if hit.empty:
            best_t, occv = r.types[0], 0.0
            row.update({pcol: 0.0, "first_half_%": 0.0, "second_half_%": 0.0})
            if ocol in occ.columns:
                row[ocol] = 0.0
        else:
            b = hit.iloc[0]
            best_t, occv = b["interaction"], float(b[pcol])
            row.update({"MD_interaction": best_t, pcol: occv, "first_half_%": b["first_half_%"], "second_half_%": b["second_half_%"]})
            if ocol in occ.columns:
                row[ocol] = float(hit[ocol].max())
        row["status"] = "conserved" if occv >= threshold else ("weak/transient" if occv >= 10 else "lost")
        notes = []
        # Does PLIP's charge assumption have a counterpart in the MD topology?
        if r.plip_type in ("salt_bridge", "pi_cation_interaction") and occv < threshold:
            need = []
            for t in r.types:
                if t in ("Cationic", "CationPi"):
                    need.append(("cation on the ligand", chem["lig_cation"]))
                if t == "Anionic":
                    need.append(("anion on the ligand", chem["lig_anion"]))
                if t == "Cationic":
                    need.append(("anion on the residue", residue_has(ri, chem["anion"])))
                if t in ("Anionic", "PiCation"):
                    need.append(("cation on the residue", residue_has(ri, chem["cat"])))
            missing = [n for n, okk in need if not okk]
            if missing and len(missing) == len(need) or any(not okk for _, okk in need):
                notes.append("no " + " and ".join(sorted(set(missing))) + " in the MD topology: PLIP ASSUMES this group is charged "
                             "(e.g. tertiary amine, histidine, carboxylic acid), the protonation in the MD differs")
                if occv < 10:
                    row["status"] = "definition difference (charge)"
        if baseline is not None:
            seen = any((ri, t, primary) in baseline for t in r.types)
            row["seen_in_PLIP_structure"] = "yes" if seen else "no"
            if not seen:
                notes.append("ProLIF does not see this interaction in the structure PLIP analysed either: a definition difference between the two tools")
                if row["status"] in ("lost", "weak/transient"):
                    row["status"] = "definition difference"
        if ocol in occ.columns and primary == "plip" and row["status"] == "conserved" and row[ocol] < 10:
            notes.append("present only with PLIP's loose criterion; with the strict criterion (ProLIF) almost never: weak contact")
        row["note"] = "; ".join(notes)
        out.append(row)
    return pd.DataFrame(out), keys


# --------------------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------------------
def plot_barcode(df, times_ns, occ, tab, out, primary, min_occ=10.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pcol = f"occupancy_{primary}_%"
    keep = occ[occ[pcol] >= min_occ]
    if keep.empty:
        keep = occ.head(10)
    rows, labels = [], []
    for r in keep.itertuples():
        key = (r.resindex, r.interaction, primary)
        if key in df.columns:
            rows.append(df[key].to_numpy())
            labels.append(f"{r.residue}  {r.interaction}  ({getattr(r, '_' + str(list(occ.columns).index(pcol) + 1)):.0f}%)")
    data = np.array(rows, dtype=float)
    cm = 1 / 2.54
    fig, ax = plt.subplots(figsize=(16 * cm, max(4, 0.55 * len(rows) + 2) * cm))
    # frames may not be equally spaced: draw each frame at its own time
    edges = np.concatenate([[times_ns[0]], (times_ns[1:] + times_ns[:-1]) / 2, [times_ns[-1]]]) if len(times_ns) > 1 \
        else np.array([times_ns[0] - 0.5, times_ns[0] + 0.5])
    ax.pcolormesh(edges, np.arange(len(rows) + 1), data, cmap="Greys", vmin=0, vmax=1, shading="flat")
    ax.set_ylim(len(rows), 0)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("Time (ns)", fontsize=8)
    ax.tick_params(axis="x", labelsize=7)
    for y in range(1, len(rows)):
        ax.axhline(y, color="white", lw=0.5)
    fig.tight_layout()
    fig.savefig(f"{out}_interactions.pdf")
    fig.savefig(f"{out}_interactions.png", dpi=300)
    plt.close(fig)


def write_plip_pdb(u, a, lig, prot_all, tab):
    """Writes the frame closest to the given time in the format PLIP will read correctly."""
    n = len(u.trajectory)
    t0, dt = u.trajectory[0].time, (u.trajectory.dt if n > 1 else 1.0)
    i = int(np.clip(round((a.write_frame * 1000.0 - t0) / dt), 0, n - 1))
    ts = u.trajectory[i]
    sel = prot_all | lig
    dropped = len(u.atoms) - len(sel)
    new = mda.Merge(sel)
    old_res = [u.residues[r] for r in sel.residues.resindices]
    lig_res = set(lig.residues.resindices)
    prot_letters = set(tab.loc[tab["protein"], "chain"]) - {""}
    lig_letter = next(c for c in "LXYZWVUTSRQPONMKJIHGFEDCBA" if c not in prot_letters)
    resnames, resids, chain_res, rec_res = [], [], [], []
    for r in old_res:
        row = tab.loc[r.resindex]
        if r.resindex in lig_res:
            resnames.append(row["resname"][:3])
            resids.append(int(row["pdb_no"]) % 10000)
            chain_res.append(lig_letter)
            rec_res.append("HETATM")
        else:
            resnames.append(norm_res(row["resname"]) if norm_res(row["resname"]) in STD_AA else row["resname"])
            resids.append(int(row["pdb_no"]))
            chain_res.append(row["chain"] or "A")
            rec_res.append("ATOM")
    new.residues.resnames = np.array(resnames, dtype=object)
    new.residues.resids = np.array(resids)
    per_atom = new.atoms.resindices
    if hasattr(new.atoms, "chainIDs"):
        new.atoms.chainIDs = np.array(chain_res, dtype=object)[per_atom]
    else:
        new.add_TopologyAttr("chainIDs", np.array(chain_res, dtype=object)[per_atom])
    if hasattr(new.atoms, "record_types"):
        new.atoms.record_types = np.array(rec_res, dtype=object)[per_atom]
    else:
        new.add_TopologyAttr("record_types", np.array(rec_res, dtype=object)[per_atom])
    new.dimensions = ts.dimensions
    path = f"{a.out}_frame.pdb"
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        new.atoms.write(path, bonds=None)
    renamed = sorted({row for row in tab.loc[tab["protein"], "resname"] if norm_res(row) != row and norm_res(row) in STD_AA})
    print(f"Written: {path}  (frame {i}, t = {ts.time/1000:.2f} ns, {len(sel)} atoms)")
    print(f"  ligand: HETATM, chain {lig_letter}; protein numbers are PDB numbers"
          + (f"; renamed residues: {', '.join(renamed)} -> standard name" if renamed else ""))
    if dropped:
        print(f"  WARNING: {dropped} atoms outside the protein and the ligand (water/ion/cofactor) were not written; "
              "PLIP does not report water bridges or metal interactions.")
    print(f"Now:  plip -f {path} -x -o plip_out   and then  --plip plip_out/..._report.xml --plip-pdb {path}")


def write_log(a, path, extra):
    lines = ["interaction_occupancy.py version 2", f"command: {' '.join(sys.argv)}",
             f"ProLIF {plf.__version__}, MDAnalysis {mda.__version__}, RDKit {Chem.rdBase.rdkitVersion}", ""]
    lines += LOG + [""]
    for crit in ("plip", "prolif"):
        if a.criteria in ("both", crit):
            lines.append(f"Criteria set '{crit}':")
            lines += ["  " + t for t in CRITERIA_TEXT[crit]]
    lines += ["", f"Conservation threshold: >= %{a.threshold:.0f} conserved, %10-{a.threshold:.0f} weak/transient, < %10 lost", ""]
    lines += extra + [""]
    lines.append(f"WARNINGS ({len(WARNINGS)}):")
    lines += [f"  {i + 1}. {w}" for i, w in enumerate(WARNINGS)] or ["  none"]
    lines += ["", "LIMITATIONS (what the script does not fix, to be kept in mind when interpreting):",
              "  - the 'plip' criteria set uses PLIP's thresholds and hydrophobic atom definition but is not the same as PLIP:",
              "    PLIP does not also report an H-bond between groups that form a salt bridge, it removes the hydrophobic",
              "    contacts between pi-stacking rings, it measures between charge centres in a salt bridge and counts some groups (tertiary amine,",
              "    histidine, carboxylic acid) as charged without looking at protonation. The H-bond donor/acceptor atom definitions also differ.",
              "    That is why producing the 'seen_in_PLIP_structure' column with --plip-pdb is the most reliable check.",
              "  - the comparison is at residue level: a different ligand atom on the same residue, or a backbone/side-chain",
              "    switch, counts as 'conserved'.",
              "  - water bridges and metal coordination are not computed.",
              "  - residues not recognised as protein (cofactor, non-standard amino acid) do not enter the analysis.",
              "  - if the protonation state of PLIP and of the MD differ (PLIP adds hydrogens) the H-bond directions can come out different."]
    open(path, "w").write("\n".join(lines) + "\n")


# --------------------------------------------------------------------------------------
def main():
    a = parse_args()
    u, pdb_no, src = load_universe(a.top, a.traj)
    ref_chains = None
    if a.numbering:
        pdb_no, ref_chains = apply_numbering_pdb(u, pdb_no, a.numbering)
        src = f"reference PDB ({a.numbering})"
    prot_all, lig = select_groups(u, a)
    tab = build_residue_table(u, pdb_no, ref_chains, prot_all)

    if a.write_frame is not None:
        write_plip_pdb(u, a, lig, prot_all, tab)
        return

    idx = frame_indices(u, a.begin, a.end, a.step)
    u.trajectory[idx[0]]
    prot = pocket_selection(u, prot_all, lig, a.cutoff)
    pr = tab[tab["protein"]]
    info(f"System: {len(u.atoms)} atoms, {len(u.trajectory)} frames; protein {prot_all.residues.n_residues} residues "
         f"({pr['label'].iloc[0]} ... {pr['label'].iloc[-1]}), pocket selection {prot.residues.n_residues} residues")
    info(f"Residue numbers: {src}" + (f"; ProLIF internal numbers are sequential ({pr['seq_no'].iloc[0]}-{pr['seq_no'].iloc[-1]})"
                                        if not np.array_equal(pr["seq_no"], pr["pdb_no"]) else ""))
    label2res, chem, liginfo = chemistry_check(u, lig, prot, tab)
    times_ns, qc = geometry_qc(u, idx, lig, prot, prot_all, a.begin, a.end)
    info(f"Analysed frames: {len(idx)}  ({times_ns[0]:.2f}-{times_ns[-1]:.2f} ns)")

    primary = "plip" if a.criteria in ("both", "plip") else "prolif"
    df = run_fingerprint(u.trajectory[idx], lig, prot, a.criteria, a.jobs, label2res, len(idx))
    occ = occupancy_table(df, tab, primary)
    pcol = f"occupancy_{primary}_%"
    extra = [f"Geometry check: broken ligand {qc['broken_ligand']}, broken protein {qc['broken_protein']}, "
             f"no contact {qc['no_contact']}, outside pocket {qc['outside_pocket']} frames (total {len(idx)})"]

    ts = pd.DataFrame({f"{tab.loc[r, 'label']}|{t}|{c}": df[(r, t, c)].to_numpy() for r, t, c in df.columns})
    ts.insert(0, "time_ns", times_ns)
    ts.insert(0, "frame", idx)
    ts.to_csv(f"{a.out}_time_series.csv", index=False)

    occ["present_in_PLIP"] = ""
    if a.plip:
        lig_names = {str(x).upper() for x in lig.residues.resnames}
        plip, site, site_tag = read_plip(a.plip, a.plip_hetid, lig_names)
        info(f"PLIP binding site: {site_tag}, {len(plip)} distinct interactions")
        if site["smiles"]:
            pm_ = Chem.MolFromSmiles(site["smiles"], sanitize=False)
            if pm_ is not None and pm_.GetNumHeavyAtoms() != chem["lm"].GetNumHeavyAtoms():
                warn(f"the PLIP ligand has {pm_.GetNumHeavyAtoms()} heavy atoms, the MD one {chem['lm'].GetNumHeavyAtoms()}: "
                     "they may not be the same molecule, or PLIP identified the ligand differently.")
        match, by_no = make_matcher(tab, a.offset, lig, u)
        verify_numbering(plip, site, tab, a.offset, match, by_no)
        baseline = baseline_frame(u, a, lig, prot, prot_all, label2res) if a.plip_pdb else None
        if not a.plip_pdb:
            warn("--plip-pdb was not given: whether ProLIF sees the same bonds in the structure PLIP analysed was not tested. "
                 "some of the 'lost' results may come from a definition difference between the two tools.")
        cmp_df, keys = compare_with_plip(plip, occ, tab, match, a.threshold, primary, chem, baseline, u, prot)
        cmp_df.to_csv(f"{a.out}_plip_comparison.csv", index=False, float_format="%.1f")
        occ["present_in_PLIP"] = ["yes" if (r, t) in keys else "no" for r, t in zip(occ["resindex"], occ["interaction"])]
        show = cmp_df.drop(columns=["note", "PLIP_contact_count"])
        print("\nStatus of the PLIP interactions in the MD:")
        print(show.to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        for r in cmp_df.itertuples():
            if getattr(r, "note"):
                print(f"  * {r.PLIP_residue} {r.PLIP_type}: {getattr(r, 'note')}")
        salt_res = {match(r.no, r.name, r.chain) for r in plip.itertuples() if r.plip_type == "salt_bridge"}
        new = occ[(occ[pcol] >= a.threshold) & (occ["present_in_PLIP"] == "no")].copy()
        if not new.empty:
            new["description"] = ["PLIP counts this as part of the salt bridge and does not also report an H-bond"
                               if (r in salt_res and t in ("HBDonor", "HBAcceptor")) else ""
                               for r, t in zip(new["resindex"], new["interaction"])]
            print(f"\nInteractions absent from PLIP but seen in the MD at >= %{a.threshold:.0f}:")
            print(new[["residue", "interaction"] + [c for c in new.columns if c.startswith("occupancy_")] + ["description"]]
                  .to_string(index=False, float_format=lambda x: f"{x:.1f}"))
        counts = cmp_df["status"].value_counts()
        extra.append("PLIP comparison summary: " + ", ".join(f"{k}: {v}" for k, v in counts.items()))

    occ.drop(columns=["resindex"]).to_csv(f"{a.out}_occupancy.csv", index=False, float_format="%.1f")
    print("\nMost frequent interactions:")
    print(occ.head(15)[["residue", "interaction"] + [c for c in occ.columns if c.startswith("occupancy_")]
                       + ["first_half_%", "second_half_%"]].to_string(index=False, float_format=lambda x: f"{x:.1f}"))
    plot_barcode(df, times_ns, occ, tab, a.out, primary)
    write_log(a, f"{a.out}_log.txt", extra)
    print(f"\nWritten: {a.out}_occupancy.csv, {a.out}_time_series.csv, {a.out}_interactions.pdf/.png, {a.out}_log.txt"
          + (f", {a.out}_plip_comparison.csv" if a.plip else ""))
    if WARNINGS:
        print(f"\n{len(WARNINGS)} WARNINGS; read the list in {a.out}_log.txt before using the results.")
    else:
        print("\nNo warnings.")


if __name__ == "__main__":
    main()
