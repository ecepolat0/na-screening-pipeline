#!/usr/bin/env python3
"""
merge_receptor_ligand.py  (v2 - text based)

Merges the receptor PDB used for docking with every file in a ligand PDB
directory into a single complex PDB. PLIP wants the receptor and the ligand in
the SAME file, with the ligand as HETATM.

HOW IT DIFFERS FROM v1 (and WHY):
  1) The Biopython PDBParser/PDBIO round-trip was removed ENTIRELY.
     - If PDBParser sees two atoms with the SAME NAME in one residue, it
       SILENTLY DROPS the second one (with QUIET=True you do not even get a
       warning). Repeated atom names do occur in Obabel/Meeko output -> atoms
       lost from the ligand.
     - PDBIO DOES NOT WRITE CONECT records. Without CONECT, OpenBabel (the
       reader PLIP uses) guesses ligand bonds from distances; for strained
       rings and unusual valences in natural products the bond order and
       aromaticity can come out wrong -> pi-stacking, salt bridge and H-bond
       donor/acceptor assignments get corrupted.
  2) Element guessing was fixed. The v1 expression
        "".join(c for c in name if c.isalpha())[:1]
     turned Cl -> C, Br -> B (boron!), Se -> S. In halogenated natural products
     halogen-bond detection disappeared completely. Now the element field in
     columns 77-78 of the PDB is read first, and only if it is empty is the
     element guessed from a two-letter element table, with a warning.
  3) A chain ID clash is no longer just a warning: a free chain ID is picked
     automatically (in v1, if the receptor used Z, all 500 files failed).
  4) The receptor is processed ONCE, with no deepcopy per ligand -> much faster.
  5) --limit lets you do a small pilot run first.

CAUTION: pass the receptor that was ACTUALLY used for docking. If the hit list
comes from a re-docking against a corrected receptor (one that includes Ca2+),
pass that file; otherwise the Ca2+ coordinating residues are evaluated wrongly.
Also note that the residue NUMBERS you see in the PLIP output are the numbering
of this file (this is where any offset between crystal structures is decided).

Usage:
    python merge_receptor_ligand.py --receptor receptor.pdb \
        --ligand-dir top500_pdb --out-dir top500_complex_pdb --limit 5
    python merge_receptor_ligand.py --receptor receptor.pdb \
        --ligand-dir top500_pdb --out-dir top500_complex_pdb
"""

import argparse
import sys
from pathlib import Path

LIGAND_RESNAME = "LIG"
PREFERRED_CHAIN_IDS = "ZYXWVUTS"

TWO_LETTER_ELEMENTS = {
    "CL", "BR", "SI", "SE", "FE", "ZN", "MG", "MN", "NA", "CA", "CU", "CO",
    "NI", "AS", "AL", "LI", "SN", "SB", "TE", "PT", "AU", "HG", "PB", "IN",
    "GA", "GE", "MO", "AG", "CD", "BA", "SR", "RB", "CS", "ZR", "TI", "CR",
    "BE", "RU", "RH", "PD",
}


def _pad(line: str) -> str:
    return line.ljust(80)


def _serial(line: str):
    try:
        return int(line[6:11])
    except (ValueError, IndexError):
        return None


def guess_element(name_field: str) -> str:
    """
    PDB convention: for single-letter elements the atom name starts in column 14
    (column 13 is blank). Two-letter elements fill columns 13-14.
    """
    if name_field[:1] == " ":
        letters = "".join(c for c in name_field if c.isalpha())
        return letters[:1].upper() if letters else "C"
    two = name_field[:2].strip().upper()
    if two in TWO_LETTER_ELEMENTS:
        return two
    letters = "".join(c for c in name_field if c.isalpha())
    return letters[:1].upper() if letters else "C"


def read_pdb(path: Path):
    """Returns the ATOM/HETATM/TER and the CONECT lines separately."""
    atom_lines, conect_lines = [], []
    n_models = 0
    for raw in path.read_text(errors="replace").splitlines():
        if raw.startswith("MODEL"):
            n_models += 1
            continue
        if raw.startswith(("ATOM", "HETATM", "TER")):
            atom_lines.append(_pad(raw))
        elif raw.startswith("CONECT"):
            conect_lines.append(_pad(raw))
    return atom_lines, conect_lines, n_models


def renumber(lines, start=1):
    """Renumbers the serials sequentially from the start, returns an old->new map."""
    out, mapping = [], {}
    serial = start
    for line in lines:
        old = _serial(line)
        new_line = line[:6] + f"{serial:>5}" + line[11:]
        if line.startswith(("ATOM", "HETATM")) and old is not None:
            mapping[old] = serial
        serial += 1
        out.append(new_line)
    return out, mapping, serial


def remap_conect(conect_lines, mapping):
    """Translates the serials in the CONECT records to the new numbers."""
    out = []
    for line in conect_lines:
        nums, ok = [], True
        for i in range(6, 31, 5):
            field = line[i:i + 5].strip()
            if not field:
                continue
            try:
                n = int(field)
            except ValueError:
                ok = False
                break
            if n not in mapping:
                ok = False
                break
            nums.append(mapping[n])
        if ok and len(nums) >= 2:
            out.append("CONECT" + "".join(f"{n:>5}" for n in nums))
    return out


def build_ligand_block(lig_atom_lines, start_serial, chain_id, resname, resseq=1):
    """
    Rewrites the ligand ATOM/HETATM lines column by column:
    record -> HETATM, resname -> LIG, chain -> Z, resseq -> 1, altloc -> blank.
    The atom name, coordinates, occupancy/B-factor and element are PRESERVED.
    """
    out, mapping, guessed = [], {}, []
    serial = start_serial
    for line in lig_atom_lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        old = _serial(line)
        name = line[12:16]
        element = line[76:78].strip()
        if not element:
            element = guess_element(name)
            guessed.append((name.strip(), element))
        coords = line[30:54]
        if not coords.strip():
            raise ValueError(f"the coordinate field is empty: {line[:30]!r}")
        occ_b = line[54:66]
        if not occ_b.strip():
            occ_b = "  1.00  0.00"

        new_line = (
            "HETATM"
            + f"{serial:>5}"
            + " "
            + name
            + " "                      # altloc
            + f"{resname:>3}"
            + " "
            + chain_id
            + f"{resseq:>4}"
            + "    "                   # icode + 3 spaces
            + coords
            + occ_b
            + " " * 10                 # segid field
            + f"{element.upper():>2}"
            + "  "                     # charge
        )
        if old is not None:
            mapping[old] = serial
        serial += 1
        out.append(new_line)
    return out, mapping, serial, guessed


def main():
    ap = argparse.ArgumentParser(
        description="Merges receptor and ligand PDBs into a single file for PLIP")
    ap.add_argument("--receptor", required=True, help="the receptor PDB used for docking")
    ap.add_argument("--ligand-dir", required=True, help="ligand PDB directory")
    ap.add_argument("--out-dir", default="top500_complex_pdb", help="complex PDB output directory")
    ap.add_argument("--resname", default=LIGAND_RESNAME, help="ligand residue name (default: LIG)")
    ap.add_argument("--chain-id", default=None, help="ligand chain ID (default: the first free one)")
    ap.add_argument("--limit", type=int, default=0, help="process only the first N ligands (for a pilot)")
    args = ap.parse_args()

    receptor_path = Path(args.receptor)
    if not receptor_path.is_file():
        sys.exit(f"[ERROR] receptor not found: {receptor_path}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # --- prepare the receptor ONCE ---
    rec_atoms, rec_conects, n_models = read_pdb(receptor_path)
    if not rec_atoms:
        sys.exit(f"[ERROR] there is no ATOM/HETATM line in {receptor_path}")
    if n_models > 1:
        print(f"[WARNING] the receptor has {n_models} MODELs; they will be merged into one")

    rec_lines, rec_map, next_serial = renumber(rec_atoms, start=1)
    rec_conect_lines = remap_conect(rec_conects, rec_map)

    used_chains = {ln[21] for ln in rec_lines if ln.startswith(("ATOM", "HETATM"))}
    if args.chain_id:
        chain_id = args.chain_id
        if chain_id in used_chains:
            sys.exit(f"[ERROR] chain '{chain_id}' is already used in the receptor")
    else:
        free = [c for c in PREFERRED_CHAIN_IDS if c not in used_chains]
        if not free:
            sys.exit("[ERROR] no free chain ID found, set one by hand with --chain-id")
        chain_id = free[0]

    n_het = sum(1 for ln in rec_lines if ln.startswith("HETATM"))
    print(f"Receptor: {len(rec_lines)} lines, {n_het} HETATM, chains={sorted(used_chains)}")
    print(f"Ligand chain ID = '{chain_id}', resname = '{args.resname}'")
    if n_het:
        het_names = sorted({ln[17:20].strip() for ln in rec_lines if ln.startswith("HETATM")})
        print(f"  receptor HETATM types: {het_names}")
        print("  -> PLIP may report some of these as a SEPARATE ligand "
              f"(metal ions in particular). Select the '{args.resname}' binding site in the XML.")

    receptor_block = "\n".join(ln.rstrip() for ln in rec_lines)

    # --- ligands ---
    ligand_files = sorted(Path(args.ligand_dir).glob("*.pdb"))
    if not ligand_files:
        sys.exit(f"[ERROR] there is no .pdb file in {args.ligand_dir}")
    if args.limit:
        ligand_files = ligand_files[:args.limit]
        print(f"[PILOT] only the first {len(ligand_files)} ligands will be processed")

    n_ok = n_fail = 0
    no_conect, guessed_any = [], set()

    for lig_path in ligand_files:
        try:
            lig_atoms, lig_conects, _ = read_pdb(lig_path)
            lig_atoms = [ln for ln in lig_atoms if not ln.startswith("TER")]
            if not lig_atoms:
                raise ValueError("no atoms found")

            lig_block, lig_map, _, guessed = build_ligand_block(
                lig_atoms, next_serial, chain_id, args.resname)
            lig_conect_lines = remap_conect(lig_conects, lig_map)

            if not lig_conect_lines:
                no_conect.append(lig_path.name)
            for nm, el in guessed:
                guessed_any.add((nm, el))

            body = [receptor_block]
            body.extend(ln.rstrip() for ln in lig_block)
            body.append("TER")
            body.extend(rec_conect_lines)
            body.extend(lig_conect_lines)
            body.append("END")

            out_path = out_dir / f"{lig_path.stem}_complex.pdb"
            out_path.write_text("\n".join(body) + "\n")
            n_ok += 1
        except Exception as e:
            print(f"[ERROR] {lig_path.name}: {e}")
            n_fail += 1

    print(f"\n{n_ok} complexes created, {n_fail} failed.")
    print(f"Output directory: {out_dir}")
    if no_conect:
        print(f"\n[WARNING] {len(no_conect)} ligands have NO CONECT records "
              f"(e.g. {no_conect[:3]}). OpenBabel will guess the bonds from distances; "
              "for natural products there is a risk of bond-order/aromaticity errors.")
        print("        Fix: when producing the ligand PDBs with 'obabel -ipdbqt x.pdbqt -opdb -O x.pdb' "
              "verify that CONECT is written.")
    if guessed_any:
        print(f"\n[WARNING] for {len(guessed_any)} atom names the element column (77-78) was empty, "
              "so it was guessed:")
        for nm, el in sorted(guessed_any)[:15]:
            print(f"        {nm!r} -> {el}")
        print("        For molecules containing halogens/sulfur you MUST verify this by eye.")


if __name__ == "__main__":
    main()
