"""
Batch SDF -> PDBQT conversion (Meeko, rigid_macrocycles=True).
Runs in parallel over multiple cores with multiprocessing.Pool.

No need to split the library into N chunks by hand first:
Pool.imap_unordered hands work out to the worker processes dynamically, so
load stays balanced even when some molecules take much longer than others.

Meeko version note: the rigid_macrocycles argument requires >=0.4.0.
On older versions (<=0.3.x) use macrocycle=False instead.
Check with: pip show meeko
"""

import os
import re
import multiprocessing as mp
from rdkit import Chem
from meeko import MoleculePreparation, PDBQTWriterLegacy

# ===========================================================================
# CONFIG -- edit for your own project
# ===========================================================================
INPUT_SDF = "library_gypsum.sdf"       # the Gypsum-DL output (whole library, one file)
OUTPUT_DIR = "pdbqt_output"            # Vina-GPU --ligand_directory will point here
N_WORKERS = 16                         # parallel processes; set to your core count
LOG_FILE = "meeko_errors.log"          # molecules that failed to convert
CHUNKSIZE = 8                          # molecules handed to a worker at a time
# ===========================================================================

os.makedirs(OUTPUT_DIR, exist_ok=True)


def safe_filename(name: str) -> str:
    """Strips characters that cause trouble in filenames (spaces, specials)."""
    name = name.strip() or "unnamed"
    return re.sub(r"[^\w\-.]", "_", name)


def convert_one(args):
    """Converts a single molecule (passed as a molblock string) to PDBQT.
    It is passed as a string because sending a string between processes is
    safer and more consistent than pickling RDKit Mol objects."""
    name, molblock = args
    out_path = os.path.join(OUTPUT_DIR, f"{safe_filename(name)}.pdbqt")

    try:
        mol = Chem.MolFromMolBlock(molblock, removeHs=False)
        if mol is None:
            return (name, False, "RDKit could not parse the molblock (None mol)")

        preparator = MoleculePreparation(rigid_macrocycles=True)
        mol_setups = preparator.prepare(mol)

        if not mol_setups:
            return (name, False, "prepare() returned an empty setup list")

        setup = mol_setups[0]
        pdbqt_string, is_ok, err_msg = PDBQTWriterLegacy.write_string(setup)
        if not is_ok:
            return (name, False, f"PDBQT write failed: {err_msg}")

        with open(out_path, "w") as f:
            f.write(pdbqt_string)
        return (name, True, None)

    except Exception as e:
        return (name, False, f"unexpected error: {e}")


def main():
    tasks = []
    suppl = Chem.SDMolSupplier(INPUT_SDF, removeHs=False, sanitize=True)
    for idx, mol in enumerate(suppl):
        if mol is None:
            print(f"[WARNING] molecule #{idx} did not parse from the source SDF at all, skipping")
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{idx}"
        molblock = Chem.MolToMolBlock(mol)
        tasks.append((name, molblock))

    print(f"Converting {len(tasks)} molecules in parallel across {N_WORKERS} processes...")

    ok_count = 0
    fail_log = []

    with mp.Pool(N_WORKERS) as pool:
        for name, success, err in pool.imap_unordered(convert_one, tasks, chunksize=CHUNKSIZE):
            if success:
                ok_count += 1
            else:
                fail_log.append((name, err))

    print(f"Done: {ok_count}/{len(tasks)} succeeded, {len(fail_log)} failed")

    if fail_log:
        with open(LOG_FILE, "w") as f:
            for name, err in fail_log:
                f.write(f"{name}\t{err}\n")
        print(f"Failures written to {LOG_FILE}")


if __name__ == "__main__":
    main()
