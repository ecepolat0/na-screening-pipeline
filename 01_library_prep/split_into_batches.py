#!/usr/bin/env python3
"""
Splits a large PDBQT directory (tens of thousands of ligands) into batches of N.

Uses symlinks instead of copies, so no disk space is wasted.
Re-running skips symlinks that already exist (idempotent).

Usage:
    python split_into_batches.py /path/to/ligands /path/to/batches --batch-size 8000
"""

import os
import math
import argparse
from pathlib import Path


def split_into_batches(src_dir: Path, batch_dir: Path, batch_size: int, pattern: str = "*.pdbqt"):
    ligand_files = sorted(src_dir.glob(pattern))
    total = len(ligand_files)

    if total == 0:
        raise SystemExit(f"no file matching '{pattern}' found in '{src_dir}'.")

    n_batches = math.ceil(total / batch_size)
    batch_dir.mkdir(parents=True, exist_ok=True)

    print(f"Total ligands : {total}")
    print(f"Batch size    : {batch_size}")
    print(f"Batch count   : {n_batches}")
    print()

    for i in range(n_batches):
        batch_path = batch_dir / f"batch_{i+1:03d}"
        batch_path.mkdir(exist_ok=True)

        chunk = ligand_files[i * batch_size : (i + 1) * batch_size]
        linked = 0
        for lig in chunk:
            link_path = batch_path / lig.name
            if not link_path.exists():
                os.symlink(lig.resolve(), link_path)
                linked += 1

        print(f"{batch_path.name}: {len(chunk)} ligands ({linked} new symlinks created)")

    print("\nDone. You can now run run_vina_gpu_batches.sh.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Split a ligand directory into batches (via symlinks)")
    parser.add_argument("src_dir", type=Path, help="directory holding all ligand files")
    parser.add_argument("batch_dir", type=Path, help="where the batch directories will be created")
    parser.add_argument("--batch-size", type=int, default=8000)
    parser.add_argument("--pattern", type=str, default="*.pdbqt", help="ligand filename pattern")
    args = parser.parse_args()

    split_into_batches(args.src_dir, args.batch_dir, args.batch_size, args.pattern)
