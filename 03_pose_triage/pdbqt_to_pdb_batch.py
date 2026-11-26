#!/usr/bin/env python3
"""
pdbqt_to_pdb_batch.py

Converts the single-pose PDBQT files produced by extract_best_pose.py
(top500_best_pose_pdbqt/) to PDB format with OpenBabel, for PLIP input.

Usage:
    python pdbqt_to_pdb_batch.py --in-dir top500_best_pose_pdbqt --out-dir top500_pdb
    python pdbqt_to_pdb_batch.py --in-dir top500_best_pose_pdbqt --out-dir top500_pdb --jobs 4
"""

import argparse
import subprocess
from pathlib import Path


def convert_one(pdbqt_path: Path, out_dir: Path):
    pdb_path = out_dir / (pdbqt_path.stem + ".pdb")
    result = subprocess.run(
        ["obabel", str(pdbqt_path), "-O", str(pdb_path)],
        capture_output=True,
        text=True,
    )
    ok = result.returncode == 0 and pdb_path.exists()
    return pdbqt_path.name, ok, result.stderr.strip()


def main():
    parser = argparse.ArgumentParser(description="Batch PDBQT -> PDB conversion (OpenBabel)")
    parser.add_argument("--in-dir", required=True, help="output directory of extract_best_pose.py")
    parser.add_argument("--out-dir", default="top500_pdb", help="PDB output directory")
    parser.add_argument("--jobs", type=int, default=1, help="number of parallel jobs (default: 1, sequential)")
    args = parser.parse_args()

    in_dir = Path(args.in_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pdbqt_files = sorted(in_dir.glob("*.pdbqt"))
    if not pdbqt_files:
        print(f"[ERROR] no .pdbqt file found in {in_dir}")
        return

    failed = []

    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        with ProcessPoolExecutor(max_workers=args.jobs) as executor:
            futures = {executor.submit(convert_one, p, out_dir): p for p in pdbqt_files}
            for future in as_completed(futures):
                name, ok, err = future.result()
                if not ok:
                    failed.append((name, err))
    else:
        for p in pdbqt_files:
            name, ok, err = convert_one(p, out_dir)
            if not ok:
                failed.append((name, err))

    print(f"\n{len(pdbqt_files) - len(failed)}/{len(pdbqt_files)} files converted successfully.")
    if failed:
        print(f"\n{len(failed)} files failed:")
        for name, err in failed:
            print(f"  - {name}: {err}")


if __name__ == "__main__":
    main()
