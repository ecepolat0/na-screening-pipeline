#!/usr/bin/env python3
"""
35 bin ligandlik PDBQT klasorunu N'li batch'lere boler.
Kopyalama yerine symlink kullanir, disk alani israf etmez.
Tekrar calistirinca zaten olusturulmus symlink'leri atlar (idempotent).

Kullanim:
    python split_into_batches.py /yol/ligandlar /yol/batches --batch-size 8000
"""

import os
import math
import argparse
from pathlib import Path


def split_into_batches(src_dir: Path, batch_dir: Path, batch_size: int, pattern: str = "*.pdbqt"):
    ligand_files = sorted(src_dir.glob(pattern))
    total = len(ligand_files)

    if total == 0:
        raise SystemExit(f"'{src_dir}' icinde '{pattern}' desenine uyan dosya bulunamadi.")

    n_batches = math.ceil(total / batch_size)
    batch_dir.mkdir(parents=True, exist_ok=True)

    print(f"Toplam ligand : {total}")
    print(f"Batch boyutu  : {batch_size}")
    print(f"Batch sayisi  : {n_batches}")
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

        print(f"{batch_path.name}: {len(chunk)} ligand ({linked} yeni symlink olusturuldu)")

    print("\nBitti. Simdi run_vina_gpu_batches.sh ile calistirabilirsin.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Ligand klasorunu batch'lere bol (symlink ile)")
    parser.add_argument("src_dir", type=Path, help="35 bin ligandin oldugu klasor")
    parser.add_argument("batch_dir", type=Path, help="Batch klasorlerinin olusturulacagi yer")
    parser.add_argument("--batch-size", type=int, default=8000)
    parser.add_argument("--pattern", type=str, default="*.pdbqt", help="Ligand dosya deseni")
    args = parser.parse_args()

    split_into_batches(args.src_dir, args.batch_dir, args.batch_size, args.pattern)
