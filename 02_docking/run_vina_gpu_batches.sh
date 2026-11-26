#!/bin/bash
# Runs the ligand batches through Vina-GPU one after another.
# Each finished batch leaves a .done file behind; if the script is interrupted
# (crash, OOM, power cut) it resumes where it stopped and does not re-run
# batches that already completed.
#
# EDIT THE PATHS/FLAGS BELOW FOR YOUR OWN VINA-GPU INSTALL.
# In particular --receptor / --ligand_directory / --output_directory / --thread
# differ between forks (Vina-GPU 2.0, QuickVina2-GPU-2.1 etc.)
# -- confirm them with "./Vina-GPU --help".

set -euo pipefail

# ===========================================================================
# CONFIG -- edit for your own project
# ===========================================================================
VINA_GPU_BIN="/path/to/Vina-GPU"      # full path to the executable
RECEPTOR="/path/to/receptor.pdbqt"
BATCH_DIR="batches"                   # output of split_into_batches.py
OUT_DIR="results"
THREADS=8000                          # Vina-GPU's internal GPU parallelism setting
                                       # (not the ligand count -- a separate knob)
# ===========================================================================

mkdir -p "$OUT_DIR"

for batch in "$BATCH_DIR"/batch_*/; do
    batch_name=$(basename "$batch")
    out_sub="$OUT_DIR/$batch_name"
    mkdir -p "$out_sub"

    if [ -f "$out_sub/.done" ]; then
        echo "[skipped]  $batch_name already completed"
        continue
    fi

    n_ligand=$(find "$batch" -name "*.pdbqt" | wc -l | tr -d ' ')
    echo "[starting] $batch_name  ($n_ligand ligands)"

    "$VINA_GPU_BIN" \
        --receptor "$RECEPTOR" \
        --ligand_directory "$batch" \
        --output_directory "$out_sub" \
        --thread "$THREADS" \
        > "$out_sub/run.log" 2>&1

    touch "$out_sub/.done"
    echo "[done]     $batch_name"
done

echo "All batches completed."
