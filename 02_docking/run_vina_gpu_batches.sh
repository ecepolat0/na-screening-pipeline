#!/bin/bash
# 8000'lik batch'leri sirayla Vina-GPU ile calistirir.
# Her batch bitince .done dosyasi birakir; script yarida kesilirse
# (crash, OOM, elektrik vs.) kaldigi yerden devam eder, tamamlanmis
# batch'leri tekrar calistirmaz.
#
# ASAGIDAKI YOLLARI/BAYRAKLARI KENDI VINA-GPU KURULUMUNA GORE DUZENLE.
# Ozellikle --receptor / --ligand_directory / --output_directory / --thread
# bayraklari kullandigin fork'a (Vina-GPU 2.0, QuickVina2-GPU-2.1 vb.)
# gore degisebilir -- "./Vina-GPU --help" ile dogrula.

set -euo pipefail

VINA_GPU_BIN="/path/to/Vina-GPU"      # calistirilabilir dosyanin tam yolu
RECEPTOR="/path/to/receptor.pdbqt"
BATCH_DIR="batches"                   # split_into_batches.py'nin ciktisi
OUT_DIR="results"
THREADS=8000                          # Vina-GPU'nun ic GPU paralellik parametresi
                                       # (ligand sayisiyla karistirma, ayri bir ayar)

mkdir -p "$OUT_DIR"

for batch in "$BATCH_DIR"/batch_*/; do
    batch_name=$(basename "$batch")
    out_sub="$OUT_DIR/$batch_name"
    mkdir -p "$out_sub"

    if [ -f "$out_sub/.done" ]; then
        echo "[atlandi]  $batch_name zaten tamamlanmis"
        continue
    fi

    n_ligand=$(find "$batch" -name "*.pdbqt" | wc -l | tr -d ' ')
    echo "[basliyor] $batch_name  ($n_ligand ligand)"

    "$VINA_GPU_BIN" \
        --receptor "$RECEPTOR" \
        --ligand_directory "$batch" \
        --output_directory "$out_sub" \
        --thread "$THREADS" \
        > "$out_sub/run.log" 2>&1

    touch "$out_sub/.done"
    echo "[bitti]    $batch_name"
done

echo "Tum batch'ler tamamlandi."
