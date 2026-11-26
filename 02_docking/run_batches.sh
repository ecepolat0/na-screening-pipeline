#!/bin/bash
# ============================================================
# QuickVina2-GPU-2-1 icin sirali batch calistirma scripti
# 5 config dosyasini sirayla calistirir, her biri icin log tutar,
# biri hata verirse (segfault vb.) diger batch'lere devam eder.
# ============================================================

# ---- 1) CONFIG DOSYALARINI BURAYA SIRAYLA YAZ ----
# Her satir bir batch'in config txt'i. Kendi dosya adlarinla degistir.
CONFIGS=(
    ~/docking/3ti3_docking_batch1.txt
    ~/docking/3ti3_docking_batch2.txt
    ~/docking/3ti3_docking_batch3.txt
    ~/docking/3ti3_docking_batch4.txt
    ~/docking/3ti3_docking_batch5.txt
)

# ---- 2) AYARLAR ----
LOG_DIR=~/docking/run_logs      # loglarin tutulacagi klasor
PAUSE_BETWEEN_BATCHES=30                     # batch'ler arasi bekleme (sn) - GPU/RAM'in toparlanmasi icin
BINARY="QuickVina2-GPU-2-1"

mkdir -p "$LOG_DIR"

TOTAL=${#CONFIGS[@]}
i=0

# Ozet tablosu icin diziler
declare -a SUMMARY_NAME
declare -a SUMMARY_STATUS
declare -a SUMMARY_DURATION

for CONFIG in "${CONFIGS[@]}"; do
    i=$((i+1))
    CONFIG_EXPANDED=$(eval echo "$CONFIG")   # ~ isaretini genislet
    NAME=$(basename "$CONFIG_EXPANDED" .txt)
    TIMESTAMP=$(date +%Y%m%d_%H%M%S)
    LOG_FILE="$LOG_DIR/${NAME}_${TIMESTAMP}.log"

    echo "==================================================="
    echo "[$i/$TOTAL] Basliyor: $CONFIG_EXPANDED"
    echo "Log dosyasi: $LOG_FILE"

    if [ ! -f "$CONFIG_EXPANDED" ]; then
        echo "[$i/$TOTAL] ATLANDI: config dosyasi bulunamadi -> $CONFIG_EXPANDED"
        SUMMARY_NAME+=("$NAME")
        SUMMARY_STATUS+=("DOSYA YOK")
        SUMMARY_DURATION+=("-")
        continue
    fi

    START=$(date +%s)
    "$BINARY" --config "$CONFIG_EXPANDED" > "$LOG_FILE" 2>&1
    EXIT_CODE=$?
    END=$(date +%s)
    DURATION=$((END - START))

    if [ $EXIT_CODE -eq 0 ]; then
        echo "[$i/$TOTAL] BITTI: $NAME - Sure: ${DURATION}sn"
        SUMMARY_STATUS+=("OK")
    else
        echo "[$i/$TOTAL] HATA (exit code $EXIT_CODE): $NAME - Sure: ${DURATION}sn"
        echo "   -> Log dosyasini kontrol et: $LOG_FILE"
        SUMMARY_STATUS+=("HATA ($EXIT_CODE)")
    fi
    SUMMARY_NAME+=("$NAME")
    SUMMARY_DURATION+=("${DURATION}sn")
    echo "==================================================="

    # Son batch degilse arada biraz bekle
    if [ $i -lt $TOTAL ]; then
        echo "Sonraki batch'e gecmeden once ${PAUSE_BETWEEN_BATCHES}sn bekleniyor..."
        sleep "$PAUSE_BETWEEN_BATCHES"
    fi
done

echo ""
echo "==================== OZET ===================="
for j in "${!SUMMARY_NAME[@]}"; do
    printf "%-30s %-15s %s\n" "${SUMMARY_NAME[$j]}" "${SUMMARY_STATUS[$j]}" "${SUMMARY_DURATION[$j]}"
done
echo "================================================"
echo "Tum batch'ler tamamlandi."
