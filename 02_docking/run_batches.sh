#!/bin/bash
# ============================================================
# Sequential batch runner for QuickVina2-GPU-2-1.
# Runs the config files one after another, keeps a separate log for each,
# and carries on with the remaining batches if one fails (segfault etc.).
# ============================================================

# ===========================================================================
# CONFIG 1) LIST THE CONFIG FILES HERE, IN ORDER
# One line per batch config .txt. Replace with your own filenames.
# ===========================================================================
CONFIGS=(
    ~/docking/receptor_docking_batch1.txt
    ~/docking/receptor_docking_batch2.txt
    ~/docking/receptor_docking_batch3.txt
    ~/docking/receptor_docking_batch4.txt
    ~/docking/receptor_docking_batch5.txt
)

# ===========================================================================
# CONFIG 2) SETTINGS
# ===========================================================================
LOG_DIR=~/docking/run_logs      # where the logs are kept
PAUSE_BETWEEN_BATCHES=30                     # pause between batches (s) - lets the GPU/RAM recover
BINARY="QuickVina2-GPU-2-1"
# ===========================================================================

mkdir -p "$LOG_DIR"

TOTAL=${#CONFIGS[@]}
i=0

# Arrays for the summary table
declare -a SUMMARY_NAME
declare -a SUMMARY_STATUS
declare -a SUMMARY_DURATION

for CONFIG in "${CONFIGS[@]}"; do
    i=$((i+1))
    CONFIG_EXPANDED=$(eval echo "$CONFIG")   # expand the ~
    NAME=$(basename "$CONFIG_EXPANDED" .txt)
    TIMESTAMP=$(date +%Y%m%d_%H%M%S)
    LOG_FILE="$LOG_DIR/${NAME}_${TIMESTAMP}.log"

    echo "==================================================="
    echo "[$i/$TOTAL] Starting: $CONFIG_EXPANDED"
    echo "Log file: $LOG_FILE"

    if [ ! -f "$CONFIG_EXPANDED" ]; then
        echo "[$i/$TOTAL] SKIPPED: config file not found -> $CONFIG_EXPANDED"
        SUMMARY_NAME+=("$NAME")
        SUMMARY_STATUS+=("NO FILE")
        SUMMARY_DURATION+=("-")
        continue
    fi

    START=$(date +%s)
    "$BINARY" --config "$CONFIG_EXPANDED" > "$LOG_FILE" 2>&1
    EXIT_CODE=$?
    END=$(date +%s)
    DURATION=$((END - START))

    if [ $EXIT_CODE -eq 0 ]; then
        echo "[$i/$TOTAL] FINISHED: $NAME - Time: ${DURATION}s"
        SUMMARY_STATUS+=("OK")
    else
        echo "[$i/$TOTAL] ERROR (exit code $EXIT_CODE): $NAME - Time: ${DURATION}s"
        echo "   -> check the log file: $LOG_FILE"
        SUMMARY_STATUS+=("ERROR ($EXIT_CODE)")
    fi
    SUMMARY_NAME+=("$NAME")
    SUMMARY_DURATION+=("${DURATION}s")
    echo "==================================================="

    # Pause briefly unless this was the last batch
    if [ $i -lt $TOTAL ]; then
        echo "Waiting ${PAUSE_BETWEEN_BATCHES}s before the next batch..."
        sleep "$PAUSE_BETWEEN_BATCHES"
    fi
done

echo ""
echo "==================== SUMMARY ===================="
for j in "${!SUMMARY_NAME[@]}"; do
    printf "%-30s %-15s %s\n" "${SUMMARY_NAME[$j]}" "${SUMMARY_STATUS[$j]}" "${SUMMARY_DURATION[$j]}"
done
echo "================================================"
echo "All batches completed."
