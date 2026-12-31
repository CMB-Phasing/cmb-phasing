 
#!/bin/bash
# run_phase2_bmode.sh — R/√N waveform on all 36 foreground maps

export BASE="${BASE:-./planck}"
export RESULTS="${RESULTS:-./Phase2_Results}"
JOBS="${JOBS:-2}"

METHODS=("cmd" "nilc" "sevem" "smica")
FREQS=("030" "044" "070" "100" "143" "217" "353" "545" "857")

for method in "${METHODS[@]}"; do
    for freq in "${FREQS[@]}"; do
        echo "${method}_${freq}"
    done
done | xargs -P $JOBS -I {} bash -c '
    echo "=== {} ==="
    python3 phase2_bmode.py --map {}
    python3 phase2_bmode.py --map {} --cs
    python phase2_emode.py --map {}
    python phase2_emode.py --map {} --cs
    echo "=== DONE {} ==="
'

echo "=== All done ==="
ls -lh ${RESULTS}/*/*/*.png 2>/dev/null | wc -l
