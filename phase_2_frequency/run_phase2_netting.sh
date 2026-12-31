#!/bin/bash
# P2_polarity_netting.sh — Run polarity netting on all 36 foreground maps, 2 at a time.
# Usage: chmod +x run_all.sh && ./run_all.sh

export BASE="${BASE:-./planck}"
export RESULTS="${RESULTS:-./Phase2_Results}"

MAPS=(
    cmd_030  cmd_044  cmd_070  cmd_100  cmd_143  cmd_217  cmd_353  cmd_545  cmd_857
    nilc_030 nilc_044 nilc_070 nilc_100 nilc_143 nilc_217 nilc_353 nilc_545 nilc_857
    sevem_030 sevem_044 sevem_070 sevem_100 sevem_143 sevem_217 sevem_353 sevem_545 sevem_857
    smica_030 smica_044 smica_070 smica_100 smica_143 smica_217 smica_353 smica_545 smica_857
)

printf '%s\n' "${MAPS[@]}" | xargs -P 2 -I {} bash -c '
    echo "=== START {} ==="
    python3 phase2_netting_v2.py --map {} && \
    python3 phase2_netting_v2.py --map {} --cs && \
    python3 phase2_netting_v3.py --map {} && \
    python3 phase2_netting_v3.py --map {} --cs
    echo "=== DONE  {} ==="
'
