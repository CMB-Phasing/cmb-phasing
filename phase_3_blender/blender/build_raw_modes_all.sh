 
#!/bin/bash
set -e

export NPY_DIR="${NPY_DIR:-../planck_npy/pol}"
export OUT_BLEND="${OUT_BLEND:-./raw_modes}"

FREQS=(30 44 70 100 143 217 353 545 857)

for freq in "${FREQS[@]}"; do
    f_pad=$(printf "%03d" "$freq")
    diff_blend="${OUT_BLEND}/${freq}ghz_poldiff.blend"
    curl_blend="${OUT_BLEND}/${freq}ghz_polcurl.blend"

    if [[ -f "$diff_blend" && -f "$curl_blend" ]]; then
        echo "=== SKIP ${freq} GHz (raw pol Blender shells already exist) ==="
        continue
    fi

    if ! ls "${NPY_DIR}/TOI_${f_pad}_"*_pol.npy >/dev/null 2>&1; then
        echo "=== SKIP ${freq} GHz (raw TOI pol .npy not extracted yet) ==="
        continue
    fi

    echo "========================================"
    echo "=== Building raw-TOI horn-difference shells for ${freq} GHz ==="
    blender --background --python build_raw_modes.py -- --freq "$freq"
done

echo "=== Done ==="
ls -lh "${OUT_BLEND}"/*pol*.blend 2>/dev/null || true
