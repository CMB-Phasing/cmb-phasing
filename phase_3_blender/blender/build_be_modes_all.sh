 
#!/bin/bash
set -e

export NPY_DIR="${NPY_DIR:-../planck_npy/pol}"
export MODE_NPY="${MODE_NPY:-../planck_npy/modes}"
export OUT_BLEND="${OUT_BLEND:-./be_modes}"

mkdir -p "${MODE_NPY}" "${OUT_BLEND}"

FREQS=(30 44 70 100 143 217 353 545 857)

for freq in "${FREQS[@]}"; do
    f_pad=$(printf "%03d" "$freq")
    emode_blend="${OUT_BLEND}/${freq}ghz_emode.blend"
    bmode_blend="${OUT_BLEND}/${freq}ghz_bmode.blend"
    emode_npy="${MODE_NPY}/TOI_MODE_${freq}ghz_emode.npy"
    bmode_npy="${MODE_NPY}/TOI_MODE_${freq}ghz_bmode.npy"

    # 1. Skip entire frequency if Blender shells are already built
    if [[ -f "$emode_blend" && -f "$bmode_blend" ]]; then
        echo "=== SKIP ${freq} GHz (unblurred E & B Blender shells already exist) ==="
        continue
    fi

    # 2. Skip frequency if raw polarized telemetry isn't extracted yet
    if ! ls "${NPY_DIR}/TOI_${f_pad}_"*_pol.npy >/dev/null 2>&1; then
        echo "=== SKIP ${freq} GHz (raw TOI pol .npy not extracted yet) ==="
        continue
    fi

    echo "========================================"
    # 3. Only run slow NSIDE=2048 solve if the .npy files aren't already on disk
    if [[ ! -f "$emode_npy" || ! -f "$bmode_npy" ]]; then
        echo "=== [1/2] Solving unblurred NSIDE=2048 (I,Q,U) -> (E,B) for ${freq} GHz ==="
        python3 ../toi_extraction/solve_be_modes.py --freq "$freq"
    else
        echo "=== [1/2] SKIP solve for ${freq} GHz (NSIDE=2048 .npy already exists) ==="
    fi

    # 4. Build the 3D Blender shells using build_be_modes.py (no healpy needed)
    echo "=== [2/2] Building 3D Blender unblurred E & B shells for ${freq} GHz ==="
    blender --background --python build_be_modes.py -- --freq "$freq" --mode emode
    blender --background --python build_be_modes.py -- --freq "$freq" --mode bmode
done

echo "=== Done ==="
ls -lh "${OUT_BLEND}"/*.blend 2>/dev/null || true
