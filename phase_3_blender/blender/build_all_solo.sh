 
#!/bin/bash
# build_all_solo.sh — build each shell as its own .blend file
# adjust --n for number of points in blender | default = 10_000_000

export NPY_DIR="./planck_npy"
export OUT_BLEND="./raw"

for shell in LFI27M LFI24M LFI18M HFI100 HFI143 HFI217 HFI353 HFI545 HFI857; do
    echo "=== Building $shell ==="
    blender --background --python frequencies_single.py -- --shell "$shell" --n 10000000
done

echo "=== Done ==="
ls -lh "${BLEND_DIR}"/*.blend
