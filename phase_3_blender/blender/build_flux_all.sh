 
#!/bin/bash
# build_flux_all.sh — build all 9 flux shells

export NPY_DIR="${NPY_DIR:-../planck_npy}"
export OUT_BLEND="${OUT_BLEND:-./flux}"

for shell in LFI27M LFI24M LFI18M HFI100 HFI143 HFI217 HFI353 HFI545 HFI857; do
    echo "=== Building flux: $shell ==="
    blender --background --python build_flux.py -- --shell "$shell" --n 25000000
done

echo "=== Done ==="
ls -lh "${OUT_BLEND}"/*.blend
