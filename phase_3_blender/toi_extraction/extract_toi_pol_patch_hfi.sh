
#!/bin/bash
set -e

for freq in 100 143 217 353 545 857; do
    echo "=== Extracting polarized patch for ${freq} GHz ==="
    python3 extract_toi_pol_patch.py --freq $freq
done

echo "=== Done ==="
ls -lh "${NPY_POL_DIR:-../planck_npy/pol}"
