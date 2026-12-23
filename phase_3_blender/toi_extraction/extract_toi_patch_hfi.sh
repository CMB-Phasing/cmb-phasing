 
#!/bin/bash

for pair in "100 HFI100" "143 HFI143" "217 HFI217" "353 HFI353" "545 HFI545" "857 HFI857"; do
    set -- $pair
    echo "=== Extracting patch for $2 ($1 GHz) ==="
    python3 extract_toi_patch.py --freq $1 --det $2
done

echo "=== Done ==="
ls -lh "${NPY_DIR:-./planck_npy}"
