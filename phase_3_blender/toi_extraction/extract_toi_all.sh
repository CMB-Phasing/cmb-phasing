 
#!/bin/bash
set -e

echo "=== LFI ==="
python extract_toi.py --freq 30 --det LFI27M
python extract_toi.py --freq 44 --det LFI24M
python extract_toi.py --freq 70 --det LFI18M

echo "=== HFI ==="
python extract_toi.py --freq 100 --det HFI100
python extract_toi.py --freq 143 --det HFI143
python extract_toi.py --freq 217 --det HFI217
python extract_toi.py --freq 353 --det HFI353
python extract_toi.py --freq 545 --det HFI545
python extract_toi.py --freq 857 --det HFI857

echo "=== Done ==="
ls -lh "${NPY_DIR:-./planck_npy}"
