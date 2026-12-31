 
#!/bin/bash
set -e

echo "=== LFI ==="
python3 extract_toi_pol.py --freq 30 --det LFI27M
python3 extract_toi_pol.py --freq 30 --det LFI27S
python3 extract_toi_pol.py --freq 30 --det LFI28M
python3 extract_toi_pol.py --freq 44 --det LFI24M
python3 extract_toi_pol.py --freq 44 --det LFI24S
python3 extract_toi_pol.py --freq 44 --det LFI25M
python3 extract_toi_pol.py --freq 70 --det LFI18M
python3 extract_toi_pol.py --freq 70 --det LFI18S
python3 extract_toi_pol.py --freq 70 --det LFI19M

echo "=== HFI ==="
python3 extract_toi_pol.py --freq 100 --det 100-1a
python3 extract_toi_pol.py --freq 100 --det 100-1b
python3 extract_toi_pol.py --freq 143 --det 143-1a
python3 extract_toi_pol.py --freq 143 --det 143-1b
python3 extract_toi_pol.py --freq 217 --det 217-5a
python3 extract_toi_pol.py --freq 217 --det 217-5b
python3 extract_toi_pol.py --freq 353 --det 353-3a
python3 extract_toi_pol.py --freq 353 --det 353-3b
python3 extract_toi_pol.py --freq 545 --det 545-1
python3 extract_toi_pol.py --freq 545 --det 545-2
python3 extract_toi_pol.py --freq 857 --det 857-1
python3 extract_toi_pol.py --freq 857 --det 857-2

echo "=== Done ==="
ls -lh "${NPY_DIR:-../planck_npy/pol}"
