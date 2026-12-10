 
#!/bin/bash
# run_cs_checks.sh — Cold Spot verification suite
# Order: define → locate → verify → context

set -e
# "=== 1. cs_center.py — position + rotation self-test ==="
python3 cs_center.py
# "=== 2. cs_locate.py — is it actually the coldest disc? ==="
python3 cs_locate.py
# "=== 3. cs_check.py — do all 4 maps agree it's cold there? ==="
python3 cs_check.py
# "=== 4. cs_scan.py — what are the other cold spots? ==="
python3 cs_scan.py

echo "All CS checks done."
