
#!/usr/bin/env python3
"""
cs_check.py — Verify the Cold Spot is where your scripts expect it.
Maps are in GALACTIC coordinates (COORDSYS: GALACTIC).
Center comes from cs_center.py. This confirms pointing and frame; it does
not search for a colder spot (use cs_locate.py / cs_scan.py for that).
"""
import numpy as np
import healpy as hp
from astropy.io import fits
import os
from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
MAPS = {
    "commander": f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "nilc":      f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "sevem":     f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":     f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
RADIUS_DEG = 5
DEAD_STD_UK = 50.0

def check(name, path):
    f = fits.open(path)
    h1 = f[1].header
    coord = h1.get("COORDSYS", "UNKNOWN")
    nside = h1.get("NSIDE", 0)
    f.close()

    if coord != "GALACTIC":
        print(f"  {name:10s} [FAIL] COORDSYS={coord} (expected GALACTIC)")
        return

    t = hp.read_map(path, field=0)
    t = np.nan_to_num(t, nan=0.0)
    std_uk = t.std() * 1e6
    sky_mean = t.mean()

    if std_uk < DEAD_STD_UK:
        print(f"  {name:10s} [FAIL] std={std_uk:.0f} μK — DEAD DATA")
        return

    vec = hp.ang2vec(CS_L, CS_B, lonlat=True)
    idx = hp.query_disc(nside, vec, np.radians(RADIUS_DEG))
    delta_uk = (t[idx].mean() - sky_mean) * 1e6

    vec_ctrl = hp.ang2vec(CS_L - 180.0, -CS_B, lonlat=True)
    idx_ctrl = hp.query_disc(nside, vec_ctrl, np.radians(RADIUS_DEG))
    ctrl_uk = (t[idx_ctrl].mean() - sky_mean) * 1e6

    status = "PASS" if delta_uk < -50 else "WARN"
    print(f"  {name:10s} [{status}]  std={std_uk:.0f} μK  "
          f"CS ΔT={delta_uk:+.0f} μK  Ctrl ΔT={ctrl_uk:+.0f} μK  "
          f"(n_pix={len(idx)})")

if __name__ == "__main__":
    print("=" * 60)
    print(f"Cold Spot Check — galactic (l={CS_L}, b={CS_B})")
    print(f"Radius: {RADIUS_DEG}°  |  Maps in GALACTIC coords")
    print("=" * 60)
    for name, path in MAPS.items():
        check(name, path)
    print("=" * 60)
    print("Expected here: CS ΔT about -110 μK (coldest disc, so selection-biased)")
    print("               Ctrl ΔT within about ±35 μK (sky spread)")
