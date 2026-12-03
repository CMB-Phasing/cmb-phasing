 
#!/usr/bin/env python3
"""
cs_check.py — Verify the Cold Spot is where your scripts expect it.
Maps are in GALACTIC coordinates (COORDSYS: GALACTIC).
CS at galactic l=213.171, b=-59.938.
"""
import numpy as np
import healpy as hp
from astropy.io import fits
import os

BASE = os.environ.get("BASE", "./planck")
MAPS = {
    "commander": f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "nilc":      f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "sevem":     f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":     f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}

# CS in galactic coordinates (l, b)
CS_L = 213.171
CS_B = -59.938
RADIUS_DEG = 5

def check(name, path):
    # Header
    f = fits.open(path)
    h1 = f[1].header
    coord = h1.get("COORDSYS", "UNKNOWN")
    nside = h1.get("NSIDE", 0)
    f.close()

    if coord != "GALACTIC":
        print(f"  {name:10s} [FAIL] COORDSYS={coord} (expected GALACTIC)")
        return

    # Data (file is in K, convert to μK: ×1e6)
    t, _ = hp.read_map(path, field=0, h=True)
    t = np.nan_to_num(t, nan=0.0)
    std_uk = t.std() * 1e6
    sky_mean = t.mean()

    if std_uk < 100:
        print(f"  {name:10s} [FAIL] std={std_uk:.0f} μK — DEAD DATA")
        return

    # CS check (galactic frame: b → colatitude, l → longitude)
    theta_t = np.pi/2 - np.radians(CS_B)
    phi_t = np.radians(CS_L)
    vec = hp.ang2vec(theta_t, phi_t)
    idx = hp.query_disc(nside, vec, np.radians(RADIUS_DEG))
    cs_mean = t[idx].mean()
    delta_uk = (cs_mean - sky_mean) * 1e6

    # Control: antipode of CS
    vec_ctrl = hp.ang2vec(np.pi/2 - np.radians(-CS_B), np.radians(CS_L - 180))
    idx_ctrl = hp.query_disc(nside, vec_ctrl, np.radians(RADIUS_DEG))
    ctrl_mean = t[idx_ctrl].mean()
    ctrl_uk = (ctrl_mean - sky_mean) * 1e6

    status = "PASS" if delta_uk < -50 else "WARN"
    print(f"  {name:10s} [{status}]  std={std_uk:.0f} μK  "
          f"CS ΔT={delta_uk:+.0f} μK  "
          f"Ctrl ΔT={ctrl_uk:+.0f} μK  "
          f"(n_pix={len(idx)})")

if __name__ == "__main__":
    print("=" * 60)
    print(f"Cold Spot Check — galactic (l={CS_L}, b={CS_B})")
    print(f"Radius: {RADIUS_DEG}°  |  Maps in GALACTIC coords")
    print("=" * 60)
    for name, path in MAPS.items():
        check(name, path)
    print("=" * 60)
    print("Expected: CS ΔT ≈ -50 to -70 μK (cold)")
    print("         Ctrl ΔT ≈ 0 ± 30 μK (nothing)")
