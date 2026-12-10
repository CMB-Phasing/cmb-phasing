 
#!/usr/bin/env python3
"""cs_scan.py — List the coldest separate 5-degree patches over the sky."""
import numpy as np
import healpy as hp
import os

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
MAPS = {
    "commander": f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "nilc":      f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "sevem":     f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":     f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
RADIUS = 5.0      # disc radius, degrees
NSIDE = 64
MIN_LAT = 50.0    # ignore |b| below this (Galactic plane residuals)
SEP = 15.0        # minimum separation between listed patches, degrees
N_TOP = 8

CS = (CS_L, CS_B)

npix = hp.nside2npix(NSIDE)
vecs = np.array(hp.pix2vec(NSIDE, np.arange(npix))).T
lon, lat = hp.pix2ang(NSIDE, np.arange(npix), lonlat=True)
valid = np.abs(lat) >= MIN_LAT
cs_vec = hp.ang2vec(CS[0], CS[1], lonlat=True)

def sep_deg(v1, v2):
    return np.degrees(np.arccos(np.clip(np.dot(v1, v2), -1, 1)))

for name, path in MAPS.items():
    t = hp.read_map(path, field=0)
    t = np.nan_to_num(t, nan=0.0)
    sky_mean = t.mean()
    t = hp.ud_grade(t, NSIDE)

    means = np.array([
        t[hp.query_disc(NSIDE, vecs[p], np.radians(RADIUS))].mean()
        for p in range(npix)
    ])
    dT = (means - sky_mean) * 1e6
    mu, sd = dT[valid].mean(), dT[valid].std()

    print(f"\n{name}  (|b| >= {MIN_LAT:.0f}; disc-mean spread = {sd:.1f} uK)")
    order = [p for p in np.argsort(dT) if valid[p]]
    picked = []
    for p in order:
        if all(sep_deg(vecs[p], vecs[q]) > SEP for q in picked):
            picked.append(p)
        if len(picked) == N_TOP:
            break
    for rank, p in enumerate(picked, 1):
        z = (dT[p] - mu) / sd
        near = "  <-- near Cold Spot" if sep_deg(vecs[p], cs_vec) < 10 else ""
        print(f"  {rank}. l={lon[p]:6.1f} b={lat[p]:6.1f}  dT={dT[p]:+7.1f} uK  "
              f"({z:+.1f} sigma){near}")
