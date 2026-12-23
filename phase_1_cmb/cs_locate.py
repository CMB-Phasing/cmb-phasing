 
#!/usr/bin/env python3
"""cs_locate.py — Where is the coldest 5-degree disc near the Cold Spot?"""
import numpy as np
import healpy as hp
import os

BASE = os.environ.get("BASE", "./planck")
MAPS = {
    "commander": f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "nilc":      f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "sevem":     f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":     f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
CANDIDATES = {
    "cs_scan  (207.6, -57.4)": (207.6, -57.4),
    "catalog  (209.0, -57.0)": (209.0, -57.0),
}
SEARCH_CENTER = (207.6, -57.4)
RADIUS = 5.0
SEARCH = 15.0
NSIDE = 256

def disc_mean(m, l, b, r=RADIUS):
    vec = hp.ang2vec(l, b, lonlat=True)
    pix = hp.query_disc(hp.get_nside(m), vec, np.radians(r))
    return m[pix].mean()

def sep_deg(l1, b1, l2, b2):
    v1 = hp.ang2vec(l1, b1, lonlat=True)
    v2 = hp.ang2vec(l2, b2, lonlat=True)
    return np.degrees(np.arccos(np.clip(np.dot(v1, v2), -1, 1)))

for name, path in MAPS.items():
    t = hp.read_map(path, field=0)
    t = np.nan_to_num(t, nan=0.0)
    sky_mean = t.mean()
    t = hp.ud_grade(t, NSIDE)
    print(f"\n{name}")
    for label, (l, b) in CANDIDATES.items():
        dT = (disc_mean(t, l, b) - sky_mean) * 1e6
        print(f"  {label}: dT = {dT:+.1f} uK")

    c_l, c_b = SEARCH_CENTER
    vec = hp.ang2vec(c_l, c_b, lonlat=True)
    pix = hp.query_disc(NSIDE, vec, np.radians(SEARCH))
    best = (float("inf"), None, None)
    for p in pix:
        l, b = hp.pix2ang(NSIDE, p, lonlat=True)
        v = (disc_mean(t, l, b) - sky_mean) * 1e6
        if v < best[0]:
            best = (v, l, b)
    d = sep_deg(c_l, c_b, best[1], best[2])
    print(f"  coldest 5deg disc nearby: l={best[1]:.2f}, b={best[2]:.2f}, "
          f"dT = {best[0]:+.1f} uK")
    print(f"  distance from search center: {d:.1f} deg (search radius {SEARCH:.0f})")
