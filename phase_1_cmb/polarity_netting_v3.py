 
#!/usr/bin/env python3
"""
polarity_netting_v3.py — Zero-structure on the sphere.
Mollweide plot per map (Galactic coordinates), Cold Spot marked.
Usage: python polarity_netting_v3.py --map nilc
       python polarity_netting_v3.py --map nilc --cs
"""
import numpy as np
import healpy as hp
import time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
import os

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")
MAPS = {
    "nilc":       os.path.join(BASE, "COM_CMB_IQU-nilc_2048_R3.00_full.fits"),
    "commander":  os.path.join(BASE, "COM_CMB_IQU-commander_2048_R3.00_full.fits"),
    "sevem":      os.path.join(BASE, "COM_CMB_IQU-sevem_2048_R3.00_full.fits"),
    "smica":      os.path.join(BASE, "COM_CMB_IQU-smica_2048_R3.00_full.fits"),
}
MAP_MASK = os.path.join(BASE, "data/mask.fits.gz")
ELL_MAX = 200
VLIM = 3.0

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--cs", action="store_true", help="Centre the view on the Cold Spot")
args = parser.parse_args()

def read_clean(path):
    m = hp.read_map(path, field=0)
    m = np.where(np.isfinite(m) & (m > -1e20), m, np.nan)
    return m

def mark_cs():
    hp.projscatter(CS_L, CS_B, lonlat=True, marker='o', s=220,
                   facecolor='none', edgecolor='black', linewidths=1.5)

if __name__ == "__main__":
    t0 = time.time()
    name = args.map
    suffix = "_cs" if args.cs else ""
    label = " (CS at center)" if args.cs else ""
    print(f"Map: {name}{label}")

    temp = read_clean(MAPS[name])
    nside = hp.get_nside(temp)

    mask = hp.read_map(MAP_MASK, field=0)
    mask = np.nan_to_num(mask, nan=0.0)
    if hp.get_nside(mask) != nside:
        mask = hp.ud_grade(mask, nside)
    valid = (mask > 0.5) & np.isfinite(temp)
    temp = np.where(np.isfinite(temp), temp, 0.0)

    alm = hp.map2alm(temp, lmax=ELL_MAX)
    fl = np.ones(ELL_MAX + 1)
    fl[:2] = 0.0
    alm = hp.almxfl(alm, fl)
    temp_clean = hp.alm2map(alm, nside)
    temp_clean[~valid] = 0

    t_mean = temp_clean[valid].mean()
    t_std = temp_clean[valid].std()
    t_norm = (temp_clean - t_mean) / t_std
    t_norm[~valid] = 0

    threshold = np.percentile(np.abs(t_norm[valid]), 10)
    zero_mask = np.zeros(len(t_norm))
    zero_mask[valid & (np.abs(t_norm) < threshold)] = 1
    print(f"  Threshold: |T| < {threshold:.3f} sigma (10th percentile of |T|)")
    print(f"  Zero pixels: {zero_mask.sum():.0f} ({zero_mask.sum()/len(zero_mask)*100:.1f}%)")

    rot_kw = {"rot": (CS_L, CS_B)} if args.cs else {}

    out_dir = os.path.join(RESULTS, name)
    os.makedirs(out_dir, exist_ok=True)

    hp.mollview(t_norm, **rot_kw, min=-VLIM, max=VLIM,
                title=f'{name}: CMB{label}, lmax={ELL_MAX}, circle = Cold Spot', cmap='RdBu_r')
    mark_cs()
    out_t = os.path.join(out_dir, f"netting_v3_{name}{suffix}_T.png")
    plt.savefig(out_t, bbox_inches='tight', dpi=150)
    plt.close()

    hp.mollview(zero_mask, **rot_kw, min=0, max=1,
                title=f'{name}: Zero structure{label} |T| < {threshold:.2f} sigma, circle = Cold Spot',
                cmap='gray_r')
    mark_cs()
    out_z = os.path.join(out_dir, f"netting_v3_{name}{suffix}_zero.png")
    plt.savefig(out_z, bbox_inches='tight', dpi=150)
    plt.close()

    print(f"  Saved: {out_t}")
    print(f"  Saved: {out_z}")
    print(f"  Time: {time.time()-t0:.0f}s")
