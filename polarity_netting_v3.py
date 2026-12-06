 
#!/usr/bin/env python3
"""
polarity_netting_v3.py — Zero-structure on the sphere.
Mollweide plot per map.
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
RA_CS = 213.171
DEC_CS = -59.938

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--cs", action="store_true", help="Rotate so Cold Spot is at center")
args = parser.parse_args()

def make_rot(ra_cs, dec_cs):
    theta_cs = np.pi/2 - np.radians(dec_cs)
    phi_cs = np.radians(ra_cs)
    alpha = np.pi - phi_cs
    beta = theta_cs - np.pi/2
    cz, sz = np.cos(alpha), np.sin(alpha)
    cx, sx = np.cos(beta), np.sin(beta)
    Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    return Rx @ Rz

if __name__ == "__main__":
    t0 = time.time()
    name = args.map
    suffix = "_cs" if args.cs else ""
    label = " (CS at center)" if args.cs else ""
    print(f"Map: {name}{label}")

    mask, _ = hp.read_map(MAP_MASK, field=0, h=True)
    mask = np.nan_to_num(mask, nan=0.0)
    valid = mask > 0.5

    temp, _ = hp.read_map(MAPS[name], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)

    alm = hp.map2alm(temp, lmax=ELL_MAX)
    alm[:3] = 0
    temp_clean = hp.alm2map(alm, nside)
    temp_clean = np.nan_to_num(temp_clean, nan=0.0)
    temp_clean[~valid] = 0

    t_mean = temp_clean[valid].mean()
    t_std = temp_clean[valid].std()
    t_norm = (temp_clean - t_mean) / t_std
    t_norm[~valid] = 0

    threshold = np.percentile(np.abs(t_norm[valid]), 10)
    zero_mask = np.zeros(len(t_norm))
    zero_mask[valid & (np.abs(t_norm) < threshold)] = 1
    print(f"  Threshold: |T| < {threshold:.3f} sigma")
    print(f"  Zero pixels: {zero_mask.sum():.0f} ({zero_mask.sum()/len(zero_mask)*100:.1f}%)")

    rot_kw = {}
    if args.cs:
        R = make_rot(RA_CS, DEC_CS)
        rot_kw["rot"] = R

    out_dir = os.path.join(RESULTS, name)
    os.makedirs(out_dir, exist_ok=True)

    hp.mollview(t_norm, **rot_kw, title=f'{name}: CMB{label}, lmax=200', cmap='RdBu_r')
    out_t = os.path.join(out_dir, f"netting_v3_{name}{suffix}_T.png")
    plt.savefig(out_t, bbox_inches='tight', dpi=150)
    plt.close()

    hp.mollview(zero_mask, **rot_kw, title=f'{name}: Zero structure{label} |T| < {threshold:.2f} sigma', cmap='gray_r')
    out_z = os.path.join(out_dir, f"netting_v3_{name}{suffix}_zero.png")
    plt.savefig(out_z, bbox_inches='tight', dpi=150)
    plt.close()

    print(f"  Saved: {out_t}")
    print(f"  Saved: {out_z}")
    print(f"  Time: {time.time()-t0:.0f}s")
