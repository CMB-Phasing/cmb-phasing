 
#!/usr/bin/env python3
"""
polarity_netting_v3.py — Zero-structure on the sphere.
Mollweide plot per map.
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
MAPS = {
    "nilc":       os.path.join(BASE, "COM_CMB_IQU-nilc_2048_R3.00_full.fits"),
    "commander":  os.path.join(BASE, "COM_CMB_IQU-commander_2048_R3.00_full.fits"),
    "sevem":      os.path.join(BASE, "COM_CMB_IQU-sevem_2048_R3.00_full.fits"),
    "smica":      os.path.join(BASE, "COM_CMB_IQU-smica_2048_R3.00_full.fits"),
}
MAP_MASK = os.path.join(BASE, "data/mask.fits.gz")
ELL_MAX = 200

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
args = parser.parse_args()

if __name__ == "__main__":
    t0 = time.time()
    name = args.map
    print(f"Map: {name}")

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

    hp.mollview(t_norm, title=f'{name}: CMB (dipole removed, lmax=200)', cmap='RdBu_r')
    plt.savefig(os.path.join(BASE, f"netting_v3_{name}_T.png"), bbox_inches='tight', dpi=150)
    plt.close()

    hp.mollview(zero_mask, title=f'{name}: Zero structure |T| < {threshold:.2f} sigma', cmap='gray_r')
    plt.savefig(os.path.join(BASE, f"netting_v3_{name}_zero.png"), bbox_inches='tight', dpi=150)
    plt.close()

    print(f"  Saved: netting_v3_{name}_T.png")
    print(f"  Saved: netting_v3_{name}_zero.png")
    print(f"  Time: {time.time()-t0:.0f}s")
