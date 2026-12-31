 
#!/usr/bin/env python3
"""
phase2_netting_v3.py — Zero-structure on the sphere.
Mollweide plot per map (Galactic coordinates), Cold Spot marked.
Usage: python phase2_netting_v3.py --map nilc_143
       python phase2_netting_v3.py --map nilc_143 --cs
"""
import numpy as np
import healpy as hp
import time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "phase_1_cmb"))

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Phase2_Results")
MAPS = {
    # Commander
    "cmd_030":  os.path.join(BASE, "LFI_CompMap_Foregrounds-commander-030_R3.00.fits"),
    "cmd_044":  os.path.join(BASE, "LFI_CompMap_Foregrounds-commander-044_R3.00.fits"),
    "cmd_070":  os.path.join(BASE, "LFI_CompMap_Foregrounds-commander-070_R3.00.fits"),
    "cmd_100":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-100_R3.00.fits"),
    "cmd_143":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-143_R3.00.fits"),
    "cmd_217":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-217_R3.00.fits"),
    "cmd_353":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-353_R3.00.fits"),
    "cmd_545":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-545_R3.00.fits"),
    "cmd_857":  os.path.join(BASE, "HFI_CompMap_Foregrounds-commander-857_R3.00.fits"),

    # NILC
    "nilc_030": os.path.join(BASE, "LFI_CompMap_Foregrounds-nilc-030_R3.00.fits"),
    "nilc_044": os.path.join(BASE, "LFI_CompMap_Foregrounds-nilc-044_R3.00.fits"),
    "nilc_070": os.path.join(BASE, "LFI_CompMap_Foregrounds-nilc-070_R3.00.fits"),
    "nilc_100": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-100_R3.00.fits"),
    "nilc_143": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-143_R3.00.fits"),
    "nilc_217": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-217_R3.00.fits"),
    "nilc_353": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-353_R3.00.fits"),
    "nilc_545": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-545_R3.00.fits"),
    "nilc_857": os.path.join(BASE, "HFI_CompMap_Foregrounds-nilc-857_R3.00.fits"),

    # SEVEM
    "sevem_030": os.path.join(BASE, "LFI_CompMap_Foregrounds-sevem-030_R3.00.fits"),
    "sevem_044": os.path.join(BASE, "LFI_CompMap_Foregrounds-sevem-044_R3.00.fits"),
    "sevem_070": os.path.join(BASE, "LFI_CompMap_Foregrounds-sevem-070_R3.00.fits"),
    "sevem_100": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-100_R3.00.fits"),
    "sevem_143": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-143_R3.00.fits"),
    "sevem_217": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-217_R3.00.fits"),
    "sevem_353": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-353_R3.00.fits"),
    "sevem_545": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-545_R3.00.fits"),
    "sevem_857": os.path.join(BASE, "HFI_CompMap_Foregrounds-sevem-857_R3.00.fits"),

    # SMICA
    "smica_030": os.path.join(BASE, "LFI_CompMap_Foregrounds-smica-030_R3.00.fits"),
    "smica_044": os.path.join(BASE, "LFI_CompMap_Foregrounds-smica-044_R3.00.fits"),
    "smica_070": os.path.join(BASE, "LFI_CompMap_Foregrounds-smica-070_R3.00.fits"),
    "smica_100": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-100_R3.00.fits"),
    "smica_143": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-143_R3.00.fits"),
    "smica_217": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-217_R3.00.fits"),
    "smica_353": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-353_R3.00.fits"),
    "smica_545": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-545_R3.00.fits"),
    "smica_857": os.path.join(BASE, "HFI_CompMap_Foregrounds-smica-857_R3.00.fits"),
}
MAP_MASK = os.environ.get("MAP_MASK", "../phase_1_cmb/planck/data/mask.fits.gz")
ELL_MAX = 200
VLIM = 3.0
APOD_FWHM_DEG = 2.0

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

    # Remove monopole + dipole on valid sky BEFORE masking/alm
    m_ma = hp.ma(np.where(np.isfinite(temp), temp, hp.UNSEEN))
    m_ma.mask = ~valid
    temp_nodip = hp.remove_dipole(m_ma).filled(0.0)

    # Apodize mask before harmonic transform to suppress Galactic plane Gibbs ringing
    apod_mask = np.clip(hp.smoothing(mask, fwhm=np.radians(APOD_FWHM_DEG)), 0.0, 1.0)
    apod_mask *= (mask > 0.0)
    temp_masked = np.where(np.isfinite(temp), temp * apod_mask, 0.0)

    alm = hp.map2alm(temp_masked, lmax=ELL_MAX)
    fl = np.ones(ELL_MAX + 1)
    fl[:2] = 0.0
    alm = hp.almxfl(alm, fl)
    temp_clean = hp.alm2map(alm, nside,)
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

    method, freq = name.split("_")
    out_dir = os.path.join(RESULTS, method.replace("cmd", "commander"), freq)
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
