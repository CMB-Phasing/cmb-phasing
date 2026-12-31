 
#!/usr/bin/env python3
"""
phase2_bmode.py — Coordinate-free B-mode (curl polarization) & zero-curl net on the sphere.
Matches phase2_netting_v3.py structure, mask apodization, and CLI flags.
Runs uniformly across all 36 maps (including 545/857 GHz as hardware null controls).

Usage: python phase2_bmode.py --map nilc_143
       python phase2_bmode.py --map nilc_143 --cs
"""
import numpy as np
import healpy as hp
from astropy.io import fits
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
ELL_MAX = 100
SMOOTH_FWHM_DEG = 2.0
VLIM = 3.0
APOD_FWHM_DEG = 2.0

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--cs", action="store_true", help="Centre the view on the Cold Spot")
args = parser.parse_args()

def read_clean_field(path, field_idx):
    m = hp.read_map(path, field=field_idx)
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
    print(f"Map: {name}{label} [B-mode curl]")

    path = MAPS[name]
    method, freq = name.split("_")
    out_dir = os.path.join(RESULTS, method.replace("cmd", "commander"), freq)
    os.makedirs(out_dir, exist_ok=True)
    rot_kw = {"rot": (CS_L, CS_B)} if args.cs else {}

    with fits.open(path) as hdul:
        cols = [c.name.upper() for c in hdul[1].columns]

    has_qu = ("Q_STOKES" in cols and "U_STOKES" in cols) or len(cols) >= 3
    if not has_qu:
        print(f"  NULL CONTROL: {name} is unpolarized (columns: {cols}). Skipping alm_B cleanly.")
        sys.exit(0)

    temp = read_clean_field(path, 0)
    q_map = read_clean_field(path, 1)
    u_map = read_clean_field(path, 2)
    nside = hp.get_nside(temp)

    if np.nanstd(q_map) == 0.0 and np.nanstd(u_map) == 0.0:
        print(f"  NULL CONTROL: {name} Q and U Stokes maps are identically zero.")
        sys.exit(0)

    mask = hp.read_map(MAP_MASK, field=0)
    mask = np.nan_to_num(mask, nan=0.0)
    if hp.get_nside(mask) != nside:
        mask = hp.ud_grade(mask, nside)
    valid = (mask > 0.5) & np.isfinite(temp) & np.isfinite(q_map) & np.isfinite(u_map)

    # Apodize mask before harmonic decomposition to suppress Galactic plane ringing
    apod_mask = np.clip(hp.smoothing(mask, fwhm=np.radians(APOD_FWHM_DEG)), 0.0, 1.0)
    apod_mask *= (mask > 0.0)

    t_masked = np.where(np.isfinite(temp), temp * apod_mask, 0.0)
    q_masked = np.where(np.isfinite(q_map), q_map * apod_mask, 0.0)
    u_masked = np.where(np.isfinite(u_map), u_map * apod_mask, 0.0)

    # Decompose (I, Q, U) -> (alm_T, alm_E, alm_B)
    alm_t, alm_e, alm_b = hp.map2alm([t_masked, q_masked, u_masked], lmax=ELL_MAX, pol=True)

    # Zero monopole/dipole and smooth pure B-mode curl to large angular scales
    fl = np.ones(ELL_MAX + 1)
    fl[:2] = 0.0
    alm_b = hp.almxfl(alm_b, fl)
    alm_b = hp.smoothalm(alm_b, fwhm=np.radians(SMOOTH_FWHM_DEG))

    b_clean = hp.alm2map(alm_b, nside)
    b_clean[~valid] = 0.0

    b_mean = b_clean[valid].mean()
    b_std = b_clean[valid].std()
    b_norm = (b_clean - b_mean) / (b_std + 1e-18)
    b_norm[~valid] = 0.0

    threshold = np.percentile(np.abs(b_norm[valid]), 10)
    zero_mask = np.zeros(len(b_norm))
    zero_mask[valid & (np.abs(b_norm) < threshold)] = 1
    print(f"  B-mode std: {b_std:.4e} | Threshold: |B| < {threshold:.3f} sigma (10th percentile)")
    print(f"  Zero-curl pixels: {zero_mask.sum():.0f} ({zero_mask.sum()/len(zero_mask)*100:.1f}%)")

    hp.mollview(b_norm, **rot_kw, min=-VLIM, max=VLIM,
                title=f'{name}: B-mode Curl{label}, lmax={ELL_MAX}, FWHM={SMOOTH_FWHM_DEG}°, circle = Cold Spot',
                cmap='RdBu_r')
    mark_cs()
    out_b = os.path.join(out_dir, f"bmode_{name}{suffix}_B.png")
    plt.savefig(out_b, bbox_inches='tight', dpi=150)
    plt.close()

    hp.mollview(zero_mask, **rot_kw, min=0, max=1,
                title=f'{name}: Zero B-curl{label} |B| < {threshold:.2f} sigma, circle = Cold Spot',
                cmap='gray_r')
    mark_cs()
    out_z = os.path.join(out_dir, f"bmode_{name}{suffix}_zero.png")
    plt.savefig(out_z, bbox_inches='tight', dpi=150)
    plt.close()

    print(f"  Saved: {out_b}")
    print(f"  Saved: {out_z}")
    print(f"  Time: {time.time()-t0:.0f}s")
