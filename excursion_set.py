
#!/usr/bin/env python3
"""
excursion_set.py — Cold/hot spot counts vs threshold.
Compares observed n(ν) to Gaussian (Peacock & Dodds 1994) prediction.
Cold Spot position comes from cs_center.py (galactic).
"""
import numpy as np
import healpy as hp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import label
import time, json, argparse
import os

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")
MAPS = {
    "nilc":       f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "commander":  f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "sevem":      f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":      f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
MASK = f"{BASE}/data/mask.fits.gz"
ELL_MAX = 200

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--recenter", action="store_true",
                    help=f"Recenter on Cold Spot (galactic l={CS_L}, b={CS_B})")
args = parser.parse_args()

def bin_to_2d(values, valid_mask, lat, lon, n_lat, n_lon, lat_bins, lon_bins):
    grid = np.zeros((n_lat, n_lon))
    count = np.zeros((n_lat, n_lon))
    lat_idx = np.clip(((lat - lat_bins[0]) / (lat_bins[1] - lat_bins[0])).astype(int), 0, n_lat-1)
    lon_idx = np.clip(((lon - lon_bins[0]) / (lon_bins[1] - lon_bins[0])).astype(int), 0, n_lon-1)
    np.add.at(grid, (lat_idx[valid_mask], lon_idx[valid_mask]), values[valid_mask])
    np.add.at(count, (lat_idx[valid_mask], lon_idx[valid_mask]), 1)
    count[count == 0] = 1
    grid /= count
    return grid, (count > 1)

def excursion_set_gaussian(sigma, nu):
    return (1.0 / np.sqrt(2*np.pi)) * (nu / sigma) * np.exp(-nu**2 / 2.0)

if __name__ == "__main__":
    t0 = time.time()
    print(f"Map: {args.map}  recenter={args.recenter}")

    temp, _ = hp.read_map(MAPS[args.map], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)
    print(f"  Nside={nside}")

    mask, _ = hp.read_map(MASK, field=0, h=True)
    mask = np.nan_to_num(mask, nan=0.0)

    if args.recenter:
        print(f"  Recentering on Cold Spot (l={CS_L}, b={CS_B})...")
        rot = hp.Rotator(rot=(CS_L, CS_B), deg=True)
        lon_chk, lat_chk = rot(CS_L, CS_B, lonlat=True)
        print(f"  Rotator sends Cold Spot to lon={lon_chk:.3f}, lat={lat_chk:.3f} (want 0, 0)")
        temp = rot.rotate_map_pixel(temp)
        mask = rot.rotate_map_pixel(mask)

    valid = mask > 0.5
    print(f"  Valid pixels: {valid.sum()} ({valid.sum()/len(valid)*100:.1f}%)")

    # Band-limit and remove monopole + dipole (all m for l = 0, 1)
    alm = hp.map2alm(temp, lmax=ELL_MAX)
    l_arr, _ = hp.Alm.getlm(ELL_MAX)
    alm[l_arr < 2] = 0
    temp_clean = hp.alm2map(alm, nside)
    temp_clean = np.nan_to_num(temp_clean, nan=0.0)
    temp_clean[~valid] = 0

    t_mean = temp_clean[valid].mean()
    t_std = temp_clean[valid].std()
    t_norm = (temp_clean - t_mean) / t_std
    t_norm[~valid] = 0
    print(f"  T: mean={t_mean:.6f}, std={t_std:.6f}")

    theta, phi = hp.pix2ang(nside, np.arange(len(temp_clean)))
    lat = np.pi/2 - theta
    lon = phi
    if args.recenter:
        # put the Cold Spot at the middle of the grid, not on the seam
        lon = (phi + np.pi) % (2*np.pi)

    n_lat = 720
    n_lon = 1440
    lat_bins = np.linspace(-np.pi/2, np.pi/2, n_lat + 1)
    lon_bins = np.linspace(0, 2*np.pi, n_lon + 1)

    print("  Binning to 2D...")
    t_2d, grid_mask = bin_to_2d(t_norm, valid, lat, lon, n_lat, n_lon, lat_bins, lon_bins)

    print("\n  Counting connected components...")
    thresholds = np.arange(0.5, 4.0, 0.1)
    n_cold = []
    n_hot = []
    area_cold = []
    area_hot = []

    for nu in thresholds:
        cold_mask_2d = (t_2d < -nu) & grid_mask
        hot_mask_2d = (t_2d > nu) & grid_mask

        _, n_c = label(cold_mask_2d)
        _, n_h = label(hot_mask_2d)

        n_cold.append(n_c)
        n_hot.append(n_h)
        area_cold.append(cold_mask_2d.sum())
        area_hot.append(hot_mask_2d.sum())

    print(f"  Done. {time.time()-t0:.1f}s")

    sigma_grid = t_2d[grid_mask].std()
    n_gauss = excursion_set_gaussian(sigma_grid, thresholds)
    n_gauss = n_gauss / n_gauss.max()

    print(f"\n{'='*70}")
    print(f"EXCURSION SET: {args.map}{' (recentered)' if args.recenter else ''}")
    print(f"{'='*70}")
    print(f"{'ν':>5} {'n_cold':>8} {'n_hot':>8} {'area_cold':>10} {'area_hot':>10} {'gauss':>8}")
    print("-" * 70)
    for i, nu in enumerate(thresholds):
        print(f"{nu:>5.1f} {n_cold[i]:>8} {n_hot[i]:>8} {area_cold[i]:>10} {area_hot[i]:>10} {n_gauss[i]:>8.2f}")

    print("\n  Rendering...")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), dpi=150)

    ax = axes[0]
    ax.plot(thresholds, n_cold, 'b-o', ms=3, label='Cold spots (obs)')
    ax.plot(thresholds, n_hot, 'r-o', ms=3, label='Hot spots (obs)')
    ax.set_xlabel('Threshold ν (σ)')
    ax.set_ylabel('Number of connected components')
    ax.set_title(f'Spot counts: {args.map}{" (recentered)" if args.recenter else ""}')
    ax.legend()
    ax.set_xlim([thresholds[0], thresholds[-1]])

    ax = axes[1]
    ax.plot(thresholds, area_cold, 'b-', lw=1.5, label='Cold area (pixels)')
    ax.plot(thresholds, area_hot, 'r-', lw=1.5, label='Hot area (pixels)')
    ax.set_xlabel('Threshold ν (σ)')
    ax.set_ylabel('Total area (pixels)')
    ax.set_title('Total area above/below threshold')
    ax.legend()
    ax.set_xlim([thresholds[0], thresholds[-1]])

    plt.suptitle('Excursion Set Analysis', fontsize=12)
    plt.tight_layout()

    out_dir = os.path.join(RESULTS, args.map)
    os.makedirs(out_dir, exist_ok=True)
    suffix = f"{'_recenter' if args.recenter else ''}"

    out_png = os.path.join(out_dir, f"excursion_{args.map}{suffix}.png")
    plt.savefig(out_png, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_png}")

    save = {
        "map": args.map,
        "recentered": args.recenter,
        "ell_max": ELL_MAX,
        "cs_galactic": {"l_deg": CS_L, "b_deg": CS_B},
        "t_mean": float(t_mean),
        "t_std": float(t_std),
        "sigma_grid": float(sigma_grid),
        "thresholds": thresholds.tolist(),
        "n_cold": [int(x) for x in n_cold],
        "n_hot": [int(x) for x in n_hot],
        "area_cold": [int(x) for x in area_cold],
        "area_hot": [int(x) for x in area_hot],
        "n_gauss_relative": n_gauss.tolist(),
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "total_seconds": time.time() - t0,
    }
    out_json = os.path.join(out_dir, f"excursion_{args.map}{suffix}.json")
    with open(out_json, "w") as f:
        json.dump(save, f, indent=2)
    print(f"  Saved: {out_json}")

    print(f"\n  Total: {time.time()-t0:.1f}s")
