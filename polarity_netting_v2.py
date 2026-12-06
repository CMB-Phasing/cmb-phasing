#!/usr/bin/env python3
"""
polarity_netting_v2.py — CMB x Gradient Netting.
T * |grad T| = energy flux. Zero where wave is standing still.
Usage: python polarity_netting_v2.py --map nilc
       python polarity_netting_v2.py --map nilc --cs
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
parser.add_argument("--cs", action="store_true", help="Center grid on Cold Spot")
args = parser.parse_args()

if __name__ == "__main__":
    t0 = time.time()
    name = args.map
    suffix = "_cs" if args.cs else ""
    label = " (CS-centered)" if args.cs else ""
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

    n_lat = 720
    n_lon = 1440
    lat_bins = np.linspace(-np.pi/2, np.pi/2, n_lat + 1)
    lon_bins = np.linspace(0, 2*np.pi, n_lon + 1)

    theta, phi = hp.pix2ang(nside, np.arange(len(temp_clean)))
    lat = np.pi/2 - theta

    if args.cs:
        phi_cs = np.radians(RA_CS)
        lon = (phi - phi_cs + np.pi) % (2*np.pi)
    else:
        lon = phi

    grid = np.zeros((n_lat, n_lon))
    count = np.zeros((n_lat, n_lon))
    lat_idx = np.clip(((lat - lat_bins[0]) / (lat_bins[1] - lat_bins[0])).astype(int), 0, n_lat-1)
    lon_idx = np.clip(((lon - lon_bins[0]) / (lon_bins[1] - lon_bins[0])).astype(int), 0, n_lon-1)
    np.add.at(grid, (lat_idx[valid], lon_idx[valid]), temp_clean[valid])
    np.add.at(count, (lat_idx[valid], lon_idx[valid]), 1)
    count[count == 0] = 1
    t_2d = grid / count

    t_valid = np.abs(t_2d) > 0
    t_norm_2d = (t_2d - t_2d[t_valid].mean()) / t_2d[t_valid].std()
    t_norm_2d[~t_valid] = 0

    dlat = 180.0 / n_lat
    dlon = 360.0 / n_lon
    grad_dlat, grad_dlon = np.gradient(t_norm_2d, dlat, dlon)
    grad_mag_2d = np.sqrt(grad_dlat**2 + grad_dlon**2)

    flux_2d = t_norm_2d * grad_mag_2d
    f_norm_2d = (flux_2d - flux_2d[t_valid].mean()) / flux_2d[t_valid].std()
    f_norm_2d[~t_valid] = 0

    print(f"  T:    mean={t_norm_2d[t_valid].mean():.4f}, std={t_norm_2d[t_valid].std():.4f}")
    print(f"  Flux: mean={f_norm_2d[t_valid].mean():.4f}, std={f_norm_2d[t_valid].std():.4f}")
    print(f"  corr(T,|gradT|): {np.corrcoef(t_norm_2d[t_valid], f_norm_2d[t_valid])[0,1]:.4f}")

    f_2d_zero = f_norm_2d - f_norm_2d.mean()
    window = np.hanning(n_lat)[:, None] * np.hanning(n_lon)[None, :]
    F = np.fft.rfft2(f_2d_zero * window)
    power = np.abs(F)**2

    fy = np.fft.fftfreq(n_lat, d=1.0/n_lat)
    fx = np.fft.rfftfreq(n_lon, d=1.0/n_lon)
    FY, FX = np.meshgrid(fy, fx, indexing='ij')
    R = np.sqrt(FX**2 + FY**2)

    r_max = max(fy.max(), fx.max())
    r_bins = np.linspace(0, r_max, 200)
    r_centers = 0.5*(r_bins[:-1] + r_bins[1:])
    power_radial = np.zeros(len(r_bins)-1)
    for i in range(len(r_bins)-1):
        sel = (R >= r_bins[i]) & (R < r_bins[i+1])
        if sel.sum() > 0:
            power_radial[i] = power[sel].mean()

    peak_i = np.argmax(power_radial[1:]) + 1
    dominant_freq = r_centers[peak_i]
    dominant_period = n_lon / dominant_freq if dominant_freq > 0 else float('inf')
    print(f"  FFT dominant: {dominant_freq:.2f} cycles, period={dominant_period:.1f} px = {dominant_period*360/n_lon:.1f} deg")

    xlab = 'RA (deg, CS at 180)' if args.cs else 'RA (deg)'
    fig, axes = plt.subplots(2, 2, figsize=(18, 14), dpi=150)

    t_vmin, t_vmax = np.percentile(t_norm_2d[t_valid], 2), np.percentile(t_norm_2d[t_valid], 98)
    f_vmin, f_vmax = np.percentile(f_norm_2d[t_valid], 2), np.percentile(f_norm_2d[t_valid], 98)

    ax = axes[0, 0]
    im1 = ax.imshow(t_norm_2d, aspect='auto', cmap='RdBu_r', vmin=t_vmin, vmax=t_vmax, extent=[0, 360, -90, 90])
    ax.set_title(f'{name}: CMB{label}, lmax=200')
    ax.set_xlabel(xlab); ax.set_ylabel('Dec (deg)')
    plt.colorbar(im1, ax=ax, label='T (sigma)')

    ax = axes[0, 1]
    im2 = ax.imshow(f_norm_2d, aspect='auto', cmap='RdBu_r', vmin=f_vmin, vmax=f_vmax, extent=[0, 360, -90, 90])
    ax.set_title(f'{name}: FLUX T x |grad T|{label}')
    ax.set_xlabel(xlab); ax.set_ylabel('Dec (deg)')
    plt.colorbar(im2, ax=ax, label='T x |grad T|')

    ax = axes[1, 0]
    threshold = np.percentile(np.abs(f_norm_2d[t_valid]), 10)
    zero_map = np.where(np.abs(f_norm_2d) < threshold, 1, 0)
    ax.imshow(zero_map, aspect='auto', cmap='gray_r', extent=[0, 360, -90, 90])
    ax.set_title(f'{name}: Zero structure |flux| < {threshold:.2f}{label}')
    ax.set_xlabel(xlab); ax.set_ylabel('Dec (deg)')

    ax = axes[1, 1]
    ax.plot(r_centers, power_radial / power_radial.max(), 'b-', lw=1)
    ax.axvline(dominant_freq, color='r', ls='--', lw=1,
               label=f'peak: {dominant_period:.0f} px = {dominant_period*360/n_lon:.1f} deg')
    ax.set_xlabel('Spatial frequency (cycles)')
    ax.set_ylabel('Power (normalized)')
    ax.set_title(f'{name}: Flux power spectrum{label}')
    ax.legend()
    ax.set_xlim([0, r_centers.max()])

    plt.suptitle(f'CMB x Gradient Netting — {name}{label}', fontsize=13)
    plt.tight_layout()

    out_dir = os.path.join(RESULTS, name)
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"netting_v2_{name}{suffix}.png")
    plt.savefig(out, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out}")
    print(f"  Time: {time.time()-t0:.0f}s")
