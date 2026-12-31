
#!/usr/bin/env python3
"""
phase2_netting_v2.py — CMB x Gradient Netting.
T * |grad T| = energy flux. Zero where wave is standing still.
Usage: python phase2_netting_v2.py --map nilc_143
       python phase2_netting_v2.py --map nilc_143 --cs
Circle = Cold Spot.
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

from cs_center import CS_L, CS_B, cs_rotator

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
T_LIM = 3.0
F_LIM = 2.0
APOD_FWHM_DEG = 2.0

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--cs", action="store_true", help="Center grid on Cold Spot")
args = parser.parse_args()

def to_grid(values, lat_idx, lon_idx, valid, n_lat, n_lon):
    grid = np.zeros((n_lat, n_lon))
    count = np.zeros((n_lat, n_lon))
    np.add.at(grid, (lat_idx[valid], lon_idx[valid]), values[valid])
    np.add.at(count, (lat_idx[valid], lon_idx[valid]), 1)
    filled = count > 0
    grid[filled] /= count[filled]
    return grid, filled

def mark_cs(ax, x, y):
    ax.plot([x], [y], marker='o', markersize=22, markerfacecolor='none',
            markeredgecolor='black', markeredgewidth=1.8)

if __name__ == "__main__":
    t0 = time.time()
    name = args.map
    suffix = "_cs" if args.cs else ""
    label = " (CS-centered)" if args.cs else ""
    print(f"Map: {name}{label}")

    mask = np.nan_to_num(hp.read_map(MAP_MASK, field=0), nan=0.0)
    temp = hp.read_map(MAPS[name], field=0)
    nside = hp.get_nside(temp)
    if hp.get_nside(mask) != nside:
        mask = hp.ud_grade(mask, nside)
    good = np.isfinite(temp) & (temp > -1e20)
    valid = (mask > 0.5) & good

    # Apodize mask before harmonic transform to suppress Galactic plane Gibbs ringing
    apod_mask = np.clip(hp.smoothing(mask, fwhm=np.radians(APOD_FWHM_DEG)), 0.0, 1.0)
    apod_mask *= (mask > 0.0)
    temp_masked = np.where(good, temp * apod_mask, 0.0)

    alm = hp.map2alm(temp_masked, lmax=ELL_MAX)
    fl = np.ones(ELL_MAX + 1)
    fl[:2] = 0.0
    alm = hp.almxfl(alm, fl)

    t_map, d_theta, d_phi_over_sin = hp.alm2map_der1(alm, nside, lmax=ELL_MAX)
    grad_pix = np.sqrt(d_theta**2 + d_phi_over_sin**2)

    sig = t_map[valid].std()
    t_pix = (t_map - t_map[valid].mean()) / sig
    g_pix = grad_pix / sig
    flux_pix = t_pix * g_pix
    f_pix = (flux_pix - flux_pix[valid].mean()) / flux_pix[valid].std()

    theta, phi = hp.pix2ang(nside, np.arange(len(t_pix)))
    if args.cs:
        th2, ph2 = cs_rotator()(theta, phi)
        lat = np.pi/2 - th2
        lon = (ph2 + np.pi) % (2*np.pi)
        cs_x, cs_y = 180.0, 0.0
    else:
        lat = np.pi/2 - theta
        lon = phi
        cs_x, cs_y = CS_L, CS_B

    n_lat, n_lon = 720, 1440
    lat_idx = np.clip(((lat + np.pi/2) / np.pi * n_lat).astype(int), 0, n_lat-1)
    lon_idx = np.clip((lon / (2*np.pi) * n_lon).astype(int), 0, n_lon-1)

    t_norm_2d, filled = to_grid(t_pix, lat_idx, lon_idx, valid, n_lat, n_lon)
    f_norm_2d, _ = to_grid(f_pix, lat_idx, lon_idx, valid, n_lat, n_lon)
    t_valid = filled

    print(f"  T:    mean={t_norm_2d[t_valid].mean():.4f}, std={t_norm_2d[t_valid].std():.4f}")
    print(f"  Flux: mean={f_norm_2d[t_valid].mean():.4f}, std={f_norm_2d[t_valid].std():.4f}")
    print(f"  corr(T,|gradT|) (pixels): {np.corrcoef(t_pix[valid], g_pix[valid])[0,1]:.4f}")
    print(f"  corr(T,flux)    (pixels): {np.corrcoef(t_pix[valid], f_pix[valid])[0,1]:.4f}")

    f_2d_zero = np.where(t_valid, f_norm_2d - f_norm_2d[t_valid].mean(), 0.0)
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

    if args.cs:
        xlab, ylab = 'Longitude (deg, rotated)', 'Latitude (deg, CS at 0)'
    else:
        xlab, ylab = 'Galactic l (deg)', 'Galactic b (deg)'
    ext = [0, 360, -90, 90]
    fig, axes = plt.subplots(2, 2, figsize=(18, 14), dpi=150)

    ax = axes[0, 0]
    im1 = ax.imshow(np.where(t_valid, t_norm_2d, np.nan), origin='lower', aspect='auto',
                    cmap='RdBu_r', vmin=-T_LIM, vmax=T_LIM, extent=ext)
    mark_cs(ax, cs_x, cs_y)
    ax.set_title(f'{name}: CMB{label}, lmax={ELL_MAX}, circle = Cold Spot')
    ax.set_xlabel(xlab); ax.set_ylabel(ylab)
    plt.colorbar(im1, ax=ax, label='T (sigma)')

    ax = axes[0, 1]
    im2 = ax.imshow(np.where(t_valid, f_norm_2d, np.nan), origin='lower', aspect='auto',
                    cmap='RdBu_r', vmin=-F_LIM, vmax=F_LIM, extent=ext)
    mark_cs(ax, cs_x, cs_y)
    ax.set_title(f'{name}: FLUX T x |grad T|{label}, circle = Cold Spot')
    ax.set_xlabel(xlab); ax.set_ylabel(ylab)
    plt.colorbar(im2, ax=ax, label='flux (sigma)')

    ax = axes[1, 0]
    threshold = np.percentile(np.abs(f_norm_2d[t_valid]), 10)
    zero_map = np.where(t_valid & (np.abs(f_norm_2d) < threshold), 1, 0)
    ax.imshow(zero_map, origin='lower', aspect='auto', cmap='gray_r', extent=ext)
    mark_cs(ax, cs_x, cs_y)
    ax.set_title(f'{name}: Zero structure |flux| < {threshold:.2f}{label}, circle = Cold Spot')
    ax.set_xlabel(xlab); ax.set_ylabel(ylab)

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

    method, freq = name.split("_")
    out_dir = os.path.join(RESULTS, method.replace("cmd", "commander"), freq)
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"netting_v2_{name}{suffix}.png")
    plt.savefig(out, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out}")
    print(f"  Time: {time.time()-t0:.0f}s")
