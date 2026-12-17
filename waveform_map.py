 
#!/usr/bin/env python3
"""
waveform_map.py — CS-centered R/√N waveform map.
Produces 5 azimuthal PNGs per Planck component-sep (horizon-axis rotation).
"""
import numpy as np
import healpy as hp
import time
import argparse
import os

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")
MAPS = {
    "commander": f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "nilc":      f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "sevem":     f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":     f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}

ELL_MAX = 200
CS_RADIUS = np.radians(5)

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
args = parser.parse_args()

def idx(l, m): return l*(l+1)//2 + m

def compute_dl_vec(alm, dl, ell_max):
    phases = np.angle(alm)
    amps = np.abs(alm)
    dp_parts = []
    for ell in range(2, ell_max - dl + 1):
        m = np.arange(ell + 1)
        i1 = idx(ell, m)
        i2 = idx(ell + dl, m)
        mask = (amps[i1] > 1e-10) & (amps[i2] > 1e-10)
        if mask.any():
            dp_parts.append(phases[i1[mask]] - phases[i2[mask]])
    if not dp_parts:
        return 0.0
    dp = np.concatenate(dp_parts)
    if len(dp) < 10:
        return 0.0
    return np.abs(np.sum(np.exp(1j * dp))) / np.sqrt(len(dp))

if __name__ == "__main__":
    t0 = time.time()
    print(f"Loading {args.map}...")
    temp, _ = hp.read_map(MAPS[args.map], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)
    print(f"  Nside={nside}")

    # CS mask (anchored to actual CS)
    theta, phi = hp.pix2ang(nside, np.arange(len(temp)))
    theta_cs = np.pi/2 - np.radians(CS_B)
    phi_cs = np.radians(CS_L)
    cos_d = (np.sin(theta)*np.sin(theta_cs) +
             np.cos(theta)*np.cos(theta_cs)*np.cos(phi - phi_cs))
    ang_dist_cs = np.arccos(np.clip(cos_d, -1, 1))
    mask_cs = ang_dist_cs < CS_RADIUS
    print(f"  CS pixels: {mask_cs.sum()}")

    temp_masked = temp * mask_cs
    alm_obs = hp.map2alm(temp_masked, lmax=ELL_MAX)

    dls = list(range(2, 51))
    Rsn = np.array([compute_dl_vec(alm_obs, dl, ELL_MAX) for dl in dls])
    print(f"  R/√N done. {time.time()-t0:.1f}s")

    ang_dist_cs_deg = np.degrees(ang_dist_cs)
    dell = np.clip(180.0 / np.maximum(ang_dist_cs_deg, 0.5), 2, 50).astype(int) - 2
    wave_map = Rsn[dell]

    from astropy.coordinates import SkyCoord
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    l = np.degrees(phi)
    b = np.degrees(np.pi/2 - theta)
    all_c = SkyCoord(l, b, unit='deg', frame='galactic')

    # 5 positions: face-on CS, then 4 along the galactic equator
    centers = [
        ("1_CS",      CS_L, CS_B),
        ("2_eq",      0.0, 0.0),
        ("3_90",     90.0, 0.0),
        ("4_180",     180.0,  0.0),
        ("5_270",     270.0, 0.0),
    ]

    out_dir = os.path.join(RESULTS, args.map)
    os.makedirs(out_dir, exist_ok=True)

    for label, cl, cb in centers:
        center = SkyCoord(cl, cb, unit='deg', frame='galactic')
        sep = center.separation(all_c).deg
        show = sep < 50

        pa = center.position_angle(all_c[show]).deg
        r = np.radians(sep[show])
        x = r * np.cos(np.radians(pa))
        y = r * np.sin(np.radians(pa))

        fig, axes = plt.subplots(1, 2, figsize=(20, 10), dpi=200,
                                 subplot_kw={'aspect': 'equal'})
        cmb_show = temp[show]

        sc1 = axes[0].scatter(x, y, c=cmb_show, s=0.1, cmap='RdBu_r',
                              vmin=np.percentile(cmb_show, 2),
                              vmax=np.percentile(cmb_show, 98))
        axes[0].set_title(f'CMB {args.map} ({label}: L={cl}, B={cb})')
        axes[0].set_xlabel('x (rad)'); axes[0].set_ylabel('y (rad)')
        plt.colorbar(sc1, ax=axes[0], label='\u03bck')

        axes[1].scatter(x, y, c=cmb_show, s=0.1, cmap='RdBu_r',
                        vmin=np.percentile(cmb_show, 2),
                        vmax=np.percentile(cmb_show, 98))
        sc3 = axes[1].scatter(x, y, c=wave_map[show], s=0.5, cmap='inferno',
                              vmin=0, vmax=Rsn.max(), alpha=0.7)
        axes[1].set_title(f'{args.map} + R/\u221aN ({label}: L={cl}, B={cb})')
        axes[1].set_xlabel('x (rad)'); axes[1].set_ylabel('y (rad)')
        plt.colorbar(sc3, ax=axes[1], label='R/\u221aN')

        for ax in axes:
            ax.plot([0], [0], marker='o', markersize=22,
                    markerfacecolor='none', markeredgecolor='black',
                    markeredgewidth=1.8)

        plt.tight_layout()
        out_png = os.path.join(out_dir, f"waveform_azimuthal_{args.map}_{label}.png")
        plt.savefig(out_png, bbox_inches='tight')
        plt.close()
        print(f"  Saved: {out_png}")

    print(f"  Total: {time.time()-t0:.1f}s")
