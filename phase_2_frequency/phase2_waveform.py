
#!/usr/bin/env python3
"""
phase2_waveform.py — CS-centered R/√N p2_waveform map + random-center control.
Produces 5 azimuthal PNGs per Planck component-sep (horizon-axis rotation)
plus a control panel and a comparison figure.
"""
import numpy as np
import healpy as hp
import time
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

ELL_MAX = 200
CS_RADIUS = np.radians(5)

CTRL_L = 100.0
CTRL_B = 30.0

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
args = parser.parse_args()


def idx(l, m):
    return l * (l + 1) // 2 + m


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


def make_mask(nside, center_l, center_b, radius_deg=5.0):
    theta, phi = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)))
    theta_c = np.pi / 2 - np.radians(center_b)
    phi_c = np.radians(center_l)
    cos_d = (np.sin(theta) * np.sin(theta_c) +
             np.cos(theta) * np.cos(theta_c) * np.cos(phi - phi_c))
    ang_dist = np.arccos(np.clip(cos_d, -1, 1))
    return ang_dist < np.radians(radius_deg), ang_dist


if __name__ == "__main__":
    t0 = time.time()
    print(f"Loading {args.map}...")
    temp, _ = hp.read_map(MAPS[args.map], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)
    print(f"  Nside={nside}")

    # --- CS mask ---
    mask_cs, ang_dist_cs = make_mask(nside, CS_L, CS_B, CS_RADIUS)
    print(f"  CS pixels: {mask_cs.sum()}")
    temp_cs = temp * mask_cs
    alm_cs = hp.map2alm(temp_cs, lmax=ELL_MAX)

    # --- Control mask ---
    mask_ctrl, ang_dist_ctrl = make_mask(nside, CTRL_L, CTRL_B, CS_RADIUS)
    print(f"  Control pixels: {mask_ctrl.sum()}")
    temp_ctrl = temp * mask_ctrl
    alm_ctrl = hp.map2alm(temp_ctrl, lmax=ELL_MAX)

    # --- R/√N for both ---
    dls = list(range(2, 51))
    Rsn_cs = np.array([compute_dl_vec(alm_cs, dl, ELL_MAX) for dl in dls])
    Rsn_ctrl = np.array([compute_dl_vec(alm_ctrl, dl, ELL_MAX) for dl in dls])
    print(f"  R/√N done. {time.time() - t0:.1f}s")

    # --- Gaussian random control (same C_l, random phases) ---
    np.random.seed(42)
    cl_real = hp.alm2cl(hp.map2alm(temp, lmax=ELL_MAX), lmax=ELL_MAX)
    temp_gauss = hp.synfast(cl_real, nside=nside, lmax=ELL_MAX, pol=False)
    Rsn_gauss = np.array([compute_dl_vec(hp.map2alm(temp_gauss, lmax=ELL_MAX), dl, ELL_MAX) for dl in dls])

    # --- Shared color scale ---
    VMAX = max(Rsn_cs.max(), Rsn_ctrl.max())

    # --- Sky-projected p2_waveform (CS) ---
    ang_dist_cs_deg = np.degrees(ang_dist_cs)
    dell = np.clip(180.0 / np.maximum(ang_dist_cs_deg, 0.5), 2, 50).astype(int) - 2
    wave_map_cs = Rsn_cs[dell]

    # --- Sky-projected p2_waveform (Control) ---
    ang_dist_ctrl_deg = np.degrees(ang_dist_ctrl)
    dell_ctrl = np.clip(180.0 / np.maximum(ang_dist_ctrl_deg, 0.5), 2, 50).astype(int) - 2
    wave_map_ctrl = Rsn_ctrl[dell_ctrl]

    # --- Plotting ---
    from astropy.coordinates import SkyCoord
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    theta, phi = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)))
    l_deg = np.degrees(phi)
    b_deg = np.degrees(np.pi / 2 - theta)
    all_c = SkyCoord(l_deg, b_deg, unit='deg', frame='galactic')

    # CS coordinate for marker placement
    cs_coord = SkyCoord(CS_L, CS_B, unit='deg', frame='galactic')

    # 5 CS panels
    centers = [
        ("1_CS",      CS_L, CS_B),
        ("2_eq",      0.0, 0.0),
        ("3_90",     90.0, 0.0),
        ("4_180",    180.0, 0.0),
        ("5_270",    270.0, 0.0),
    ]

    method, freq = args.map.split("_")
    out_dir = os.path.join(RESULTS, method.replace("cmd", "commander"), freq)
    os.makedirs(out_dir, exist_ok=True)

    for label, cl, cb in centers:
        center = SkyCoord(cl, cb, unit='deg', frame='galactic')
        sep = center.separation(all_c).deg
        show = sep < 50

        pa = center.position_angle(all_c[show]).deg
        r = np.radians(sep[show])
        x = r * np.cos(np.radians(pa))
        y = r * np.sin(np.radians(pa))

        # --- CS marker in this panel's local frame ---
        cs_sep = center.separation(cs_coord).deg
        if cs_sep < 50:
            cs_pa = center.position_angle(cs_coord).deg
            cs_r = np.radians(cs_sep)
            cs_x = cs_r * np.cos(np.radians(cs_pa))
            cs_y = cs_r * np.sin(np.radians(cs_pa))
        else:
            cs_x = cs_y = None

        fig, axes = plt.subplots(1, 2, figsize=(20, 10), dpi=200,
                                 subplot_kw={'aspect': 'equal'})
        cmb_show = temp[show]

        sc1 = axes[0].scatter(x, y, c=cmb_show, s=0.1, cmap='RdBu_r',
                              vmin=np.percentile(cmb_show, 2),
                              vmax=np.percentile(cmb_show, 98))
        axes[0].set_title(f'CMB {args.map} ({label}: L={cl}, B={cb})')
        axes[0].set_xlabel('x (rad)'); axes[0].set_ylabel('y (rad)')
        plt.colorbar(sc1, ax=axes[0], label='μK')

        axes[1].scatter(x, y, c=cmb_show, s=0.1, cmap='RdBu_r',
                        vmin=np.percentile(cmb_show, 2),
                        vmax=np.percentile(cmb_show, 98))
        sc3 = axes[1].scatter(x, y, c=wave_map_cs[show], s=0.5,
                              cmap='inferno', vmin=0, vmax=VMAX, alpha=0.7)
        axes[1].set_title(f'{args.map} + R/√N ({label}: L={cl}, B={cb})')
        axes[1].set_xlabel('x (rad)'); axes[1].set_ylabel('y (rad)')
        plt.colorbar(sc3, ax=axes[1], label='R/√N')

        for ax in axes:
            if cs_x is not None:
                ax.plot([cs_x], [cs_y], marker='o', markersize=22,
                        markerfacecolor='none', markeredgecolor='black',
                        markeredgewidth=1.8)
            else:
                ax.plot([0], [0], marker='+', markersize=10,
                        markerfacecolor='none', markeredgecolor='gray',
                        markeredgewidth=1.0)

        plt.tight_layout()
        out_png = os.path.join(out_dir, f"p2_waveform_azimuthal_{args.map}_{label}.png")
        plt.savefig(out_png, bbox_inches='tight')
        plt.close()
        print(f"  Saved: {out_png}")

    # --- Control panel (face-on the random center) ---
    center_ctrl = SkyCoord(CTRL_L, CTRL_B, unit='deg', frame='galactic')
    sep_c = center_ctrl.separation(all_c).deg
    show_c = sep_c < 50
    pa_c = center_ctrl.position_angle(all_c[show_c]).deg
    r_c = np.radians(sep_c[show_c])
    x_c = r_c * np.cos(np.radians(pa_c))
    y_c = r_c * np.sin(np.radians(pa_c))

    # CS marker in control panel's local frame
    cs_sep_c = center_ctrl.separation(cs_coord).deg
    if cs_sep_c < 50:
        cs_pa_c = center_ctrl.position_angle(cs_coord).deg
        cs_r_c = np.radians(cs_sep_c)
        cs_x_c = cs_r_c * np.cos(np.radians(cs_pa_c))
        cs_y_c = cs_r_c * np.sin(np.radians(cs_pa_c))
    else:
        cs_x_c = cs_y_c = None

    fig, axes = plt.subplots(1, 2, figsize=(20, 10), dpi=200,
                             subplot_kw={'aspect': 'equal'})
    cmb_show_c = temp[show_c]

    sc1 = axes[0].scatter(x_c, y_c, c=cmb_show_c, s=0.1, cmap='RdBu_r',
                          vmin=np.percentile(cmb_show_c, 2),
                          vmax=np.percentile(cmb_show_c, 98))
    axes[0].set_title(f'CMB {args.map} (CTRL: L={CTRL_L}, B={CTRL_B})')
    axes[0].set_xlabel('x (rad)'); axes[0].set_ylabel('y (rad)')
    plt.colorbar(sc1, ax=axes[0], label='μK')

    axes[1].scatter(x_c, y_c, c=cmb_show_c, s=0.1, cmap='RdBu_r',
                    vmin=np.percentile(cmb_show_c, 2),
                    vmax=np.percentile(cmb_show_c, 98))
    sc3 = axes[1].scatter(x_c, y_c, c=wave_map_ctrl[show_c], s=0.5,
                          cmap='inferno', vmin=0, vmax=VMAX, alpha=0.7)
    axes[1].set_title(f'{args.map} + R/√N (CTRL: L={CTRL_L}, B={CTRL_B})')
    axes[1].set_xlabel('x (rad)'); axes[1].set_ylabel('y (rad)')
    plt.colorbar(sc3, ax=axes[1], label='R/√N')

    for ax in axes:
        if cs_x_c is not None:
            ax.plot([cs_x_c], [cs_y_c], marker='o', markersize=22,
                    markerfacecolor='none', markeredgecolor='black',
                    markeredgewidth=1.8)
        else:
            ax.plot([0], [0], marker='+', markersize=10,
                    markerfacecolor='none', markeredgecolor='gray',
                    markeredgewidth=1.0)

    plt.tight_layout()
    out_png = os.path.join(out_dir, f"p2_waveform_azimuthal_{args.map}_6_CTRL.png")
    plt.savefig(out_png, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_png}")

    # --- Comparison figure: R/√N vs dl, CS vs Control ---
    fig, ax = plt.subplots(figsize=(10, 6), dpi=150)
    ax.plot(dls, Rsn_cs, 'r-', linewidth=2, label=f'CS (L={CS_L:.1f}, B={CS_B:.1f})')
    ax.plot(dls, Rsn_ctrl, 'b--', linewidth=2, label=f'Control (L={CTRL_L:.1f}, B={CTRL_B:.1f})')
    ax.plot(dls, Rsn_gauss, 'g:', linewidth=2, label='Gaussian random (same C_ℓ)')
    ax.set_xlabel('Δℓ')
    ax.set_ylabel('R/√N')
    ax.set_title(f'Phase coherence: CS vs random control ({args.map})')
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    out_png = os.path.join(out_dir, f"p2_waveform_comparison_{args.map}.png")
    plt.savefig(out_png, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_png}")

    print(f"  Total: {time.time() - t0:.1f}s")
