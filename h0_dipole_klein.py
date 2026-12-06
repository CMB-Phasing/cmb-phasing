 
"""
h0_dipole_klein.py — H0 dipole on Klein Bottle, 4D twist animation.
Maps the H0 dipole field onto the same Klein bottle surface as map_klein.py.
Compares H0 dipole direction vs CMB dipole vs CS-antipode axis.
"""
import numpy as np
import healpy as hp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import argparse
import os

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")

# --- Dipole parameters (published) ---
H0_DIP_L = np.radians(179.53)
H0_DIP_B = np.radians(44.34)
H0_DIP_AMP = 2.4

CMB_DIP_L = np.radians(264.021)
CMB_DIP_B = np.radians(48.253)

CS_RA = np.radians(213.17)
CS_DEC = np.radians(-59.94)

parser = argparse.ArgumentParser()
parser.add_argument("--node", choices=["equator", "pole"], default="equator")
args = parser.parse_args()

def klein_bottle_uv(u, v):
    r = 1.0 + 0.5*np.cos(u)*np.sin(v) - 0.25*np.sin(2*u)*np.cos(v)
    x = r * np.cos(v)
    y = r * np.sin(v)
    z = 0.25*np.sin(2*u)*np.sin(v) + 0.5*np.sin(u)*np.cos(v)
    w = 0.25*np.sin(2*u)*np.cos(v) - 0.5*np.cos(u)*np.sin(v)
    return x, y, z, w

def rotate_zw(z, w, t):
    ct, st = np.cos(t), np.sin(t)
    return z*ct - w*st, z*st + w*ct

def stereographic_4d(x, y, z, w):
    scale = 1.0 / (1.0 - w)
    return x*scale, y*scale, z*scale

def dipole_field(l, b, dip_l, dip_b):
    cos_theta = (np.sin(b)*np.sin(dip_b) +
                 np.cos(b)*np.cos(dip_b)*np.cos(l - dip_l))
    return cos_theta

if __name__ == "__main__":
    # Reference map for pixel grid only
    temp, _ = hp.read_map(f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
                          field=0, h=True)
    nside = hp.get_nside(temp)

    # Pixel coordinates in galactic (l, b)
    theta, phi = hp.pix2ang(nside, np.arange(len(temp)))
    l = phi                  # galactic longitude
    b = np.pi/2 - theta      # galactic latitude

    # H0 dipole field
    h0_field = H0_DIP_AMP * dipole_field(l, b, H0_DIP_L, H0_DIP_B)

    # CS in galactic (J2000 conversion)
    RA_P = np.radians(192.85948)
    DEC_P = np.radians(27.12825)
    L_NCP = np.radians(32.93192)

    sin_b = (np.sin(DEC_P)*np.sin(CS_DEC) +
             np.cos(DEC_P)*np.cos(CS_DEC)*np.cos(CS_RA - RA_P))
    b_cs = np.arcsin(sin_b)
    y = np.cos(CS_DEC)*np.sin(CS_RA - RA_P)
    x = (np.cos(CS_DEC)*np.cos(CS_RA - RA_P)*np.cos(DEC_P)
         - np.sin(CS_DEC)*np.sin(DEC_P))
    l_cs = (np.arctan2(y, x) + L_NCP) % (2*np.pi)

    # Angular separations
    cos_sep_h0_cs = (np.sin(b_cs)*np.sin(H0_DIP_B) +
                     np.cos(b_cs)*np.cos(H0_DIP_B)*np.cos(l_cs - H0_DIP_L))
    sep_h0_cs = np.degrees(np.arccos(np.clip(cos_sep_h0_cs, -1, 1)))

    cos_sep_cmb_cs = (np.sin(b_cs)*np.sin(CMB_DIP_B) +
                      np.cos(b_cs)*np.cos(CMB_DIP_B)*np.cos(l_cs - CMB_DIP_L))
    sep_cmb_cs = np.degrees(np.arccos(np.clip(cos_sep_cmb_cs, -1, 1)))

    cos_sep_h0_cmb = (np.sin(CMB_DIP_B)*np.sin(H0_DIP_B) +
                      np.cos(CMB_DIP_B)*np.cos(H0_DIP_B)*np.cos(CMB_DIP_L - H0_DIP_L))
    sep_h0_cmb = np.degrees(np.arccos(np.clip(cos_sep_h0_cmb, -1, 1)))

    print(f"CS in galactic:    l={np.degrees(l_cs):.1f}°, b={np.degrees(b_cs):.1f}°")
    print(f"H0 dipole:         l={np.degrees(H0_DIP_L):.1f}°, b={np.degrees(H0_DIP_B):.1f}°")
    print(f"CMB dipole:        l={np.degrees(CMB_DIP_L):.1f}°, b={np.degrees(CMB_DIP_B):.1f}°")
    print(f"\nAngular separations:")
    print(f"  H0 dipole vs CS-antipode axis: {sep_h0_cs:.1f}°")
    print(f"  CMB dipole vs CS-antipode axis: {sep_cmb_cs:.1f}°")
    print(f"  H0 dipole vs CMB dipole:        {sep_h0_cmb:.1f}°")
    print(f"\n  If H0-CS < CMB-CS: H0 dipole aligns with dumbbell axis, not our motion.")

    # Map to Klein bottle
    u = l   # galactic longitude → azimuthal
    if args.node == "equator":
        v = np.pi - 2*theta
    else:
        v = 2*theta % (2*np.pi)

    x4, y4, z4, w4 = klein_bottle_uv(u, v)

    # Normalize for coloring
    h0_norm = (h0_field - h0_field.mean()) / h0_field.std()

    # Animate
    frames = 12
    t_values = np.linspace(0, 2*np.pi, frames, endpoint=False)

    fig = plt.figure(figsize=(20, 15), dpi=150)
    for i, t in enumerate(t_values):
        ax = fig.add_subplot(3, 4, i+1, projection='3d')
        z2, w2 = rotate_zw(z4, w4, t)
        xs, ys, zs = stereographic_4d(x4, y4, z2, w2)
        ax.scatter(xs[::100], ys[::100], zs[::100],
                   c=h0_norm[::100], s=0.5, cmap='RdYlBu_r')
        ax.set_xlim([-2, 2]); ax.set_ylim([-2, 2]); ax.set_zlim([-2, 2])
        ax.set_title(f"t={t:.2f} rad", fontsize=8)
        ax.axis('off')

    plt.suptitle(
        f"H0 Dipole on Klein Bottle — (l,b)=({np.degrees(H0_DIP_L):.0f}°,{np.degrees(H0_DIP_B):.0f}°)\n"
        f"CS-antipode: (l,b)=({np.degrees(l_cs):.0f}°,{np.degrees(b_cs):.0f}°)  "
        f"Sep: {sep_h0_cs:.0f}°  |  CMB dipole sep from CS: {sep_cmb_cs:.0f}°",
        fontsize=11)
    plt.tight_layout()
    os.makedirs(RESULTS, exist_ok=True)
    out_png = os.path.join(RESULTS, f"h0_dipole_klein_{args.node}.png")
    plt.savefig(out_png, bbox_inches='tight')
    plt.close()
    print(f"\nSaved: {out_png}")
