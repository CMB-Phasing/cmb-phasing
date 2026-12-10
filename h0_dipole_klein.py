
"""
h0_dipole_klein.py — H0 dipole on Klein Bottle, 4D twist animation.
Maps the H0 dipole field onto the same Klein bottle surface as map_klein.py.
Compares H0 dipole direction vs CMB dipole vs the Cold Spot axis.
Cold Spot position comes from cs_center.py (galactic).
"""
import numpy as np
import healpy as hp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import argparse
import os

from cs_center import CS_L, CS_B

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")

# --- Dipole parameters (published), galactic ---
H0_DIP_L = np.radians(179.53)
H0_DIP_B = np.radians(44.34)
H0_DIP_AMP = 2.4

CMB_DIP_L = np.radians(264.021)
CMB_DIP_B = np.radians(48.253)

# Cold Spot, galactic (from cs_center.py)
CS_L_RAD = np.radians(CS_L)
CS_B_RAD = np.radians(CS_B)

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


def cos_angle(l1, b1, l2, b2):
    """Cosine of the angle between two (l, b) directions, radians."""
    return (np.sin(b1)*np.sin(b2) +
            np.cos(b1)*np.cos(b2)*np.cos(l1 - l2))


def sep_deg(l1, b1, l2, b2):
    return np.degrees(np.arccos(np.clip(cos_angle(l1, b1, l2, b2), -1, 1)))


if __name__ == "__main__":
    # Reference map for pixel grid only
    temp, _ = hp.read_map(f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
                          field=0, h=True)
    nside = hp.get_nside(temp)

    # Pixel coordinates in galactic (l, b)
    theta, phi = hp.pix2ang(nside, np.arange(len(temp)))
    l = phi
    b = np.pi/2 - theta

    # H0 dipole field
    h0_field = H0_DIP_AMP * cos_angle(l, b, H0_DIP_L, H0_DIP_B)

    # Cold Spot is already galactic; no frame conversion needed
    l_cs, b_cs = CS_L_RAD, CS_B_RAD

    # Separations from the Cold Spot direction, and from its antipode.
    # A dipole is an axis, so the antipode angle is 180 - separation.
    sep_h0_cs = sep_deg(l_cs, b_cs, H0_DIP_L, H0_DIP_B)
    sep_cmb_cs = sep_deg(l_cs, b_cs, CMB_DIP_L, CMB_DIP_B)
    sep_h0_cmb = sep_deg(CMB_DIP_L, CMB_DIP_B, H0_DIP_L, H0_DIP_B)

    axis_h0_cs = min(sep_h0_cs, 180.0 - sep_h0_cs)
    axis_cmb_cs = min(sep_cmb_cs, 180.0 - sep_cmb_cs)

    print(f"Cold Spot (galactic):  l={CS_L:.1f}°, b={CS_B:.1f}°")
    print(f"H0 dipole:             l={np.degrees(H0_DIP_L):.1f}°, b={np.degrees(H0_DIP_B):.1f}°")
    print(f"CMB dipole:            l={np.degrees(CMB_DIP_L):.1f}°, b={np.degrees(CMB_DIP_B):.1f}°")
    print("\nAngular separations:")
    print(f"  H0 dipole vs Cold Spot direction:   {sep_h0_cs:.1f}°")
    print(f"  CMB dipole vs Cold Spot direction:  {sep_cmb_cs:.1f}°")
    print(f"  H0 dipole vs Cold Spot axis:        {axis_h0_cs:.1f}°  (min of sep, 180-sep)")
    print(f"  CMB dipole vs Cold Spot axis:       {axis_cmb_cs:.1f}°  (min of sep, 180-sep)")
    print(f"  H0 dipole vs CMB dipole:            {sep_h0_cmb:.1f}°")
    print("\n  If H0-CS axis angle < CMB-CS axis angle: the H0 dipole lies closer to")
    print("  the Cold Spot axis than the CMB dipole does.")

    # Map to Klein bottle
    u = l  # galactic longitude -> azimuthal
    if args.node == "equator":
        v = np.pi - 2*theta
    else:
        v = 2*theta % (2*np.pi)

    x4, y4, z4, w4 = klein_bottle_uv(u, v)

    h0_norm = (h0_field - h0_field.mean()) / h0_field.std()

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
        f"Cold Spot: (l,b)=({CS_L:.1f}°,{CS_B:.1f}°)  "
        f"H0 axis angle: {axis_h0_cs:.0f}°  |  CMB dipole axis angle: {axis_cmb_cs:.0f}°",
        fontsize=11)
    plt.tight_layout()
    os.makedirs(RESULTS, exist_ok=True)
    out_png = os.path.join(RESULTS, f"h0_dipole_klein_{args.node}.png")
    plt.savefig(out_png, bbox_inches='tight')
    plt.close()
    print(f"\nSaved: {out_png}")
