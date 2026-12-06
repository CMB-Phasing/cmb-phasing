 
"""
map_klein.py — CMB on Klein bottle surface, 4D twist animation.
Camera fixed at origin. Surface rotates in (z,w) plane.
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
MAPS = {
    "nilc":       f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "commander":  f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "sevem":      f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":      f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--node", choices=["equator", "pole"], default="equator")
args = parser.parse_args()

def klein_bottle_uv(u, v):
    """Lawson Klein bottle in 4D. u,v ∈ [0, 2π)."""
    r = 1.0 + 0.5*np.cos(u)*np.sin(v) - 0.25*np.sin(2*u)*np.cos(v)
    x = r * np.cos(v)
    y = r * np.sin(v)
    z = 0.25*np.sin(2*u)*np.sin(v) + 0.5*np.sin(u)*np.cos(v)
    w = 0.25*np.sin(2*u)*np.cos(v) - 0.5*np.cos(u)*np.sin(v)
    return x, y, z, w

def rotate_zw(z, w, t):
    """Rotate in the 4D (z,w) plane by angle t."""
    ct, st = np.cos(t), np.sin(t)
    return z*ct - w*st, z*st + w*ct

def stereographic_4d(x, y, z, w):
    """Project 4D → 3D (drop w, scale by 1/(1-w))."""
    scale = 1.0 / (1.0 - w)
    return x*scale, y*scale, z*scale

if __name__ == "__main__":
    temp, _ = hp.read_map(MAPS[args.map], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)

    # Map CMB pixels to (u, v) on the Klein bottle surface.
    # u = azimuthal angle around the bottle (maps to RA)
    # v = poloidal angle (maps to Dec)
    theta, phi = hp.pix2ang(nside, np.arange(len(temp)))
    u = phi                          # 0..2π
    if args.node == "equator":
        v = np.pi - 2*theta
    else:
        v = 2*theta % (2*np.pi)

    # 4D points on the surface
    x, y, z, w = klein_bottle_uv(u, v)

    # Animate: rotate in (z,w) plane
    frames = 12
    t_values = np.linspace(0, 2*np.pi, frames, endpoint=False)

    fig = plt.figure(figsize=(20, 15), dpi=150)
    for i, t in enumerate(t_values):
        ax = fig.add_subplot(3, 4, i+1, projection='3d')

        z2, w2 = rotate_zw(z, w, t)
        xs, ys, zs = stereographic_4d(x, y, z2, w2)

        # Color by CMB temperature
        sc = ax.scatter(xs[::100], ys[::100], zs[::100],
                        c=temp[::100], s=0.5, cmap='RdBu_r')
        ax.set_xlim([-2, 2]); ax.set_ylim([-2, 2]); ax.set_zlim([-2, 2])
        ax.set_title(f"t={t:.2f} rad", fontsize=8)
        ax.axis('off')

    plt.suptitle("CMB on Klein bottle — 4D twist (camera fixed at origin)", fontsize=12)
    plt.tight_layout()
    out_dir = os.path.join(RESULTS, args.map)
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"klein_twist_{args.map}_{args.node}.png")
    plt.savefig(out, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out}")
