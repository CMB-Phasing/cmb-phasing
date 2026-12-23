 
#!/usr/bin/env python3
"""
map_klein.py — CMB on Klein bottle surface, 4D twist animation.
Camera fixed at origin. Surface rotates in (z,w) plane.
Circle = Cold Spot.
"""
import numpy as np
import healpy as hp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import argparse
import os

from cs_center import CS_L, CS_B, cs_rotator

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")

MAPS = {
    "nilc":       f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "commander":  f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "sevem":      f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":      f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
NSIDE_PLOT = 64
SMOOTH_DEG = 2.0
VMIN, VMAX = -300.0, 300.0

parser = argparse.ArgumentParser()
parser.add_argument("--map", required=True, choices=MAPS.keys())
parser.add_argument("--node", choices=["equator", "pole"], default="equator")
parser.add_argument("--frame", choices=["cs", "native"], default="cs")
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

def sphere_to_uv(theta, phi, node):
    u = phi
    v = np.pi - 2*theta if node == "equator" else (2*theta) % (2*np.pi)
    return u, v

if __name__ == "__main__":
    temp = hp.read_map(MAPS[args.map], field=0)
    temp = np.where(temp < -1e20, 0.0, np.nan_to_num(temp, nan=0.0))

    temp = hp.ud_grade(temp, 256) * 1e6
    temp = hp.smoothing(temp, fwhm=np.radians(SMOOTH_DEG))
    temp = hp.ud_grade(temp, NSIDE_PLOT)
    nside = NSIDE_PLOT

    theta, phi = hp.pix2ang(nside, np.arange(len(temp)))
    cs_theta, cs_phi = np.radians(90.0 - CS_B), np.radians(CS_L)
    if args.frame == "cs":
        rot = cs_rotator()
        theta, phi = rot(theta, phi)
        cs_theta, cs_phi = np.pi/2, 0.0

    u, v = sphere_to_uv(theta, phi, args.node)
    x, y, z, w = klein_bottle_uv(u, v)

    cu, cv = sphere_to_uv(cs_theta, cs_phi, args.node)
    cx, cy, cz, cw = [np.array([val]) for val in klein_bottle_uv(np.array([cu]), np.array([cv]))]

    frames = 12
    t_values = np.linspace(0, 2*np.pi, frames, endpoint=False)

    fig = plt.figure(figsize=(20, 15), dpi=150)
    for i, t in enumerate(t_values):
        ax = fig.add_subplot(3, 4, i+1, projection='3d')
        z2, w2 = rotate_zw(z, w, t)
        xs, ys, zs = stereographic_4d(x, y, z2, w2)
        sc = ax.scatter(xs, ys, zs, c=temp, s=1.0, cmap='RdBu_r',
                        vmin=VMIN, vmax=VMAX)

        cz2, cw2 = rotate_zw(cz, cw, t)
        mx, my, mz = stereographic_4d(cx, cy, cz2, cw2)
        ax.scatter(mx, my, mz, s=250, facecolors='none', edgecolors='black',
                   linewidths=1.8, depthshade=False)

        ax.set_xlim([-2, 2]); ax.set_ylim([-2, 2]); ax.set_zlim([-2, 2])
        ax.set_title(f"t={t:.2f} rad", fontsize=8)
        ax.axis('off')

    fig.colorbar(sc, ax=fig.axes, shrink=0.5, label="uK (fixed scale)")
    plt.suptitle(f"CMB on Klein bottle — {args.map}, frame={args.frame}, "
                 f"{SMOOTH_DEG:g} deg smoothing, circle = Cold Spot", fontsize=12)
    out_dir = os.path.join(RESULTS, args.map)
    os.makedirs(out_dir, exist_ok=True)
    tag = "" if args.frame == "cs" else "_native"
    out = os.path.join(out_dir, f"klein_twist_{args.map}_{args.node}{tag}.png")
    plt.savefig(out, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out}")
