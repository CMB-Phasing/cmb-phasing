 
#!/usr/bin/env python3
"""
solve_be_modes.py — Unblurred native-resolution (NSIDE=2048) raw TOI Stokes (I, Q, U) -> (E, B).
Zero Gaussian smoothing, zero low-l truncation, zero component-separation maps.
"""
import numpy as np
import healpy as hp
import os, time, argparse

POL_DIR = os.environ.get("NPY_DIR", "../planck_npy/pol")
OUT_DIR = os.environ.get("MODE_NPY", "../planck_npy/modes")
NSIDE = 2048     # Native Planck resolution: 50,331,648 true sky pixels (1.7 arcmin)
ELL_MAX = 2048   # Full multipole bandwidth — zero smoothing or low-pass filtering

BAND_PAIRS = {
    30:  ("LFI27M", "LFI27S", "LFI28M"),
    44:  ("LFI24M", "LFI24S", "LFI25M"),
    70:  ("LFI18M", "LFI18S", "LFI19M"),
    100: ("100-1a", "100-1b"),
    143: ("143-1a", "143-1b"),
    217: ("217-5a", "217-5b"),
    353: ("353-3a", "353-3b"),
    545: ("545-1",  "545-2"),
    857: ("857-1",  "857-2"),
}

def accumulate_det(path, npix, acc_m, acc_b):
    if not os.path.exists(path):
        return 0
    arr = np.load(path, mmap_mode="r")
    n_total = len(arr)
    chunk = 25_000_000
    for start in range(0, n_total, chunk):
        sl = arr[start : start + chunk]
        x, y, z = sl[:, 0], sl[:, 1], sl[:, 2]
        sig = sl[:, 3].astype(np.float64)
        psi = sl[:, 5].astype(np.float64)

        pix = hp.vec2pix(NSIDE, x, y, z)
        c2 = np.cos(2.0 * psi)
        s2 = np.sin(2.0 * psi)

        acc_m[0] += np.bincount(pix, minlength=npix)
        acc_m[1] += np.bincount(pix, weights=c2, minlength=npix)
        acc_m[2] += np.bincount(pix, weights=s2, minlength=npix)
        acc_m[3] += np.bincount(pix, weights=c2 * c2, minlength=npix)
        acc_m[4] += np.bincount(pix, weights=c2 * s2, minlength=npix)
        acc_m[5] += np.bincount(pix, weights=s2 * s2, minlength=npix)

        acc_b[0] += np.bincount(pix, weights=sig, minlength=npix)
        acc_b[1] += np.bincount(pix, weights=sig * c2, minlength=npix)
        acc_b[2] += np.bincount(pix, weights=sig * s2, minlength=npix)
    return n_total

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, choices=BAND_PAIRS.keys())
    args = ap.parse_args()

    band = args.freq
    dets = BAND_PAIRS[band]
    npix = hp.nside2npix(NSIDE)
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()

    acc_m = np.zeros((6, npix), dtype=np.float64)
    acc_b = np.zeros((3, npix), dtype=np.float64)

    total_pts = 0
    for det in dets:
        for suffix in ("_pol.npy", "_pol_patch.npy"):
            p = os.path.join(POL_DIR, f"TOI_{band:03d}_{det}{suffix}")
            n = accumulate_det(p, npix, acc_m, acc_b)
            if n > 0:
                print(f"  Accumulated {p}: {n:,} samples ({time.time()-t0:.1f}s)", flush=True)
                total_pts += n

    if total_pts == 0:
        raise SystemExit(f"No polarized TOI files found for {band:03d} GHz in {POL_DIR}")

    M = np.zeros((npix, 3, 3), dtype=np.float64)
    M[:, 0, 0] = acc_m[0]
    M[:, 0, 1] = M[:, 1, 0] = acc_m[1]
    M[:, 0, 2] = M[:, 2, 0] = acc_m[2]
    M[:, 1, 1] = acc_m[3]
    M[:, 1, 2] = M[:, 2, 1] = acc_m[4]
    M[:, 2, 2] = acc_m[5]
    rhs = acc_b.T

    hits = np.maximum(acc_m[0], 1.0)
    M_norm = M / hits[:, None, None]
    det_vals = np.linalg.det(M_norm)
    well_cond = (acc_m[0] >= 6) & (det_vals > 1e-3)

    iqu = np.zeros((npix, 3), dtype=np.float64)
    iqu[well_cond] = np.linalg.solve(M[well_cond], rhs[well_cond][..., None])[..., 0]

    I_map, Q_map, U_map = iqu[:, 0], iqu[:, 1], iqu[:, 2]
    print(f"  Solved unblurred (I, Q, U) at NSIDE={NSIDE} on {well_cond.sum():,}/{npix:,} pixels ({well_cond.mean()*100:.1f}% sky)", flush=True)

    I_ma = hp.ma(np.where(well_cond, I_map, hp.UNSEEN))
    I_clean = hp.remove_dipole(I_ma).filled(0.0)
    Q_clean = np.where(well_cond, Q_map, 0.0)
    U_clean = np.where(well_cond, U_map, 0.0)

    # Pure unblurred spherical harmonic decomposition (no smoothalm)
    _, alm_e, alm_b = hp.map2alm([I_clean, Q_clean, U_clean], lmax=ELL_MAX, pol=True)
    fl = np.ones(ELL_MAX + 1)
    fl[:2] = 0.0
    alm_e = hp.almxfl(alm_e, fl)
    alm_b = hp.almxfl(alm_b, fl)

    e_map = hp.alm2map(alm_e, NSIDE)
    b_map = hp.alm2map(alm_b, NSIDE)

    xyz = np.column_stack(hp.pix2vec(NSIDE, np.arange(npix))).astype(np.float32)
    xyz_v = xyz[well_cond]
    e_v = e_map[well_cond].astype(np.float32)
    b_v = b_map[well_cond].astype(np.float32)

    e_norm = np.clip((e_v - e_v.mean()) / (3.0 * e_v.std() + 1e-18), -1.0, 1.0)
    b_norm = np.clip((b_v - b_v.mean()) / (3.0 * b_v.std() + 1e-18), -1.0, 1.0)

    np.save(os.path.join(OUT_DIR, f"TOI_MODE_{band}ghz_emode.npy"), np.column_stack([xyz_v, e_norm]))
    np.save(os.path.join(OUT_DIR, f"TOI_MODE_{band}ghz_bmode.npy"), np.column_stack([xyz_v, b_norm]))
    print(f"  Saved {len(xyz_v):,} unblurred NSIDE={NSIDE} E & B mode pixels for {band} GHz in {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
