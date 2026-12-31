 
#!/usr/bin/env python3
"""
phase_null.py — Phase-null R/sqrt(N) diagnostic.
Quantifies how phase-quiet the CS is relative to random-phase mocks.
NOTE: This is a diagnostic, not a discriminative test. A sphere always
has phase-cancellation points; this measures WHERE the CS falls in the
distribution, not whether the structure is real. Use the four-way
cross-method comparison for that.
Usage: python phase_null.py --map nilc
       python phase_null.py --map nilc --recenter
"""
import numpy as np
import healpy as hp
from multiprocessing import Pool
import time, json, argparse
import os

from cs_center import CS_L, CS_B, cs_rotator

def idx(l, m): return l*(l+1)//2 + m

BASE = os.environ.get("BASE", "./planck")
RESULTS = os.environ.get("RESULTS", "./Live_Results")
MAPS = {
    "nilc":       f"{BASE}/COM_CMB_IQU-nilc_2048_R3.00_full.fits",
    "commander":  f"{BASE}/COM_CMB_IQU-commander_2048_R3.00_full.fits",
    "sevem":      f"{BASE}/COM_CMB_IQU-sevem_2048_R3.00_full.fits",
    "smica":      f"{BASE}/COM_CMB_IQU-smica_2048_R3.00_full.fits",
}
ELL_MAX = 2000
N_MOCKS = 1000
N_WORKERS = os.cpu_count() or 4
SEED = 42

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
    parser = argparse.ArgumentParser()
    parser.add_argument("--map", required=True, choices=MAPS.keys())
    parser.add_argument("--recenter", action="store_true",
                        help="Recenter a_lm on Cold Spot via rotation")
    args = parser.parse_args()

    t0 = time.time()
    print(f"Map: {args.map}")

    temp, _ = hp.read_map(MAPS[args.map], field=0, h=True)
    temp = np.nan_to_num(temp, nan=0.0)
    nside = hp.get_nside(temp)
    print(f"  Nside={nside}")

    if args.recenter:
        print("  Recentering on Cold Spot...")
        rot = cs_rotator()
        temp = rot.rotate_map_alms(temp)

    print("Computing a_lm...")
    alm_obs = hp.map2alm(temp, lmax=ELL_MAX)
    n_modes = (ELL_MAX + 1) * (ELL_MAX + 2) // 2
    l_of_mode = np.repeat(np.arange(ELL_MAX + 1), np.arange(1, ELL_MAX + 2))
    Cl_per_l = np.array([
        np.mean(np.abs(alm_obs[l*(l+1)//2:(l+1)*(l+2)//2])**2)
        for l in range(ELL_MAX + 1)
    ])
    amp_per_mode = np.sqrt(Cl_per_l[l_of_mode])
    print(f"  Done. {time.time()-t0:.1f}s")

    dls = list(range(20, 701, 10))
    print(f"  {len(dls)} d_l values, {N_MOCKS} mocks, {N_WORKERS} workers")

    print("\nComputing observed R/sqrt(N)...")
    t1 = time.time()
    with Pool(N_WORKERS) as pool:
        Rsn_obs = pool.starmap(compute_dl_vec, [(alm_obs, dl, ELL_MAX) for dl in dls])
    print(f"  Done. {time.time()-t1:.1f}s")

    print(f"\nGenerating {N_MOCKS} mocks...")
    mock_Rsn = np.zeros((N_MOCKS, len(dls)))
    rng = np.random.default_rng(SEED)
    with Pool(N_WORKERS) as pool:
        for i in range(N_MOCKS):
            if (i + 1) % 100 == 0:
                print(f"  Mock {i+1}/{N_MOCKS}  ({time.time()-t0:.0f}s)")
            phases = 2 * np.pi * rng.random(n_modes)
            alm_mock = amp_per_mode * np.exp(1j * phases)
            mock_Rsn[i] = pool.starmap(compute_dl_vec,
                                       [(alm_mock, dl, ELL_MAX) for dl in dls])
    print(f"  Mocks done. {time.time()-t0:.0f}s total")

    print(f"\n{'='*70}")
    print(f"{'d_l':>5} {'Obs':>8} {'Mock_med':>9} {'Pct':>8} {'p-val':>8}  Status")
    print("-" * 70)
    results = []
    significant = []
    for i, dl in enumerate(dls):
        obs = Rsn_obs[i]
        mock_med = np.median(mock_Rsn[:, i])
        pct = np.sum(mock_Rsn[:, i] < obs) / N_MOCKS * 100
        n_exceed = np.sum(mock_Rsn[:, i] >= obs)
        p = (1 + n_exceed) / (1 + N_MOCKS)
        status = ""
        if p < 0.01:
            status = "<== p<0.01"
            significant.append(dl)
        elif p < 0.05:
            status = "p<0.05"
        results.append({"dl": dl, "obs": obs, "mock_median": mock_med,
                        "percentile": pct, "p_value": p})
        print(f"{dl:>5} {obs:>8.3f} {mock_med:>9.3f} {pct:>7.1f}% {p:>8.4f}  {status}")

    out_dir = os.path.join(RESULTS, args.map)
    os.makedirs(out_dir, exist_ok=True)
    out_name = f"phase_null_{args.map}{'_recenter' if args.recenter else ''}.json"
    out_path = os.path.join(out_dir, out_name)
    save = {
        "map": args.map,
        "recentered": args.recenter,
        "ell_max": ELL_MAX,
        "n_mocks": N_MOCKS,
        "seed": SEED,
        "cs_galactic": {"l_deg": CS_L, "b_deg": CS_B},
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "total_seconds": time.time() - t0,
        "significant_dls": significant,
        "results": results,
    }
    with open(out_path, "w") as f:
        json.dump(save, f, indent=2)
    print(f"\n  Saved: {out_path}")

    print(f"\n{'='*70}")
    if significant:
        print(f"  {len(significant)}/{len(dls)} d_l values with p<0.01")
    else:
        print(f"  0/{len(dls)} with p<0.01. Null result.")
    print(f"  Total: {time.time()-t0:.0f}s")
