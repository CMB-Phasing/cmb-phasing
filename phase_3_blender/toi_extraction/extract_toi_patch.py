 
#!/usr/bin/env python3
"""
extract_toi_patch.py — Extract ONLY the missing (flag != 0) samples to patch existing NPY files.
"""
import numpy as np
from astropy.io import fits
import os, time, argparse, glob

TOI_DIR = ""  # ← SET THIS: path to your Planck TOI raw data folder
OUT_DIR = os.environ.get("NPY_DIR", "../planck_npy")

CHUNKS = [f"{i:04d}" for i in range(91, 1544)]
OBT_SCALE = {"LFI": 2.0**-16, "HFI": 2.0**-16}

def find_file(directory, pattern):
    matches = glob.glob(os.path.join(directory, pattern))
    return matches[0] if matches else None

def main():
    if not TOI_DIR:
        raise SystemExit("ERROR: Set TOI_DIR at the top of this script.\n"
                         "It should point to your Planck TOI raw/ folder.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True)
    ap.add_argument("--det", required=True)
    args = ap.parse_args()

    band, det = args.freq, args.det
    instrument = "LFI" if det.startswith("LFI") else "HFI"
    scale = OBT_SCALE[instrument]
    band_dir = os.path.join(TOI_DIR, f"{band:03d}")

    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    all_blocks = []
    total = 0

    for i, chunk in enumerate(CHUNKS):
        ptg_f = find_file(os.path.join(band_dir, chunk), f"{instrument}_TOI_{band:03d}-PTG_*OD{chunk}.fits")
        sci_f = find_file(os.path.join(band_dir, chunk), f"{instrument}_TOI_{band:03d}-SCI_*OD{chunk}.fits")
        if not ptg_f or not sci_f:
            continue

        with fits.open(sci_f) as hs:
            if 'FLAG' not in hs[2].data.columns.names:
                continue
            flag = hs[2].data['FLAG']
            sig = hs[2].data['SIGNAL' if instrument == "HFI" else det].astype(np.float64)

            # ONLY grab the finite points that were previously excluded
            patch = np.isfinite(sig) & ((flag & 24) != 0) & ((flag & 230) == 0)
            if np.sum(patch) == 0:
                continue

            obt = hs[1].data['OBT'][patch].astype(np.float64) * scale
            sig = sig[patch]

        with fits.open(ptg_f) as hp:
            phi = hp[2].data['PHI'][patch].astype(np.float64)
            theta = hp[2].data['THETA'][patch].astype(np.float64)

        x = np.sin(theta) * np.cos(phi)
        y = np.sin(theta) * np.sin(phi)
        z = np.cos(theta)

        block = np.column_stack([x, y, z, sig, obt]).astype(np.float32)
        all_blocks.append(block)
        total += len(block)

        if (i + 1) % 200 == 0:
            el = time.time() - t0
            print(f"  OD {chunk} ({i+1}/{len(CHUNKS)}): {total:,} patch pts, {el:.0f}s")

    data = np.vstack(all_blocks)
    out = os.path.join(OUT_DIR, f"TOI_{det}_patch.npy")
    np.save(out, data)
    print(f"\nDone in {(time.time()-t0)/60:.1f}m -> {out} ({data.shape}, {os.path.getsize(out)/1e9:.2f} GB)")

if __name__ == "__main__":
    main()
