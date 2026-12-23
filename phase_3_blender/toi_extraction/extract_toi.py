 
#!/usr/bin/env python3
"""
extract_toi.py — Planck TOI FITS → NPY (one channel per run)

Usage:
    python extract_toi.py --freq 30 --det LFI27M
    python extract_toi.py --freq 44 --det LFI24M
    python extract_toi.py --freq 100 --det 100-1a

Output: planck/TOI_{det}_full.npy  →  [x, y, z, sig, t]  (float32)
"""
import numpy as np
from astropy.io import fits
import os, time, argparse, glob

TOI_DIR = ""  # ← SET THIS: path to your Planck TOI raw data folder
OUT_DIR = os.environ.get("NPY_DIR", "../planck_npy")

CHUNKS = [f"{i:04d}" for i in range(91, 1544)]

# LFI: OBT is 2^-16 seconds. HFI: OBT is 2^-16 seconds.
OBT_SCALE = {"LFI": 2.0**-16, "HFI": 2.0**-16}

def find_file(directory, pattern):
    """Glob for the file, return first match or None."""
    matches = glob.glob(os.path.join(directory, pattern))
    return matches[0] if matches else None

def main():
    if not TOI_DIR:
        raise SystemExit("ERROR: Set TOI_DIR at the top of this script.\n"
                         "It should point to your Planck TOI raw/ folder.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, help="Frequency band (30, 44, 70, ...)")
    ap.add_argument("--det", required=True, help="Detector name (LFI27M, LFI24M, HFI100, ...)")
    args = ap.parse_args()

    band = args.freq
    det = args.det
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
            obt = hs[1].data['OBT'].astype(np.float64) * scale
            if instrument == "HFI":
                sig = hs[2].data['SIGNAL'].astype(np.float64)
            else:
                sig = hs[2].data[det].astype(np.float64)
            if 'FLAG' in hs[2].data.columns.names:
                flag = hs[2].data['FLAG']
            else:
                flag = np.zeros(len(sig), dtype=np.int16)

        with fits.open(ptg_f) as hp:
            phi = hp[2].data['PHI'].astype(np.float64)
            theta = hp[2].data['THETA'].astype(np.float64)

        # Filter: finite signal + good flag
        valid = np.isfinite(sig) & (flag == 0)
        if np.sum(valid) < 100:
            continue

        sig = sig[valid]
        phi = phi[valid]
        theta = theta[valid]
        obt = obt[valid]

        x = np.sin(theta) * np.cos(phi)
        y = np.sin(theta) * np.sin(phi)
        z = np.cos(theta)

        block = np.column_stack([x, y, z, sig, obt]).astype(np.float32)
        all_blocks.append(block)
        total += len(block)

        if (i + 1) % 200 == 0:
            el = time.time() - t0
            rem = el / (i + 1) * (len(CHUNKS) - i - 1)
            print(f"  OD {chunk} ({i+1}/{len(CHUNKS)}): "
                  f"{total:,} pts, {el:.0f}s, ~{rem/3600:.1f}h left")

    data = np.vstack(all_blocks)
    out = os.path.join(OUT_DIR, f"TOI_{det}_full.npy")
    np.save(out, data)

    el = time.time() - t0
    print(f"\nDone in {el/3600:.1f}h")
    print(f"  {out}")
    print(f"  Shape: {data.shape}  ({os.path.getsize(out)/1e9:.2f} GB)")
    print(f"  Time range: {data[:,4].min():.0f}s – {data[:,4].max():.0f}s")

if __name__ == "__main__":
    main()
