 
#!/usr/bin/env python3
"""
extract_toi_pol_patch.py — Single-pass patch extractor for flagged (flag != 0) samples
with PSI angle: [x, y, z, sig, obt, psi] (float32).

Usage:
    python extract_toi_pol_patch.py --freq 30
    python extract_toi_pol_patch.py --freq 143
"""
import numpy as np
from astropy.io import fits
import os, time, argparse, glob

TOI_DIR = ""  # ← SET THIS: path to your Planck TOI raw data folder
OUT_DIR = os.environ.get("NPY_DIR", "../planck_npy/pol")

CHUNKS = [f"{i:04d}" for i in range(91, 1544)]
OBT_SCALE = {"LFI": 2.0**-16, "HFI": 2.0**-16}

BAND_PAIRS = {
    30:  ("LFI", "LFI27M", "LFI27S"),
    44:  ("LFI", "LFI24M", "LFI24S"),
    70:  ("LFI", "LFI18M", "LFI18S"),
    100: ("HFI", "100-1a", "100-1b"),
    143: ("HFI", "143-1a", "143-1b"),
    217: ("HFI", "217-5a", "217-5b"),
    353: ("HFI", "353-3a", "353-3b"),
    545: ("HFI", "545-1",  "545-2"),
    857: ("HFI", "857-1",  "857-2"),
}

def find_file(directory, pattern):
    matches = glob.glob(os.path.join(directory, pattern))
    return matches[0] if matches else None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, choices=BAND_PAIRS.keys())
    args = ap.parse_args()

    band = args.freq
    instrument, det1, det2 = BAND_PAIRS[band]
    scale = OBT_SCALE[instrument]
    band_dir = os.path.join(TOI_DIR, f"{band:03d}")

    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    blocks_1 = []
    blocks_2 = []
    total_1 = 0
    total_2 = 0

    print(f"Extracting PATCH {band:03d} GHz pair: {det1} + {det2}...")

    for i, chunk in enumerate(CHUNKS):
        od_dir = os.path.join(band_dir, chunk)
        ptg_f = find_file(od_dir, f"{instrument}_TOI_{band:03d}-PTG_*OD{chunk}.fits")
        sci_f = find_file(od_dir, f"{instrument}_TOI_{band:03d}-SCI_*OD{chunk}.fits")
        if not ptg_f or not sci_f:
            continue

        with fits.open(sci_f, memmap=True) as hs, fits.open(ptg_f, memmap=True) as hp:
            obt_full = hs[1].data['OBT'].astype(np.float64) * scale

            for det, b_list in ((det1, blocks_1), (det2, blocks_2)):
                if det not in hs or det not in hp:
                    continue
                sci_ext = hs[det].data
                if 'FLAG' not in sci_ext.columns.names:
                    continue
                flag = sci_ext['FLAG']
                sig = sci_ext['SIGNAL' if instrument == "HFI" else det].astype(np.float64)

                patch = np.isfinite(sig) & ((flag & 24) != 0) & ((flag & 230) == 0)
                if np.sum(patch) == 0:
                    continue

                ptg_ext = hp[det].data
                s_v = sig[patch]
                p_v = ptg_ext['PHI'][patch].astype(np.float64)
                t_v = ptg_ext['THETA'][patch].astype(np.float64)
                o_v = obt_full[patch]
                psi_v = ptg_ext['PSI'][patch].astype(np.float64)

                x = np.sin(t_v) * np.cos(p_v)
                y = np.sin(t_v) * np.sin(p_v)
                z = np.cos(t_v)

                block = np.column_stack([x, y, z, s_v, o_v, psi_v]).astype(np.float32)
                b_list.append(block)
                if det == det1:
                    total_1 += len(block)
                else:
                    total_2 += len(block)

        if (i + 1) % 200 == 0:
            el = time.time() - t0
            print(f"  OD {chunk} ({i+1}/{len(CHUNKS)}): {det1}={total_1:,}, {det2}={total_2:,} patch pts | {el:.0f}s")

    for det, b_list in ((det1, blocks_1), (det2, blocks_2)):
        if not b_list:
            print(f"  No patch samples for {det}")
            continue
        data = np.vstack(b_list)
        out = os.path.join(OUT_DIR, f"TOI_{band:03d}_{det}_pol_patch.npy")
        np.save(out, data)
        print(f"  Saved {out} -> shape={data.shape} ({os.path.getsize(out)/1e9:.2f} GB)")

    print(f"\nCompleted PATCH {band:03d} GHz in {(time.time()-t0)/60:.1f}m")

if __name__ == "__main__":
    main()
