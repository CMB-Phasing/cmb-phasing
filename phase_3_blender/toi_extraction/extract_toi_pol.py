
#!/usr/bin/env python3
"""
extract_toi_pol.py — Single-detector-per-run TOI extractor with PSI angle.
Matches extract_toi.py CLI (--freq, --det), skips completed .npy files, frees chunks
during assembly so memory stays flat at 1x file size, and logs crashes.

Usage:
    python3 extract_toi_pol.py --freq 70 --det LFI18M
    python3 extract_toi_pol.py --freq 100 --det 100-1a
"""
import numpy as np
from astropy.io import fits
import os, sys, time, argparse, glob, traceback

TOI_DIR = ""  # ← SET THIS: path to your Planck TOI raw data folder
OUT_DIR = os.environ.get("NPY_DIR", "../planck_npy/pol")

CHUNKS = [f"{i:04d}" for i in range(91, 1544)]
OBT_SCALE = {"LFI": 2.0**-16, "HFI": 2.0**-16}

def find_file(directory, pattern):
    matches = glob.glob(os.path.join(directory, pattern))
    return matches[0] if matches else None

def log_crash(band, det, chunk, err_text):
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    msg = f"\n[{ts}] CRASH on band={band:03d}, det={det}, OD={chunk}\n{err_text}\n"
    sys.stderr.write(msg)
    sys.stderr.flush()
    with open(CRASH_LOG, "a") as f:
        f.write(msg)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=int, required=True, help="Frequency band (30, 44, 70, ...)")
    ap.add_argument("--det", required=True, help="Detector HDU name (LFI27M, 100-1a, ...)")
    args = ap.parse_args()

    band = args.freq
    det = args.det
    instrument = "LFI" if det.startswith("LFI") else "HFI"
    scale = OBT_SCALE[instrument]
    band_dir = os.path.join(TOI_DIR, f"{band:03d}")
    os.makedirs(OUT_DIR, exist_ok=True)

    out_path = os.path.join(OUT_DIR, f"TOI_{band:03d}_{det}_pol.npy")
    if os.path.exists(out_path) and os.path.getsize(out_path) > 1_000_000:
        print(f"SKIP (already exists): {out_path} ({os.path.getsize(out_path)/1e9:.2f} GB)", flush=True)
        return

    t0 = time.time()
    blocks = []
    total = 0
    current_chunk = "INIT"

    print(f"Extracting {band:03d} GHz [{det}] from {band_dir}...", flush=True)

    try:
        for i, chunk in enumerate(CHUNKS):
            current_chunk = chunk
            od_dir = os.path.join(band_dir, chunk)
            ptg_f = find_file(od_dir, f"{instrument}_TOI_{band:03d}-PTG_*OD{chunk}.fits")
            sci_f = find_file(od_dir, f"{instrument}_TOI_{band:03d}-SCI_*OD{chunk}.fits")
            if not ptg_f or not sci_f:
                continue

            with fits.open(sci_f, memmap=True) as hs, fits.open(ptg_f, memmap=True) as hp:
                if det not in hs or det not in hp:
                    continue
                obt_full = hs[1].data['OBT'].astype(np.float64) * scale
                sci_ext = hs[det].data
                ptg_ext = hp[det].data

                sig = sci_ext['SIGNAL' if instrument == "HFI" else det].astype(np.float64)
                flag = sci_ext['FLAG'] if 'FLAG' in sci_ext.columns.names else np.zeros(len(sig), dtype=np.int16)
                phi = ptg_ext['PHI'].astype(np.float64)
                theta = ptg_ext['THETA'].astype(np.float64)
                psi = ptg_ext['PSI'].astype(np.float64)

                valid = np.isfinite(sig) & np.isfinite(psi) & (flag == 0)
                if np.sum(valid) < 100:
                    continue

                s_v = sig[valid]
                p_v = phi[valid]
                t_v = theta[valid]
                o_v = obt_full[valid]
                psi_v = psi[valid]

                x = np.sin(t_v) * np.cos(p_v)
                y = np.sin(t_v) * np.sin(p_v)
                z = np.cos(t_v)

                block = np.column_stack([x, y, z, s_v, o_v, psi_v]).astype(np.float32)
                blocks.append(block)
                total += len(block)

            if (i + 1) % 200 == 0:
                el = time.time() - t0
                rem = el / (i + 1) * (len(CHUNKS) - i - 1)
                print(f"  OD {chunk} ({i+1}/{len(CHUNKS)}): {det}={total:,} pts | {el:.0f}s (~{rem/3600:.1f}h left)", flush=True)

        current_chunk = "SAVE"
        data = np.empty((total, 6), dtype=np.float32)
        pos = 0
        while blocks:
            blk = blocks.pop(0)
            data[pos : pos + len(blk)] = blk
            pos += len(blk)

        np.save(out_path, data)
        print(f"  Saved {out_path} -> shape={data.shape} ({os.path.getsize(out_path)/1e9:.2f} GB), "
              f"PSI=[{data[:,5].min():.3f}, {data[:,5].max():.3f}] rad", flush=True)
        print(f"\nCompleted {band:03d} GHz [{det}] in {(time.time()-t0)/3600:.2f}h", flush=True)

    except Exception:
        log_crash(band, det, current_chunk, traceback.format_exc())
        raise

if __name__ == "__main__":
    main()
