 
## P3 — TOI Blender GHz Layering

9 concentric shells (one per Planck frequency), each a point cloud of time-ordered scan-path samples. 25M points per shell. Desktop GPU recommended. Laptops will struggle.

## Data

| Tier | Source | Size |
|------|--------|------|
| Raw TOI (FITS) | [Planck Legacy Archive](https://irsa.ipac.caltech.edu/data/Planck/release_2/toi/) | ~30 TB |
| Extracted (NPY) | Run `extract_toi.py` on the raw data | ~1.5 TB |
| Built shells (.blend) | Zenodo (https://doi.org/10.5281/zenodo.24770002) | ~350 MB each |

Only the individual frequencies ({freq}ghz.blend) are included on Zenodo.
You need ~32 TB of free disk to reproduce the full pipeline.

## What is in this folder

| Item | Purpose |
|------|---------|
| `toi_extraction/` | FITS → NPY scripts |
| `blender/` | NPY → Blender build scripts |
| `blender/raw/` | Individual shell .blend files (gitignored, on Zenodo) |
| `planck_npy/` | Extracted NPYs (gitignored) |

## Pipeline

### Step 1: download Planck TOI

https://irsa.ipac.caltech.edu/data/Planck/release_2/toi/

### Step 2: Extract (FITS → NPY)

Set TOI_DIR at the top of toi_extraction/extract_toi.py:
- TOI_DIR = "/path/to/your/planck_toi/raw"

Then run:
- cd toi_extraction
- bash extract_toi_all.sh
- extract_toi_patch_hfi.sh

extract_toi_patch_hfi Produces _patch.npy files that the build scripts merge automatically.

### Step 3: Build (NPY → Blender)

- cd blender
- export NPY_DIR="../planck_npy"
- export BLEND_DIR="./raw"

All 9 as individual files:
- bash build_all_solo.sh

Or one at a time:
- blender --background --python frequencies_single.py -- --shell LFI27M --n 10000000

Or all 9 combined into one:
- blender --background --python frequencies_all.py

Each solo build saves to raw/{freq}ghz.blend. The combined build saves as cmb_layered.blend.

### Step 4: View

Open any {freq}ghz.blend in Blender 5.3.1
- blender raw/30ghz.blend
- blender raw/44ghz.blend
- ...

or for all in one
- blender cmb_layered.blend

Camera targets center, outside looking in. Middle-mouse to orbit.

## Shell Radii

| Shell | GHz | Radius |
|-------|-----|--------|
| LFI27M | 30 | 2.00 |
| LFI24M | 44 | 2.25 |
| LFI18M | 70 | 2.50 |
| HFI100 | 100 | 2.75 |
| HFI143 | 143 | 3.00 |
| HFI217 | 217 | 3.25 |
| HFI353 | 353 | 3.50 |
| HFI545 | 545 | 3.75 |
| HFI857 | 857 | 4.00 |

## Notes

- 25M points per shell. Desktop GPU recommended. Laptops will struggle.
- Random subsampling at load time (seed=42), not sequential.
- arcsinh normalization handles CMB vs foreground dynamic range.
- Blender 5.3+ required.
- TOI_DIR must be set manually — it's machine-specific.
