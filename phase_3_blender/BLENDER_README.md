 
## P3 — TOI Blender Multi-Layer GHz & Polarization Stack

4 concentric shell sets across all 9 Planck frequencies (`30 → 857 GHz` — **54 individual `.blend` shells total**), built directly from raw spacecraft Time-Ordered Information (`TOI`) without foreground-cleaning pipelines or wavelet filtering. Desktop GPU and high system RAM recommended.

## Data

| Tier | Source | Size |
|------|--------|------|
| Raw TOI (FITS) | [Planck Legacy Archive](https://irsa.ipac.caltech.edu/data/Planck/release_2/toi/) [0.1.4] | ~24.5 TB |
| Extracted Intensity (NPY) | `extract_toi.py` + `extract_toi_patch.py` (`planck_npy/`) | ~1.5 TB |
| Extracted Polarized (NPY) | `extract_toi_pol.py` + `extract_toi_pol_patch.py` (`planck_npy/pol/`) | ~3.5 TB |
| Solved E/B Modes (NPY) | `solve_be_modes.py` (`planck_npy/modes/`, native `NSIDE=2048`) | ~14 GB |
| Built Shells (.blend) | [Zenodo](https://doi.org/10.5281/zenodo.24770002) [0.1.5] | ~350–400 MB each |

Only the individual shell `.blend` files are included on Zenodo. You need ~30+ TB of free disk to reproduce both intensity and polarization extractions from raw FITS.

## What is in this folder

| Item | Purpose |
|------|---------|
| `toi_extraction/` | FITS → NPY extraction scripts + `solve_be_modes.py` (`NSIDE=2048` Stokes solver) |
| `blender/` | NPY → Blender 3D point-cloud build scripts and batch runners |
| `blender/flux/` | Zero-gradient caustic web shells (`{freq}ghz_flux.blend`, `R + 0.10`, 9 files) |
| `blender/raw_frequencies/` | Raw TOI intensity shells (`{freq}ghz.blend` at `R` + `cmb_layered.blend`, 10 files) |
| `blender/raw_modes/` | Sample-by-sample raw horn-difference (`poldiff`, `R - 0.10`) & PSI-curl (`polcurl`, `R - 0.20`) shells (18 files) |
| `blender/be_modes/` | Unblurred native `NSIDE=2048` spherical harmonic `emode` (`R - 0.10`) & `bmode` (`R - 0.20`) shells (18 files) |
| `planck_npy/` | Extracted intensity NPYs (`_full.npy` + HFI `_patch.npy`, gitignored) |
| `planck_npy/pol/` | Extracted 6-column `[x, y, z, sig, obt, psi]` polarized NPYs (`_pol.npy` + `_pol_patch.npy`, gitignored) |
| `planck_npy/modes/` | Solved `NSIDE=2048` `(E, B)` point-cloud NPYs (gitignored) |

## Pipeline

### Step 1: Download Planck TOI

Download Planck Public Data Release 2 TOI FITS files (`OD 0091` through `OD 1543`, excluding `OD 1540`) from:
https://irsa.ipac.caltech.edu/data/Planck/release_2/toi/ [0.1.4]

### Step 2: Extract Raw Telemetry (FITS → NPY)

Set `TOI_DIR` in `toi_extraction/extract_toi.py` and `toi_extraction/extract_toi_pol.py`:
- `TOI_DIR = "/path/to/your/planck_toi/raw"`

**Intensity (`planck_npy/`):**
- `cd toi_extraction`
- `bash extract_toi_all.sh`
- `bash extract_toi_patch_hfi.sh`

**Polarized Orthogonal & 45°-Rotated Detector Pairs (`planck_npy/pol/`):**
- `bash extract_toi_pol_all.sh`
- `bash extract_toi_pol_patch_hfi.sh`

*(Extracts 9 LFI horns including 45°-rotated pairs `LFI27M/S + LFI28M` at 30 GHz, `LFI24M/S + LFI25M` at 44 GHz, `LFI18M/S + LFI19M` at 70 GHz; 8 HFI orthogonal PSB bolometers across `100–353 GHz`; and `545-1/2` + `857-1/2` unpolarized bolometers as hardware null controls.)*

### Step 3: Build 3D Blender Shells (NPY → `.blend`)

All scripts run from `blender/` using Blender 5.3+:

1. **Raw Frequency Intensity Shells (`blender/raw_frequencies/`):**
   - `export NPY_DIR="../planck_npy"`
   - `export BLEND_DIR="./raw_frequencies"`
   - `bash build_all_solo.sh` (individual `{freq}ghz.blend`)
   - `blender --background --python frequencies_all.py` (combined `cmb_layered.blend`)

2. **Zero-Structure Flux Shells (`blender/flux/`):**
   - `bash build_flux_all.sh` (samples contiguous scan chunks across both `_full.npy` and HFI `_patch.npy`)

3. **Raw Horn-Difference & PSI-Curl Shells (`blender/raw_modes/`):**
   - `bash build_raw_modes_all.sh` (exact `OBT`-matched `sig_1 - sig_2` and `(sig_1 - sig_2) * sin(2*psi)` on 25M raw scan coordinates)

4. **Unblurred `NSIDE=2048` E & B Mode Shells (`blender/be_modes/`):**
   - `bash build_be_modes_all.sh` (runs `../toi_extraction/solve_be_modes.py` in Python venv, then `build_be_modes.py` in Blender)

### Step 4: View

Open any shell in Blender 5.3.1+ (or link layers together across concentric radii):
- `blender raw_frequencies/143ghz.blend`
- `blender flux/143ghz_flux.blend`
- `blender raw_modes/143ghz_poldiff.blend`
- `blender be_modes/30ghz_bmode.blend`
- `blender raw_frequencies/cmb_layered.blend`

Camera targets center, outside looking in. Middle-mouse to orbit.

## Concentric Shell Radii

For each frequency band `R`, layers nest radially so intensity, gradient zeros, and polarization can be overlapped simultaneously:

| Band (GHz) | Detectors (`pol` / `be_modes`) | `bmode` / `polcurl` (`R - 0.20`) | `emode` / `poldiff` (`R - 0.10`) | `raw_frequencies` (`R`) | `flux` (`R + 0.10`) |
|------------|--------------------------------|----------------------------------|----------------------------------|-------------------------|---------------------|
| **30** | `LFI27M`, `LFI27S`, `LFI28M` | 1.80 | 1.90 | **2.00** | 2.10 |
| **44** | `LFI24M`, `LFI24S`, `LFI25M` | 2.05 | 2.15 | **2.25** | 2.35 |
| **70** | `LFI18M`, `LFI18S`, `LFI19M` | 2.30 | 2.40 | **2.50** | 2.60 |
| **100** | `100-1a`, `100-1b` | 2.55 | 2.65 | **2.75** | 2.85 |
| **143** | `143-1a`, `143-1b` | 2.80 | 2.90 | **3.00** | 3.10 |
| **217** | `217-5a`, `217-5b` | 3.05 | 3.15 | **3.25** | 3.35 |
| **353** | `353-3a`, `353-3b` | 3.30 | 3.40 | **3.50** | 3.60 |
| **545** *(null)* | `545-1`, `545-2` | 3.55 | 3.65 | **3.75** | 3.85 |
| **857** *(null)* | `857-1`, `857-2` | 3.80 | 3.90 | **4.00** | 4.10 |

## Key Findings from Raw Telemetry Layering

- **CMB Cold Spot (`L = 209°, B = -57°`) Scan-Geometry Artifact:** Without destriping or `5°` Spherical Mexican Hat Wavelet filtering, raw `NSIDE=2048` `B`-mode shells (`30ghz_bmode.blend`) reveal twin parallel spacecraft scan-ring tracks slicing directly across the Cold Spot marker—showing that its apparent circular "spot" morphology relies on scan-ring geometry and large-angle spatial filtering rather than a compact physical object.
- **Jeans-Fragmented Dust Cores & Unpolarized Pockets:** Genuine physical foreground structures—such as the `+34.0σ` high-latitude beaded dust filament at `(L = 148.57°, B = -49.53°)` and localized low-scatter pockets in `100ghz_poldiff.blend` where orthogonal detectors agree (`sig_1 ≈ sig_2`)—stand out directly in unfiltered telemetry without model-dependent processing.
- **Hardware Null Controls (`545` & `857 GHz`):** Unpolarized spider-web bolometer pairs (`545-1/2`, `857-1/2`) are processed through the exact same polarization pipeline as a baseline check against instrumental systematics.

## Notes

- **Point counts:** 25M points per shell for `raw_frequencies` and `raw_modes`; ~2.5M zero-gradient points (`p10`) for `flux`; up to ~50.3M native sky pixels (`NSIDE=2048`, zero Gaussian smoothing) for `be_modes`.
- **Color ramps:** `arcsinh` normalization for `raw_frequencies` to capture CMB vs. Galactic dynamic range; diverging `Blue → Crisp White (0-crossing) → Red` (`±3 MAD` / `±3σ`) for `raw_modes` and `be_modes`; dark emission (`#050505`) for `flux` caustic webs.
- **Software:** Python 3 (`numpy`, `astropy`, `healpy`) + Blender 5.3.1+ [0.1.5].
