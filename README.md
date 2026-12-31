 
# CMB-Phasing

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24770002.svg)](https://doi.org/10.5281/zenodo.24770002)

Exploratory analysis of Planck PR3 CMB/foreground maps and raw PR2 Time-Ordered Information (TOI) scan-path telemetry, with the viewpoint recentered on the CMB Cold Spot and control regions.

Nothing here is a claim about physics. The maps and 3D point clouds are a new way of looking at the data.

## Disclaimer

    This project was developed with AI assistance (Brave Ask AI & Gemini).
    Author is not a physicist; results are exploratory and have not been peer reviewed.

## Versions

| Phases | Scope | Status |
|--------|-------|--------|
| P1 | CMB phase structure (PR3 component-separation HEALPix maps) | active |
| P2 | Frequency phase & E/B mode structure (36 PR3 foreground maps, 30–857 GHz) | active |
| P3 | Raw TOI 3D Blender multi-layer onion (`flux`, `raw_frequencies`, `raw_modes`, `be_modes`) | active |

| vX.Y.Z | Releases |
|--------|----------|
| X | base project |
| Y | phases started |
| Z | new scripts or updates |

## P1 — CMB Phase Structure

Scripts for $R/\sqrt{N}$ diagnostics, excursion sets, polarity netting, Klein bottle sequences, and azimuthal waveform maps on Planck PR3 component-separation maps (`NILC`, `Commander`, `SEVEM`, `SMICA`; `Nside=2048`).

See `phase_1_cmb/` for scripts and `NOTES.md` for hypotheses.

## P2 — Frequency Phase Structure

Frequency-by-frequency netting, azimuthal waveform, and E/B polarization mode diagnostics across all 9 Planck bands (`30`, `44`, `70`, `100`, `143`, `217`, `353`, `545`, `857 GHz`) and all 4 PR3 foreground component-separation pipelines (`Commander`, `NILC`, `SEVEM`, `SMICA`; `Nside=2048`).

See `phase_2_frequency/` for scripts and `Phase2_Results/` output structure.

## P3 — TOI Blender Multi-Layer GHz & Polarization Stack

4 concentric 3D shell sets across all 9 Planck frequencies (`30 → 857 GHz` — **54 individual `.blend` shells total**), built directly from raw PR2 spacecraft Time-Ordered Information (`TOI`) without foreground-cleaning pipelines or wavelet smoothing (Blender v5.3.1+):

- **`flux/` (`R + 0.10`):** Zero-gradient caustic web (`|T_ac · ∇T| < p10`) sampled across full-sky and Galactic-plane patch scans.
- **`raw_frequencies/` (`R`):** Raw TOI total intensity point clouds (25M samples per shell, `arcsinh` color ramp) + combined `cmb_layered.blend`.
- **`raw_modes/` (`R - 0.10` & `R - 0.20`):** Sample-by-sample raw orthogonal/45°-rotated horn differences (`poldiff`: `sig_1 - sig_2`) and PSI-modulated curl (`polcurl`: `(sig_1 - sig_2) * sin(2ψ)`) across 25M raw scan coordinates, including `545` & `857 GHz` unpolarized hardware null controls.
- **`be_modes/` (`R - 0.10` & `R - 0.20`):** Unblurred native `NSIDE=2048` spherical harmonic `E-mode` (gradient) and `B-mode` (curl) shells solved directly from raw `(I, Q, U)` telemetry (~50.3M sky pixels per shell).

See `phase_3_blender/` and `BLENDER_README.md` for extraction and build instructions.

## Citation

T. H. Phasing. (2026).
CMB phase structure + recentering diagnostic
Zenodo. https://doi.org/10.5281/zenodo.24770002

## Data & Acknowledgements

CMB & Foreground maps: Planck PR3 Legacy Maps,
European Space Agency, https://doi.org/10.5270/esa-zfx8b4s

Time-ordered data: Planck PR2 TOI,
Planck Collaboration, https://doi.org/10.26131/IRSA560
