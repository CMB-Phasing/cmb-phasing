# CMB Phase Structure & Recentering Diagnostic

Phase structure and excursion set analysis of Planck PR3 CMB maps
(NILC, Commander, SEVEM, SMICA; Nside=2048, R3.00).
Recentering diagnostic showing rotation sensitivity of local phase analysis.

## Scripts

| File | Purpose |
|------|---------|
| `phase_null.py` | Phase-null R/sqrt(N) test. `--map {nilc,commander,sevem,smica} --recenter` |
| `excursion_set.py` | Excursion set analysis. Same flags. |
| `polarity_netting_v2.py` | 4-panel square netting map. `--map` |
| `polarity_netting_v3.py` | Oval (Mollweide) netting map. `--map` |
| `map_klein.py` | Fixed-camera 12-panel Klein bottle sequence. |
| `h0_dipole_klein.py` | H0 dipole Klein twist. |
| `waveform_map.py` | Azimuthal waveform map. |
| `cs_check.py` | Cold Spot verification (galactic l=213.171, b=-59.938). |

## Outputs

`Live_Results/{map}/` contains PNGs and JSONs for each analysis:
- `phase_null_{map}.png` / `phase_null_{map}_recenter.png`
- `excursion_{map}.png` / `excursion_{map}_recenter.png`
- `klein_twist_{map}_{equator,pole}.png`
- `netting_v2_{map}.png`, `netting_v3_{map}_T.png`, `netting_v3_{map}_zero.png`
- `waveform_azimuthal_{map}.png`

## Data

Planck PR3 maps (not included). Download from the
[Planck Legacy Archive](https://pla.esac.esa.int/):

- `COM_CMB_IQU-nilc_2048_R3.00_full.fits`
- `COM_CMB_IQU-commander_2048_R3.00_full.fits`
- `COM_CMB_IQU-sevem_2048_R3.00_full.fits`
- `COM_CMB_IQU-smica_2048_R3.00_full.fits`
- `COM_CompMap_Lensing_2048_R2.00.tar`
- `data/mask.fits.gz`

Place in a directory and set:

    export BASE="/path/to/that/directory"

## Requirements

Python 3, healpy, numpy, matplotlib, astropy.

## Run

    bash run_phase_null.sh
    bash run_excursion_set.sh
    bash run_polarity_netting.sh
    bash run_map_klein.sh
    bash run_waveform_map.sh
