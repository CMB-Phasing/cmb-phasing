
## P1 — CMB Phase Structure

Exploratory analysis of Planck PR3 CMB maps (NILC, Commander, SEVEM, SMICA; Nside=2048, R3.00), with the viewpoint recentered on the CMB Cold Spot. These are the scripts and the commands used. Nothing here is a claim about physics; the maps are a new way of looking at the data, and Controls (other centers) have been run. See `waveform_comparison_{map}.png`.

## Scripts

| File | Purpose |
|------|---------|
| `cs_center.py` | position + rotation self-test |
| `cs_locate.py` | is it actually the coldest disc? |
| `cs_check.py` | do all 4 maps agree it's cold there? |
| `cs_scan.py` | other cold spots? |
| `phase_null.py` | R/sqrt(N) diagnostic, not a discriminative test. `--map {nilc,commander,sevem,smica} --recenter` |
| `excursion_set.py` | Excursion set analysis. Same flags. |
| `polarity_netting_v2.py` | 4-panel square netting map. `--map --cs` |
| `polarity_netting_v3.py` | Oval (Mollweide) netting map. `--map --cs` |
| `map_klein.py` | Fixed-camera 12-panel Klein bottle sequence. `--map --node` |
| `h0_dipole_klein.py` | H0 dipole Klein twist. `--node` |
| `waveform_map.py` | Azimuthal waveform map. `--map` |

## Outputs

 `Live_Results/{map}/` contains PNGs and JSONs for each analysis:
- `phase_null_{map}.json` / `phase_null_{map}_recenter.json`
- `excursion_{map}.png` / `excursion_{map}_recenter.png`
- `excursion_{map}.json` / `excursion_{map}_recenter.json`
- `klein_twist_{map}_{equator,pole}.png`
- `netting_v2_{map}.png`, `netting_v3_{map}_T.png`, `netting_v3_{map}_zero.png`
- `netting_v2_{map}_cs.png`, `netting_v3_{map}_cs_T.png`, `netting_v3_{map}_cs_zero.png`
- `waveform_azimuthal_{map}.png`

`Live_Results/` (loose, map-independent):
- `h0_dipole_klein_{equator,pole}.png`

## Data

Planck PR3 maps (not included). Download from the
[Planck Legacy Archive](https://pla.esac.esa.int/):

- `COM_CMB_IQU-nilc_2048_R3.00_full.fits`
- `COM_CMB_IQU-commander_2048_R3.00_full.fits`
- `COM_CMB_IQU-sevem_2048_R3.00_full.fits`
- `COM_CMB_IQU-smica_2048_R3.00_full.fits`
- `COM_CompMap_Lensing_2048_R2.00.tar` (source of `data/mask.fits.gz`)

Place in a directory and set:

    export BASE="/path/to/that/directory"

## Requirements

Python 3, scipy, healpy, numpy, matplotlib, astropy.

## Run

    cd phase_1_cmb
    bash run_cs_checks.sh
    bash run_phase_null.sh
    bash run_excursion_set.sh
    bash run_polarity_netting.sh
    bash run_map_klein.sh
    bash run_waveform_map.sh
    bash run_h0_dipole_klein.sh
