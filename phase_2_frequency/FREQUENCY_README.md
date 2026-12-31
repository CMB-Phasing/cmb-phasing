 
# P2 — Frequency Phase Structure

Exploratory analysis of Planck PR3 component-separated foreground frequency maps (`30GHz`, `44GHz`, `70GHz`, `100GHz`, `143GHz`, `217GHz`, `353GHz`, `545GHz`, `857GHz` across `NILC`, `Commander`, `SEVEM`, `SMICA`; `Nside=2048`, `R3.00`), with the viewpoint recentered on the CMB Cold Spot and Controls. These are the scripts and the commands used. Nothing here is a claim about physics; the maps are a new way of looking at the data.

## Scripts

| File | Purpose |
|------|---------|
| `phase2_netting_v2.py` | 4-panel square netting map across frequency bands. `--map --cs` |
| `phase2_netting_v3.py` | Oval (Mollweide) netting map across frequency bands. `--map --cs` |
| `phase2_waveform.py` | Azimuthal waveform map per frequency. `--map` |
| `phase2_emode.py` | E-mode (gradient) polarization decomposition per frequency. `--map --cs` |
| `phase2_bmode.py` | B-mode (curl) polarization decomposition per frequency. `--map --cs` |

## Outputs

`Phase2_Results/{map}/{frequency}/` contains PNGs for each analysis across all 4 pipelines (`commander`, `nilc`, `sevem`, `smica`) and 9 bands (`030`–`857`):
- `netting_v2_{map}.png`, `netting_v3_{map}_T.png`, `netting_v3_{map}_zero.png`
- `netting_v2_{map}_cs.png`, `netting_v3_{map}_cs_T.png`, `netting_v3_{map}_cs_zero.png`
- `waveform_azimuthal_{map}.png`
- `emode_{map}_{frequency}.png` / `emode_{map}_{frequency}_cs.png`
- `bmode_{map}_{frequency}.png` / `bmode_{map}_{frequency}_cs.png`

## Data

Planck PR3 foreground component-separation maps (not included, gitignored). Download from the [Planck Legacy Archive](https://pla.esac.esa.int/) into `planck/`:

- `LFI_CompMap_Foregrounds-{commander,nilc,sevem,smica}-{030,044,070}_R3.00.fits` (12 files)
- `HFI_CompMap_Foregrounds-{commander,nilc,sevem,smica}-{100,143,217,353,545,857}_R3.00.fits` (24 files)

## Requirements

Python 3, scipy, healpy, numpy, matplotlib, astropy.

## Run

    cd phase_2_frequency
    bash run_phase2_netting.sh
    bash run_phase2_waveform.sh
    bash run_phase2_modes.sh
