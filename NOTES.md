 
# Framework

## The question

Working hypotheses. Nothing in this file is a peer reviewed result. The README describes what the scripts do; this file is where I think out loud.

## The layers

| # | Dimension | What it is | What it's not |
|---|-----------|-----------|---------------|
| 1 | Data | The 2D readout. The shadow.The a_lm. The binary 1's or 0's. | The thing itself. The projection. |
| 2 | Gravity | The field. The tidal tensor. The caustic. The force. | The medium. The container. |
| 3 | Time | The rotation. The tick. The depth. The TOI axis. | The direction. The position. |
| 4 | Fluid | The water. The plasma. The dust. The melt. | The shape. The geometry. |
| 5 | Shape | The torus. The twist. The cavity. The node. The topology. | The wave. The field. The clock. |
| 6 | Life | The Spirit. The muscle.  The tension. The self-compression. The pull from within. | The passive collapse. The dead weight. The doctrine. |

The "what it's not" column is doing the work.
Each "no" eliminates a dimension from being the answer.


## Waves as state of matter

| Force | State | Character |
|-------|-------|-----------|
| Electric | Plasma | Straight lines, bloom at nodes. |
| Magnetic | Gas | Rotational coupling, spin attachment. |
| Gravity | water, vapor, light | Ripples, vortices. |
| Matter | solid, confinement | decay, shatter. |

inspiration:
- https://www.youtube.com/watch?v=f8O3XMrC8hg

## Chirality of the universe

 Jeans Instability → Universe chirality:

  Two shells: He (outer, superfluid, leads) + H (inner, solid, lags)
  Collapse: He faster (fluid), H slower (solid)
  Mix at U_max collapsing → density spike → proto-stars ignite
  Heat builds ~uniformly, but diameter is changing
  → collision pattern shifts with diameter
  → phase offset (He leads H) is fixed by material
  → asymmetric collision = handedness = chirality
  U_min: He reverses first (expands as bubble)
         H reverses second (delayed, hotter)
  Tick = one full U_max → U_min → U_max cycle
  Chirality = the fixed phase lag, read as the collision asymmetry

  The Perfect Sphere (Superfluid Helium / $\Lambda$). Containerless quantum-cooled helium in space forms a completely uniform, frictionless 3D sphere—just like $\Lambda$ gives space a smooth, uniform background curvature.

  The Mental Cut (3D Geometry). The instant you slice that 3D sphere across any rotation or boundary, the two halves lock into a chiral pair—left and right mirror twins that can never lay uniformly over one another. They are locked in opposite spins when split open.

Source:
- James Jeans, 1902. https://en.wikipedia.org/wiki/Jeans_instability


## The metric

R/√N phase coherence. Derived independently, then identified as the
random-walk / dimensional-analysis toolkit from:

"Hacking physics from the back of a napkin"
- David Wakeham, https://hapax.github.io/physics/teaching/hacks/napkin-hacks/

Hack the tokamak → hack the planet → hack the universe.
Physical things are able to be scaled, magnetic fields, bubbles, waves, canellation pattern, etc.

## Schrödinger's cat

live cat is A.
dead cat is B.
Schrödinger's cat is ?.

The boundary conditions set the center.
The diagonals are a secondary constraint. Both run A–A–?–A–A.
The ends pin it. The diagonals pin it. They agree.


```
[A] [B] [?] [B] [A]  →  ? = A

[B] [A] [?] [A] [B]  →  ? = B

 [A] [B] [?] [B] [A]
 [B] [A] [?] [A] [B]
 [A] [B] [?] [B] [A]
 [B] [A] [?] [A] [B]
 [A] [B] [?] [B] [A]
```

Wave analogy (supported in the lab): Light and water waves under controlled conditions form square patterns set by their boundaries. CMB application (untested): Whether the Cold Spot acts as a boundary of that kind.

Source:
- https://en.wikipedia.org/wiki/Schr%C3%B6dinger's_cat
- https://www.youtube.com/watch?v=e6JLXZN3Ov0
- https://www.youtube.com/watch?v=9D8cPrEAGyc (cross pattern starts at 50 seconds)


## The double slit

Two slits (lobes), one screen (CS).
The pattern at the screen isn't determined by one slit.
It's the relationship between the two that produces the structure.
Change the slit separation and the fringes move.
Same here: the CS sits at a specific angular distance from both lobes,
and that distance sets the pattern frequency.

Source:
- Thomas Young, 1801. https://en.wikipedia.org/wiki/Double-slit_experiment

## The teardrop

The waveform map (R/√N as a function of angular distance from CS)
produces a teardrop shape.
Move the center to any other point and the shape breaks.
The teardrop is a fingerprint of the CS, not a generic feature.
Test: compare at 353/857 GHz where foregrounds are minimal.

## What the scripts test

| Script | Phase | Which layer |
|--------|-------|-------------|
| `phase_null.py` | P1 | Data (`R/√N` phase coherence) |
| `excursion_set.py` | P1 | Data + Shape (cold/hot asymmetry under recentering) |
| `polarity_netting_v2.py` | P1 | Data (`T × \|∇T\|` zero structure) |
| `polarity_netting_v3.py` | P1 | Data (Mollweide zero structure) |
| `map_klein.py` | P1 | Shape (4D embedding, twist) |
| `h0_dipole_klein.py` | P1 | Gravity + Shape (dipole alignment vs CS axis) |
| `waveform_map.py` | P1 | Data + Shape (teardrop uniqueness) |
| `cs_check.py` | P1 | Sanity (CS is where it should be) |
| `phase2_netting_v2.py` / `v3.py` | P2 | Fluid + Data (foreground `T × \|∇T\|` across `30–857 GHz`) |
| `phase2_waveform.py` | P2 | Data + Fluid (frequency-dependent teardrop chord geometry) |
| `phase2_emode.py` / `bmode.py` | P2 | Shape + Magnetic (`E` gradient vs `B` curl modes per band) |
| `build_flux.py` | P3 | Gravity + Data (zero-gradient caustic web across full + patch TOI) |
| `frequencies_single.py` / `all.py` | P3 | Time + Data (raw TOI intensity shells at `R`, 25M pts/band) |
| `build_raw_modes.py` | P3 | Magnetic + Time (sample-by-sample `poldiff` & `polcurl` on raw scan tracks) |
| `solve_be_modes.py` / `build_be_modes.py` | P3 | Shape + Magnetic (unblurred `NSIDE=2048` `E` & `B` shells, ~50.3M pixels) |


## What has been done

### Tested
- 4-method, 9-frequency pipeline with mocks (P1 & P2)
- Foreground separation (`Commander`/`SEVEM` vs `NILC`/`SMICA`) across `30–857 GHz`
- `d_l = 60` recentering candidate (`NILC` only; not confirmed by `SMICA`)
- Native-frame `R/√N`: `Commander` 53/69, `SEVEM` 51/69, `NILC` 3/69, `SMICA` 0/69 at `p < 0.01`
- Recentered on CS: `Commander` 6, `SEVEM` 3, `NILC` 1, `SMICA` 1
- Control center comparison (4 antipodal pairs, no analogous `R/√N` asymmetry)
- Raw TOI Cold Spot audit (`P3`): Unblurred `NSIDE=2048` `B`-mode (`30ghz_bmode.blend`) and raw horn differences (`100ghz_poldiff.blend`) show no compact core or magnetic structure at `(L = 209°, B = -57°)`—instead revealing twin parallel spacecraft scan-ring tracks slicing directly across the CS marker, confirming the Cold Spot's "spot" morphology is a scan-geometry + `5°` wavelet-filtering artifact.
- Real foreground structures in raw TOI (`P3`): Identified genuine Jeans-fragmented dust cores (e.g., `+34.0σ` beaded filament at `L = 148.57°, B = -49.53°`) and calm, low-scatter unpolarized dust pockets (`sig_1 ≈ sig_2` in `100ghz_poldiff.blend`) standing out directly against raw scan noise.

### Built
- `R/√N` metric (derived independently)
- 5-dimensional layer framework
- 12-frame rotation protocol
- P2 9-frequency (`30–857 GHz`) × 4-pipeline (`36` FITS maps) netting, waveform, and `E/B` mode suite
- Raw TOI intensity extraction (`extract_toi.py` + `extract_toi_patch.py`, ~1.5 TB)
- Raw TOI polarized extraction (`extract_toi_pol.py` + `extract_toi_pol_patch.py`, ~3.5 TB across 21 detectors + 12 HFI Galactic patches, including 45°-rotated LFI pairs and `545`/`857 GHz` hardware null controls)
- P3 4-layer 3D Blender stack (54 individual `.blend` shells across `flux/`, `raw_frequencies/`, `raw_modes/`, `be_modes/`)
- Version plan: `v1.0` CMB (`P1`) / `v1.2` foreground (`P2`) / `v1.3` 4-layer raw TOI & polarization stack (`P3`)

### Proposed / Concluded
- Shell/wave ontology at cosmological scale (Jeans instability fragmentation into periodic cores and filaments)
- Four forces as four wave types
- Triboluminescence → Hawking → CMB chain
- Shape: tokamak (not Klein bottle, not plain torus)
- Teardrop = foreground chord geometry (ice in the glass), not CMB-intrinsic chirality
- Cold Spot Conclusion: Cold on large smoothed scales, but not a true localized physical object—raw telemetry shows scan-ring tracks and background static rather than a compact core.
