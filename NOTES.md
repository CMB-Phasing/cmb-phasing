 
# Framework

## The question

Working hypotheses. Nothing in this file is a result. The README describes what the scripts do; this file is where I think out loud.

## The layers

| # | Dimension | What it is | What it's not |
|---|-----------|-----------|---------------|
| 1 | Data | The 2D readout. The shadow. The a_lm. The R/√N. | The thing itself. The projection. |
| 2 | Gravity | The field. The tidal tensor. The caustic. The force. | The medium. The container. |
| 3 | Fluid | The water. The plasma. The dust. The melt. | The shape. The geometry. |
| 4 | Time | The rotation. The tick. The depth. The TOI axis. | The direction. The position. |
| 5 | Shape | The torus. The twist. The cavity. The node. The topology. | The wave. The field. The clock. |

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

 Jeans Instability → chirality:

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

| Script | Which layer |
|--------|-------------|
| phase_null.py | Data (R/√N phase coherence) |
| excursion_set.py | Data + Shape (cold/hot asymmetry under recentering) |
| polarity_netting_v2.py | Data (T × \|∇T\| zero structure) |
| polarity_netting_v3.py | Data (Mollweide zero structure) |
| map_klein.py | Shape (4D embedding, twist) |
| h0_dipole_klein.py | Gravity + Shape (dipole alignment vs CS axis) |
| waveform_map.py | Data + Shape (teardrop uniqueness) |
| cs_check.py | Sanity (CS is where it should be) |

## What has been done

### Tested
- 4-method, 9-frequency pipeline with mocks
- Foreground separation (Commander/SEVEM vs NILC/SMICA)
- d_l = 60 recentering candidate (NILC only. Not confirmed by SMICA)
- Control center comparison (4 antipodal pairs, no analogous R/√N asymmetry)

### Built
- R/√N metric (derived independently)
- 5-dimensional layer framework
- 12-frame rotation protocol
- TOI extraction pipeline (FITS → NPY, 9 channels, 75.5B points)
- Blender onion (9 shells, 25M pts each, arcsinh color ramp)
- Version plan: v1 CMB / v2 foreground / v3 TOI

### Proposed
- Shell/wave ontology at cosmological scale
- Cold spot = south pole of field geometry
- Four forces as four wave types
- Triboluminescence → Hawking → CMB chain
- Shape: tokamak (not Klein bottle, not plain torus)
- Teardrop = foreground chord geometry (ice in the glass), not CMB-intrinsic chirality
