 
# Framework

## The question

Working hypotheses and untested ideas. Nothing in this file is a result. The README describes what the scripts do; this file is where I think out loud.

Hypothesis (untested): Cold Spot–centered analyses produce structure that other centers don't. Test needed: repeat each analysis with control centers and compare.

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

## Schrödinger's cat

My live cat is A.
My dead cat is B.
Schrödinger's cat is ?.

The center resolves to the state at the ends.

```
[A] [B] [?] [B] [A]  →  ? = A

[B] [A] [?] [A] [B]  →  ? = B

 [A] [B] [?] [B] [A]
 [B] [A] [?] [A] [B]
 [A] [B] [?] [B] [A]
 [B] [A] [?] [A] [B]
 [A] [B] [?] [B] [A]
```
The boundary conditions set the center.
You pick the frame, you pick the ends, the center follows.

Wave analogy (supported in the lab): Light and water waves under controlled conditions form square patterns set by their boundaries. CMB application (untested): Whether the Cold Spot acts as a boundary of that kind.

## The double slit

Two slits (lobes), one screen (CS).
The pattern at the screen isn't determined by one slit.
It's the relationship between the two that produces the structure.
Change the slit separation and the fringes move.
Same here: the CS sits at a specific angular distance from both lobes,
and that distance sets the pattern frequency.

## The teardrop

The waveform map (R/√N as a function of angular distance from CS)
produces a teardrop shape.
Move the center to any other point and the shape breaks.
The teardrop is a fingerprint of the CS, not a generic feature.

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
| cs_check.py | Sanity (CS is where we say it is) |
