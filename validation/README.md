# Checked against CalculiX

[CalculiX](http://www.calculix.de) is an established open-source structural FEA code. `ccx.py` writes layerwise's models out as
CalculiX input, runs it and reads the answers back. `l_bracket_check.py` runs the example L-bracket (printed on its
side, 100 N on the shelf hole, one wall screw, push-only wall) three ways.

These tables record past runs. The first table used the old 2.5 mm exclusion around the whole wall
and included zero indices in its percentiles. The current script excludes cells touching bearing nodes
at the wall and uses positive indices per mode. It shares the voxel mask between solvers and weights
tetrahedra by volume. Expect different failure loads when rerunning it. See the 21 December entry for
the effect of changing the wall rule. The [README](../README.md) and [examples](../examples/) give current results.

```
apt install calculix-ccx && pip install gmsh
python examples/l_bracket/make_stl.py
python validation/l_bracket_check.py y
```

With the current exclusion and percentile rules, the voxel calculation alone gives **228.1, 209.5
and 176.5 N** at 1.5, 1.0 and 0.75 mm respectively (y up, 100 N, estimated walls and infill).
Sag is unchanged. The CalculiX results below belong to the earlier check.

### Original comparison

| Solver and mesh | Elements | Sag at the load, mm | First failure, N |
|---|---|---|---|
| layerwise, 1.5 mm voxels | 5,984 | 8.599 | 264 |
| CalculiX, same 1.5 mm voxels | 5,984 | 8.599 | 264 |
| layerwise, 1.0 mm voxels | 20,136 | 8.049 | 255 |
| CalculiX, same 1.0 mm voxels | 20,136 | 8.049 | 255 |
| layerwise, 0.75 mm voxels | 47,808 | 9.139 | 217 |
| CalculiX, 2.0 mm quadratic tetrahedra | 18,079 | 8.528 | 249 |
| CalculiX, 1.5 mm quadratic tetrahedra | 33,528 | 8.671 | 225 |

**Same mesh.** Given layerwise's voxels element for element, CalculiX returns its displacements and stresses to seven digits
in all three build orientations, walls and infill included. With its own surface contact for the wall it lands on the
same contact patch: sag within 0.001%, wall force 120.8 N against layerwise's 120.7 N.

**Independent mesh.** Tetrahedra that follow the real outline, with walls, skins and infill assigned from a 0.25 mm
map, give 8.5 to 8.7 mm of sag and 225 to 249 N. The voxels give 8.0 to 9.1 mm and 217 to 264 N. Both families move
with element size by about the same amount, so the spread is the price of meshing a sharp inside corner, not of
voxels.

**Buckling.** On the same mesh layerwise's lowest buckling factor matches CalculiX's `*BUCKLE` to four digits (a column, and
the L-bracket with walls and infill: 17.527 against 17.530).

**The Rust core** (`core/`) matches the Python solver to ten digits on the cases above, with the same contact patch.

Two things this check found and fixed: the buckling routine could return a higher mode when its starting guess was
too high, and it read stress at element centres only, which put the L-bracket 5% high. And one thing about CalculiX:
its surface contact left the tetrahedral bracket stuck to the wall (5 mm of sag), so the tetrahedral runs use the
node-by-node push-only loop in `ccx.push_only`, with CalculiX doing each linear solve.

**Two parts in contact** (`two_part_check.py`): a beam lying loose across two pillars, pushed down at mid-span, so it
bears on the pillars' inner edges and lifts at its ends. CalculiX uses its surface contact on the same mesh.

| Grid | Sag, mm (layerwise / CalculiX) | Lift-off at the end, mm | Peak stress, MPa | Seconds |
|---|---|---|---|---|
| 2 mm | 0.3487 / 0.3452 | 0.1740 / 0.1796 | 19.30 / 19.31 | 0.2 / 1.1 |
| 1 mm | 0.3237 / 0.3241 | 0.1256 / 0.1265 | 17.80 / 17.83 | 0.8 / 15 |
| 0.5 mm | 0.3124 / 0.3125 | 0.1262 / 0.1262 | 21.82 / 21.83 | 8 / 435 |

**A build axis and a material per part** (`two_part_check.py 1.0 mixed`): the same beam and pillars at 1 mm, the base in
PETG with z up, the beam in a soft made-up material (E 120 / 90 MPa) with x up. In CalculiX each part is its own
orthotropic material with its own orientation.

| | layerwise | CalculiX |
|---|---|---|
| Sag at the load, mm | 4.2738 | 4.2935 |
| Lift-off at the beam's end, mm | 2.7978 | 2.8076 |
| Peak stress in the base, MPa | 12.10 | 12.00 |
| Peak stress in the beam, MPa | 15.03 | 15.06 |
| Seconds | 0.7 | 18 |

Within 0.5 %, the same gap as the one-material run above; it comes from the two contact methods, not the materials (the
next check has no contact and agrees to seven digits). Both codes are linear, so a 4 mm sag on a 6 mm beam is a
comparison of the sums, not a prediction.

**Bead direction** (`bead_check.py`): the example L-bracket sliced by Bambu Studio 2.9.2 (4 walls, 15 % infill), 1.5 mm
grid, held at its screw hole only, 100 N on the shelf, with `"bead"` on. Each class (shell or infill, one of 8 bead
directions) is a CalculiX element set with orthotropic constants and its own `*ORIENTATION`.

| Build axis | Classes | Deflection, mm (layerwise / CalculiX) | Peak stress, MPa | Largest stress difference | Peak in-layer / between-layer index |
|---|---|---|---|---|---|
| y | 4 | 8.80284 / 8.80284 | 30.024 / 30.024 | 1e-7 of peak | 0.6583 / 0.4584, both codes |
| z | 10 | 10.04547 / 10.04547 | 29.290 / 29.290 | 1e-7 of peak | 0.5152 / 1.3483, both codes |

This checks the mechanics (stiffness per class, rotation to the bead direction, stress back in the bead's axes). It
does not check the material figures across the bead, which are assumptions (`materials.py`: Ey, Yt, Sy default to the
across-layer Ez, Zt, S), and nothing here has been compared with a printed part.

How aligned is a cell? For each cell the G-code reader keeps the volume-weighted mean of (cos 2a, sin 2a) of the path
direction; its length is 1 when every line runs one way and 0 for a +45/-45 stack. On the same bracket, three build axes:

| Grid | Wall cells: median (10th percentile) | Skin cells: median | Skin cells at 0.8 or more |
|---|---|---|---|
| 0.5 mm | 1.00 (1.00) | 0.71 | 27 to 38 % |
| 1 mm | 1.00 (0.91 to 0.94) | 0.29 (0.76 for build y, which has few skin cells) | 0 to 1 % |
| 1.5 mm | 1.00 (0.92) | 0.29 (0.62 for build y) | 0 % (17 % for build y) |
| 2 mm | 0.98 (0.04 to 0.92) | 0.27 to 0.39 | 0 % |

So walls are aligned at 1 and 1.5 mm (nine cells in ten at 0.9 or more), and crossed skins are not once a cell spans
five or more layers (1 mm grid, 0.2 mm layers). A cell counts as aligned at 0.8 or more. At 0.5 mm a cell holds two or
three layers and a third of skin cells pass, so below a 1 mm grid the skin directions are not to be trusted; at 2 mm
some wall cells mix two directions and drop out. Aligned share of the shell at 1 mm: 70 % (x), 92 % (y), 70 % (z).

Effect on the sliced L-bracket (wall and screw supports as in the example, 100 N, PETG, 1 mm grid), off / on:

| Build axis | Deflection, mm | First failure, N, median | Weak-layer quartile (p25), N | Governs |
|---|---|---|---|---|
| x | 10.07 / 10.07 | 114 / 114 | 92 / 92 | between layers |
| y | 8.27 / 8.40 | 256 / 257 | 256 / 226 | in-layer |
| z | 10.00 / 10.01 | 187 / 188 | 138 / 138 | between layers |

The ranking (y, z, x) does not change, here or at 1.5 mm. The one visible move is build y at the weak quartile: with the
across-bead strength as low as the weak-layer figure, tension across the walls starts to govern.

**Buckling in the Rust core** (LOBPCG) gives the same factors as the Python route and CalculiX above.

**G-code.** For the example bracket sliced on its side in Bambu Studio, the reader recovers the slicer's own total to
five digits (13,820.7 against 13,820.64 mm3). At 0.5 mm, 99.5% of the cells it calls wall or skin are ones the estimate
also calls shell. The estimate's mass swings with grid size (18.96 g at 1 mm, 15.76 g at 0.5 mm against 17.38 g
sliced); with G-code the sag moves 3.6% across 1.5, 1.0 and 0.75 mm grids instead of 12%.

**Slicing in the tool.** The example bracket on its side, sliced by the tool with Bambu Studio 2.9 (4 walls, 15%
infill, the slicer's defaults otherwise), against the estimate:

| Grid | Estimate: mass, sag, first failure | Sliced: mass, sag, first failure |
|---|---|---|
| 1.5 mm | 16.04 g, 8.60 mm, 260 N | 17.18 g, 8.56 mm, 294 N |
| 1.0 mm | 18.87 g, 8.05 mm, 255 N | 17.18 g, 8.27 mm, 256 N |
| 0.75 mm | 15.46 g, 9.14 mm, 216 N | 17.18 g, 8.89 mm, 228 N |

The sliced mass is the 17.18 g in the G-code's own header at every grid size. Sag moves 7% across the three grids
against 13% for the estimate. The failure load still moves with grid size either way, so the rule stands: compare at
one `h`. On all three build axes the grid turned back from the slicer matches the mesh cell for cell (20,136 of
20,136 at 1 mm). These figures are for Bambu Studio. PrusaSlicer 2.7.2 was tested separately (#33).
Snapmaker Orca 2.4.3 gives 107.9, 202.0 and 95.6 N on the L-bracket (x, y, z up) where Bambu Studio 2.9.2 gives 108.2, 202.2 and 97.3 N.
Standard OrcaSlicer remains unverified.

**The add/remove map** (`sensitivity_check.py`). Is its advice right? For each example bracket, printed on its side
at 1 mm: one change the map recommends and the same change where it advises against, made as new STLs and rerun.
Changes are relative to the unchanged part; stiffness is load over sag.

L-bracket (18.87 g, 255 N). The map says add at the corner, x 40-60, z 50-60 (48% of the strain energy in 21% of the
mass) and remove at the shelf tip, x 0-10 (9% of the mass, 0.1% of the energy).

| Change | Map says | Mass | Stiffness | First failure | Smooth score |
|---|---|---|---|---|---|
| Shelf 4 mm thicker next to the corner | add here | +2.1% | +22.4% | +75.5% | +70.9% |
| The same 4 mm under the shelf tip | not here | +4.7% | +0.1% | 0.0% | +0.6% |
| Shelf tip thinned from 6 to 3 mm | remove here | -2.8% | -0.1% | -0.1% | -0.4% |
| The same cut next to the corner | not here | -1.5% | -40.3% | -54.6% | -55.2% |

Bracket with a loose strut (23.15 g, 438 N). The map says add at the lower stop block the strut bears on (21% of the
energy in 4% of the mass) and lists the upper stop block for removal.

| Change | Map says | Mass | Stiffness | First failure | Smooth score |
|---|---|---|---|---|---|
| Lower stop block 6 mm deeper | add here | +1.1% | +12.9% | +30.9% | +28.3% |
| The same block on the wall leg above the strut | in neither list | +1.4% | -0.1% | -0.2% | +0.2% |
| Upper stop block halved | remove here | -0.7% | -0.1% | -0.6% | -0.6% |
| Lower stop block halved | not here | -0.4% | -10.7% | -16.4% | -39.9% |

All eight went the way the map said. The four changes that should do nothing moved every stiffness and strength number by under 1%, which
is also the best figure there is for how repeatable a comparison on one grid is when the change lines up with the grid.
The changes were chosen by hand inside the map's regions (the script stops if a box is not where the map says); the
tool does not yet make the change itself. Two parts, one load each, one orientation: not a general proof.

**Grid spread** (`layerwise run --grid-spread`: the same case at 1.0 and 1.25 mm, difference over the mean).

| Case | Mass | First failure | Smooth score | Sag | Strength/weight |
|---|---|---|---|---|---|
| L-bracket, build x | 13% | 1% | 2% | 6% | 11% |
| L-bracket, build y | 26% | 4% | 3% | 9% | 22% |
| L-bracket, build z | 13% | 8% | 1% | 3% | 4% |
| Strut bracket, build y | 23% | 28% | 25% | 23% | 5% |

Earlier versions used fixed noise thresholds when measurements were missing. Current versions
leave grid-dependent metrics unjudged in that case. The mass estimate jumps most because 1.8 mm of wall is one or two
cells; with G-code the mass is the slicer's and does not move. The strut bracket's 6 mm stop blocks do not fit a
1.25 mm grid, which is why it moves so much.

**Set displacements, solid parts, springs, natural frequencies** (`features_check.py`, 1 mm grid, same mesh in CalculiX).
The model is the beam on two pillars from above.

A. The beam's middle is moved down 0.3 mm in place of the 200 N (contact pairs with a held displacement; CalculiX:
a non-zero `*BOUNDARY`). D. A 30 x 12 x 16 mm block against a push-only wall, a 4 mm patch screwed, its free end moved
0.1 mm down so it pivots on the screw and 70 of 196 wall nodes stay in contact.

| | A: layerwise | A: CalculiX | D: layerwise | D: CalculiX |
|---|---|---|---|---|
| Force it takes, N | 192.69 | 192.46 | 23.14 | 23.13 |
| Peak stress, MPa | 16.71 | 16.71 | 4.24 | 4.24 |
| Median element stress difference, of peak | 2.5e-04 | | 2.1e-05 | |
| Other movement, mm (A: lift-off at the beam's end, D: free end along x) | 0.1199 | 0.1206 | -0.00502 | -0.00501 |

B. The beam is an isotropic board (E 2500 MPa, nu 0.3), the base stands on springs (300, 300 and 2000 N/mm along x, y
and z, shared between its bottom nodes; CalculiX: `SPRING1` elements), 200 N at mid-span.

| | layerwise | CalculiX |
|---|---|---|
| Sag at the load, mm | 0.2906 | 0.2907 |
| Base sinks on its springs, mm (200 / 2000 = 0.1) | 0.1000 | 0.1000 |
| Board's end moves up, mm | -0.0578 | -0.0578 |
| Peak stress, MPa | 14.24 | 14.25 |
| Median element stress difference | 8.6e-05 of peak | |

C. The base alone on those springs with 2 kg shared between its pillar-top nodes. CalculiX gets the same lumped masses as
`MASS` elements, so this compares the eigen-solve, not the lumping. First six frequencies, Hz:

| layerwise core | layerwise without the core (scipy) | CalculiX |
|---|---|---|
| 37.751, 39.713, 48.338, 73.321, 119.073, 141.705 | the same six | the same six |

Hand formulas, in the tests, on a 6 x 6 x 30 mm bar in pure tension: a held 0.3 mm stretch takes E A d / L to six
digits; an even spring bed in series with the bar gives the series stiffness to six digits; an isotropic bar's index
is its stress over its strength; 7 kg on the bar's end rings at sqrt(k / (m + bar / 3)) / 2 pi within 1% (103.1 against
104.2 Hz, the mass being shared equally between nodes, not by area).

Reactions leave out the forces between parts (issues 91 and 92): a block stuck to a glass block held on every node, pressed with 100 N and
pushed sideways with 30 N, returns both at the glass to 0.1 N. The sideways tie of a sliding pair is a thousandth of the softer part's
stiffness, so the L-bracket on a screw as its own part gives 217.4, 216.5 and 216.4 N with the screw at 20, 200 and 2000 GPa; tied by the
stiffer part it gave 217.7 and 219.6 N and did not settle at 2000 GPa.

Not yet checked against CalculiX: a gap closing within one part (tested only against the gap size), the sideways
tie that stops loose parts drifting, and natural frequencies with contact pairs or a push-only patch held (they run;
no comparison was made). Lumped against consistent mass has only the bar formula above behind it.

The failure predictions have not been checked against a break test of a printed part. The next section compares them
with test bars.

## MyTechFun's bending bar and shear pin (26 December 2026)

`mytechfun_check.py` runs MyTechFun's PETG bending bar as a case and holds the result against his measured medians
(mytechfun.com; family medians and quartiles only). His pieces are solid, so no wall or infill estimate is involved.

**What is independent.** The layer strengths in the PETG card are his upright / flat ratios, so his tensile and
layer-adhesion bars would test nothing. His bending strength and stiffness feed nothing for PETG: in-layer strength
(48 MPa) and modulus (1790 MPa) are Bambu's datasheet figures. His own tensile median is 48.8 MPa (n = 37), so the
source of the strength does not affect the comparison.

**What is known of the test.** The bar is 80 x 10 x 4 mm (mytechfun.com/pla/). The page gives no span. The workbook
does, by its own arithmetic: bending strength over maximum load is 0.600 on all 50 filaments that have both, which is a
64 mm span on this bar, and flexural modulus times deflection is the constant of a 50 mm span with 1.25 kg on 236 of
243. Assumed: the bar is printed flat, and the supports and loading nose are lines.

| Solid bar, z up, PETG | First failure, 64 mm span, N | Governs | Modulus from the sag, 64 / 50 mm span, MPa |
|---|---|---|---|
| layerwise, 1 mm grid | 113 | in-layer | 1821 / 1803 |
| layerwise, 0.5 mm grid | 94.1 | in-layer | 1778 / 1759 |
| layerwise, 0.33 mm grid | 89.5 | in-layer | 1769 / 1750 |
| Beam formula with the card's 48 MPa and 1790 MPa | 80 | | 1790 |
| Measured: median (middle half, filaments) | 135.6 (134.7 to 138.1, n = 5), maximum load | | 2086 (2064 to 2110, n = 5) / 1535 (1377 to 1641, n = 31) |

**Strength.** The bar carried 1.44 times the 0.5 mm prediction and 1.7 times the beam formula. The two are different events:
the prediction is the load at which the outer fibre reaches the tensile strength, the measurement is the highest load
the bar took. A ductile bar goes on taking load as it yields inwards, and yielding right through a rectangular section
accounts for 1.5 of the 1.7; the rest is not explained here. First failure in bending is therefore low for solid PETG. The grid works the other way: stress is
read at cell centres, so with four cells through the thickness the answer is 41% above the formula, with eight 18%,
with twelve 12%.

**Stiffness.** His two tests disagree with each other: on the same five filaments the 64 mm test gives a modulus 1.29 times
the hand-loaded one. The datasheet's 1790 MPa lies between them, 14% under one and 17% over the other. Sag stays on
the datasheet modulus.

**Shear pin, by hand.** A 5 mm pin in double shear, 39.27 mm2. No case is run: the load goes in at sharp edges, where a
voxel model gives a peak set by the grid. The layer-plane shear strength in the card (22.6 MPa) gives 886 N for the upright
pin against 899 N measured (670 to 999, n = 22). Only the level is a test here, since the upright / flat ratio is
his; it rests on taking in-layer shear strength as tensile / sqrt(3), which gives 1088 N for the flat pin against
1163 N (1103 to 1259, n = 37). The in-layer check uses that shear strength since issue 125 (next section).

## Shear within a layer (26 December 2026)

The in-layer check used to hold only the largest tension against the tensile strength. In pure shear the two are equal, so shear passed up to 48 MPa in
PETG, where MyTechFun's flat pin broke at 29.6 MPa (issue 125). It now also holds the shear on the plane with no direct stress across it,
`sqrt(-s1 s2)` of the in-layer principal stresses, against `Sp`. A solid cube in pure in-layer shear fails at 27.7 MPa.

Three rules were run on every shipped example, unsliced, 34 results:

| Rule | Results that moved by 1% or more | Largest fall | What decided it |
|---|---|---|---|
| Tension, and shear on the plane with no direct stress | 4 | 7% | kept: adds shear and nothing else |
| Tension, and the largest shear | 9 | 17% | also fails plastic that is only squeezed, at a limit nobody has measured here |
| Von Mises on the in-layer stresses | 18 | 29% | the same, and it raises some loads by up to 13% |

The four are the L-bracket on its side (224.6 to 209.5 N), the strut bracket without its strut (183.6 to 171.9 N) and
with it (253.1 to 250.0 N), and the bungee hook flat (484.8 to 476.3 N). Sliced, the L-bracket goes from 214 to 202 N and the bungee hook from 484 to
463 N; the other sliced figures in the examples README were rerun and did not change. Results dated before this section use the old rule.

## Guard rails (20 December 2026)

Three faults found while adding the checks that stop a run instead of writing a wrong number. All three have tests.

1. **Voxeliser.** A ray that passed through the corner-to-corner edge of a square face missed one crossing, so a
   diagonal line of cells went missing: a plain 20 x 10 x 10 mm box on a 2 mm grid came out as 220 cells, not 250.
   It needed a square face across x and cell centres on its diagonal. Smooth parts never met it; the example meshes
   rebuilt from a sampled grid are made of such faces and did. The stray gaps inside those parts were being printed
   round as extra walls. Four examples changed: the wall hook (333, 321, 182 N to 361, 324, 202 N, and 0.2 to 0.3 g
   lighter), the tyre lever (75, 54, 36 N to 76, 57, 38 N), the spool holder (up 0.3 to 0.4%) and the cable clip
   (6 cells, no change in the result).
2. **Small grids in the Rust core.** On a grid too small to coarsen, the one dense solve ignored the held dofs.
   Stresses and reactions were right, but every displacement carried a large rigid shift (a 10 x 5 x 5 cell block
   reported 10,510 mm where the Python solver gives 0.0007 mm). It now agrees with the Python solver to six digits.
   No example is that small, so none changed.
3. **Push-only support as the only hold along its axis.** The pass loop started with nothing in contact, so the first
   solve had nothing holding the part and returned NaN, which went out as a first failure of 1e14 N. It now starts in
   contact everywhere. The shower-hook case that showed it gives 775 N on its side, against 763 N for the same hook
   resting on a glass block by contact.

A finer grid does not always give a lower number. Bungee hook, sliced, PETG, first failure in N (issue #42):

| h, mm | build x | build y | build z |
|---|---|---|---|
| 1.0 | 392.5 | 320.2 | 514.3 |
| 0.75 | 368.3 | 304.8 | 488.3 |
| 0.5 | 390.0 | 309.6 | 506.0 |

Every example was run before and after this change; apart from the four above the numbers are identical.

## Noise between two designs on one grid (20 December 2026)

`--grid-spread` compares two grid sizes. Two designs compared at one grid size share most of that error, so its
figures hid real changes (issues #19 and #27). `--grid-shift` reruns the case at the same grid size with the grid
moved a quarter of a cell. Relative change in each number:

| Part, grid | mass | first failure | smooth score | sag |
|---|---|---|---|---|
| L-bracket, 1 mm, three orientations | 0.1% | 0.5 to 2.0% | 0.7 to 1.0% | 1.5 to 1.9% |
| Handle, 1 mm, as sliced | 2.4% | 2.7% | 0.3% | 10.8% |
| Carabiner body, 0.75 mm | 6.4% | 0.1% | 8.1% | 4.0% |
| Carabiner body, 0.75 against 0.94 mm (`--grid-spread`) | 15.6% | 13.2% | 16.5% | 12.1% |

The L-bracket's faces sit on grid lines, so moving the grid a quarter of a cell changes almost nothing: for a part
like that the figure understates the noise. Three parts are not enough to set a default from, so `compare` uses the
shift figure only when a results file has it, and otherwise kept the old defaults at the time. Today it reports unmeasured grid differences as unjudged.

Sensitivity blocks: on a plate with an arm, moving the arm 3 mm so its root straddles a block edge used to change the
headline region. With whole blocks per axis and a second cut half a block over, the add region stays on the arm root
(x 0 to 24, z 24 or 36 to 48). Its share of the strain energy still moves with the cut (90% against 47%).

## Supports and loads (20 December 2026)

**Several push-only planes** (`validation/multi_push_check.py`, issue #35). A 20 x 10 x 10 mm block in a slot, a floor
and a wall at each end all able to push only, loaded on one end of its top face with 100 N down and 30 N towards the
far wall. CalculiX does each linear solve on the same mesh; the loop that decides which nodes bear is layerwise's.

| | layerwise | CalculiX |
|---|---|---|
| Floor force, N | 100.000 | 100.000 |
| Near wall force, N | 12.535 | 12.539 |
| Far wall force, N | -42.535 | -42.539 |
| Largest displacement, mm | 0.019820 | 0.019820 |
| Nodes bearing, of 473 | 328 | 325 |

The three nodes that differ sit at the edge of the floor patch and carry almost nothing. This checks the solves and
the per-plane directions. It does not check the bearing loop against a different contact method.

**Loads on the top face only** (issue #29). `wall_hook` and `cantilever_arm` used to take every surface in a slab
through the part. They now take the faces that look against the load, outermost first. The wall hook example moved
from 361, 324, 202 N to 358, 333, 205 N. The spool holder moved more, from 850, 788, 483 N to 997, 950, 574 N, with
23% less sag: its load had been landing on the underside and end of the arm as well as the top.

**The peak inside the skipped zone** (issue #43, reporting only). On the shower hook held directly, the result now
carries `excluded_peak`: 1.41 times the reported limit, in-layer, at the slot corner beside the glass top edge, with a
warning. That is the corner the glass-block contact run named as the weak place. The size of the skipped zone has
not been changed.

**Two hook load cases** (issue #39), tried on the owner's own hooks, estimate mode, PETG:

| | named load case | reference |
|---|---|---|
| Bungee hook, flat, 0.75 mm grid, `j_hook` | 484 N | 486 N, the hand-written case |
| Shower hook, on its side, 0.8 mm grid, `over_edge_hook`, straight down | 708 N | 629 N, resting on a glass block by contact |
| The same with `"tug": 45` | 387 N | 283 N, the same contact run |

The contact figures are with the glass block marked as a fixture, so only the hook is checked. An earlier pair, 763 and
356 N, had the block's cells in the check and read too high. So the named load case reads 12% and 37% above the
contact run. It agrees on which case governs and on where the hook is working hardest (the slot corner, 14.8, 52.2
against 14.8, 50.0), but part of that corner still falls in the zone skipped beside the bearing nodes: the tug run's
`excluded_peak` is 1.9 times its reported limit, and 387 / 1.9 is the contact run's worst element (199 N). Until the
skipped zone is settled (issue #43), read `over_edge_hook` as a ranking tool and use the contact run for the number.

For the tug, the first try gave 559 N with the hot spot in the wrong place: all the plastic beside the slot faces was
being skipped, though most of each face had lifted off. With `"exclude_bearing_only": true`, which this load case
turns on, the skipped zone round a push-only support covers only the nodes that end up bearing, and the hot spot is
at the slot corner (14.8, 50.0), where the contact run put it.

**The skipped zone, settled (issue #43, 2026-12-21).** That rule is now the default everywhere, and tighter: beside
a push-only support only the one layer of cells touching bearing nodes is skipped; fixed patches and loads keep
2.5 mm. The old default skipped 2.5 mm beside the whole push-only face, which on a bracket is the whole back face
(35% of the L-bracket's shell, 21% of the shelf bracket's), including the stretch above the screw that has lifted off
the wall and is the stretched side of the bend. Checked against a steel screw modelled as its own part and bearing
by contact, where nothing needs skipping:

| Part | old default | now | steel screw by contact |
|---|---|---|---|
| L-bracket, x / y / z up, 1 mm grid | 110 / 255 / 180 N | 112 / 225 / 101 N | 112 / 239 / 106 N |
| Shelf bracket, 1.5 mm grid | 945 N | 477 N | 432 N |
| Shower hook on its side, down / tug, 0.8 mm grid | 708 / 387 N | 640 / 228 N | 629 / 283 N (glass block by contact) |

The old rule also ranked the L-bracket's orientations wrongly (z far above x; they are about equal). The steel screw
has no preload and no friction, so it is the loosest a screw can be, and the rigid patch the tightest: only breaking
parts settles the absolute level. The hook's sliding stop (`along the edge`, held along one axis only) now carries
`"exclude": false`; before, its 2.5 mm zone hid the slot corner, which is why the hook read high. `"exclude_bearing_only":
false` brings the old rule back. Figures elsewhere in this file from before this date are on the old rule. Evidence and
pictures are on the issue. The table below is the first look at it, with 2.5 mm still skipped beside the bearing nodes:

| Example | old default | bearing-only at 2.5 mm |
|---|---|---|
| L-bracket, x / y / z up | 110 / 255 / 180 N | 112 / 224 / 101 N |
| Shelf bracket | 945 N | 475 N |
| Strut bracket, with / without strut | 438 / 198 N | 252 / 184 N |
| Handle, x / y / z up | 1288 / 748 / 1051 N | 1299 / 754 / 1056 N |

CalculiX on quadratic tetrahedra gave 225 to 249 N for the L-bracket with y up, but that check uses the same rigid
patch and the same skip, so it tests the mesh and not the support model.

**Overlapping bodies** (issue #53). The spool holder's STL is two closed bodies, plate and arm, that overlap at the
arm's root. Counting crossings along a ray read the overlap as outside, so the root of the arm was hollow: grid volume
171.8 cm3 against 192.5 cm3 for the union of the two bodies. Each body is now filled on its own and the results
joined (190.7 cm3). The example moved from 997, 950, 574 N to 1559, 1580, 812 N. No other example has overlapping
bodies.

## Supports, print time and sliced assemblies (20 December 2026)

**The grid's supports flag against the slicer.** Nine examples, each sliced in three orientations by Bambu Studio 2.9
with supports left to its own overhang check. "Slicer says yes" is supports weighing 5% of the part or more; "grid
says yes" is 5 mm2 of unsupported overhang or more on the voxel grid. The two agreed in all 27. Some of the rows:

| Part, orientation | Supports the slicer added | Grid overhang | Both say |
|---|---|---|---|
| L-bracket, on its side | 0.42 g (2%) | 0 mm2 | no |
| L-bracket, either other way | 18.5 to 19.1 g (120%) | 1558 mm2 | yes |
| Tyre lever, flat | 0.01 g | 2 mm2 | no |
| Cable clip, as printed | 0.00 g | 1 mm2 | no |
| Cable clip, either other way | 0.10 and 0.27 g (36%, 96%) | 9 and 30 mm2 | yes |
| Shelf bracket, as sliced | 4.6 g (8%) | 529 mm2 | yes |
| Riser, as sliced | 4.9 g (11%) | 2090 mm2 | yes |

So the flag that looked too eager on the riser and the shelf bracket was right by the slicer's lights: Bambu Studio's
default rule wants supports there too. A designer who prints those without supports is accepting a rougher underside.

**A part the slicer turned.** Left to arrange the plate, Bambu Studio turns some parts about z (the carabiner by 90
degrees, the strut bracket's diagonal strut by 45), and the G-code no longer lined up with the mesh. The carabiner
case failed outright when sliced; the strut came back with its walls in the wrong cells. The part is now put on the
middle of the bed and the slicer told not to arrange or orient it. The L-bracket and both hooks tested earlier were
not turned, and their sliced figures are unchanged.

**An assembly, sliced** (issue #44). The strut bracket, each part sliced on its own and read back onto the common grid:

| | estimate | sliced |
|---|---|---|
| Bracket / strut mass, g | 19.5 / 3.65 | 17.88 / 3.32, each equal to its G-code header less supports |
| First failure, N | 438 | 436 |
| Sag at 100 N, mm | 3.70 | 3.72 |
| Shell cells agreeing with the estimate | | 99% bracket, 91% strut |

**Several load cases in one run** (issue #22). The shower hook with `over_edge_hook` straight down and at a 45 degree
tug, 100 N each: 708 N and 387 N, the tug governs, and the envelope asks for plastic at the leg (busiest straight
down) and at the slot corner (busiest in the tug). On a test part, the arm beyond a mid-arm load is offered for
removal when that case runs alone and is not once a tip load is run with it.

**The contact run that used to stall** (issue #36). The shower hook on its glass block, 48,235 elements: the tug case
now settles in 18 passes and 67 s, and straight down in 47 s. The same case was stopped by hand after 12 minutes
before the pass loop was changed to stop going round in circles (#56); which change cured it was not isolated.

## Cells across a section (26 December 2026)

What six cells across the thinnest section buys (issue 121, `cells_check.py`). An 80 x 8 x 4 mm cantilever, solid and
isotropic, loaded at the tip, sag against beam theory with shear (2.004 mm). In the last two columns the 4 mm is n + 0.4
or n + 0.6 cells, so the grid rounds it down to n or up to n + 1, and the 8 mm width rounds too.

| Cells across, n | Whole number of cells | n + 0.4 | n + 0.6 |
|---|---|---|---|
| 1 | -35% | +65% | -52% |
| 2 | -13% | +45% | -37% |
| 3 | -7% | +32% | -28% |
| 4 | -4% | +25% | -23% |
| 6 | -2% | +17% | -16% |
| 8 | -2% | +13% | -13% |

The elements are close by four cells. Rounding the thickness to the grid is the larger error and falls only as
one over the cell count, so `suggested_h` divides the section exactly. That helps a section lying along an axis with a
face on the grid. It cannot help a slanted or curved one, or one whose faces start between grid lines, such as the tyre
lever's 6.5 mm stem (solid, z up, 50 N, four grid positions):

| h, mm | Cells across | Sag, mean, mm | Lowest and highest, mm |
|---|---|---|---|
| 3.25 | 2.0 | 23.8 | 15.1, 31.4 |
| 2.17 | 3.0 | 20.1 | 13.2, 24.0 |
| 1.63 | 4.0 | 20.0 | 14.3, 23.0 |
| 1.08 | 6.0 | 20.6 | 17.1, 25.1 |
| 0.75 | 8.7 | 20.2 | 16.2, 22.4 |
| 0.54 | 12.0 | 20.0 | 19.5, 20.9 |

The mean settles by three cells. One run does not: at six cells it can still be 20% out, which `--grid-shift` shows.

## How far a linear solve can be trusted to bend (26 December 2026)

`large_deflection_check.py`, issue #122. The exact curve of a thin elastic
line against the linear answer, for a straight arm and for a bracket with a leg 0.5, 1 and 1.5 times its arm. It needs no
CalculiX. The straight arm agrees with the elliptic integrals to five decimals. At 20 degrees of rotation the true sag is
0.95 to 1.11 of the linear one and the true failure load 0.87 to 1.03 of it, which is where `large_deflection` is set. The
table is in [how it works](../docs/how-it-works.md#when-a-result-can-be-scaled).

## Sparse infill read cell by cell (2 January 2027, version 0.2.0)

Issues 136, 137 and 138. A sliced part's sparse infill used to be one average for the whole part. Now each cell takes the density
the G-code has round it, and a modifier zone keeps its own up to its edge. Sliced figures in the sections above are from
version 0.1.0. All of these are PETG, Bambu Studio 2.9.2.

**Zones.** A 120 x 30 x 24 mm bar, 2 walls, 15% cubic infill, fixed at one end and loaded across the other, 1.5 mm grid. The
zone is the 35 mm next to the fixed end. Infill stiffness is a share of solid plastic, at the middle of the bar.

| Zone | Stiffness in the zone, 0.1.0 / 0.2.0 | Outside it, 0.1.0 / 0.2.0 | First failure, N, 0.1.0 / 0.2.0 |
|---|---|---|---|
| None | 0.11 / 0.11 | 0.11 / 0.11 | 357 / 362 |
| 40% infill | 0.19 / 0.47 | 0.19 / 0.11 | 444 / 542 |
| Solid | 0.45 / 1.00 | 0.45 / 0.11 | 705 / 549 |

The solid zone used to spread its plastic along the whole bar, which hid the place that fails now, just outside the zone.

**Adaptive cubic.** Bambu Studio lays it out from the average density of every zone that uses it. In a 15% slab, a zone set to 100%
printed 9% full. layerwise now slices such a zone in zig-zag, and it prints 99% full with the rest of the slab at 11%.

**The same infill everywhere** hardly moves: first failure of the bar at 10, 15 and 30% cubic goes from 307, 357 and 555 N to 311, 362 and
566 N.

**Grid size.** The L-bracket on its side, as in "Slicing in the tool" above. Sag moves 4% across the three grids, where it moved 15% just before
this change:

| Grid | Mass, sag, first failure |
|---|---|
| 1.5 mm | 17.18 g, 8.52 mm, 225 N |
| 1.0 mm | 17.18 g, 8.62 mm, 212 N |
| 0.75 mm | 17.18 g, 8.82 mm, 193 N |

**CalculiX.** `bead_check.py` now takes the local infill too: 136 classes (y up) and 152 (z up) on the L-bracket. Deflection agrees to six
figures (8.76318 and 10.65494 mm in both codes) and every element's stress to 1e-7 of the peak.

**The examples.** Of 40 sliced results, 30 moved by 2% or less. The most was 6%, on the strut bracket without its strut; the L-bracket went up 4 to 5%.

## Every layer of a sliced assembly (2 January 2027, version 0.2.1)

Issue 139. In an assembly, each part's G-code is interpolated onto the common grid. A cell whose centre lay just past the last G-code
cell read as empty, so a part could lose a whole layer of wall or skin, depending on where the grid fell. Single parts don't go through this step.

Two blocks, 3 walls and 6 skin layers, one moved sideways in small steps. This is the larger block's wall plastic that reached the
grid, as a share of what is in its G-code:

| Grid | 0.2.0 | 0.2.1 |
|---|---|---|
| 2 mm, five positions | 73 to 99% | 99% |
| 1.786 mm, five positions | 56 to 57% | 99% |

The screw plate and the strut bracket give the same figures in both versions.
