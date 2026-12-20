# Checked against CalculiX

[CalculiX](http://www.calculix.de) is an established open-source structural FEA code. `ccx.py` writes our models out as
CalculiX input, runs it and reads the answers back. `l_bracket_check.py` runs the example L-bracket (printed on its
side, 100 N on the shelf hole, one wall screw, push-only wall) three ways.

```
apt install calculix-ccx && pip install gmsh
python validation/l_bracket_check.py y
```

| Solver and mesh | Elements | Sag at the load, mm | First failure, N |
|---|---|---|---|
| layerwise, 1.5 mm voxels | 5,984 | 8.599 | 264 |
| CalculiX, same 1.5 mm voxels | 5,984 | 8.599 | 264 |
| layerwise, 1.0 mm voxels | 20,136 | 8.049 | 255 |
| CalculiX, same 1.0 mm voxels | 20,136 | 8.049 | 255 |
| layerwise, 0.75 mm voxels | 47,808 | 9.139 | 217 |
| CalculiX, 2.0 mm quadratic tetrahedra | 18,079 | 8.528 | 249 |
| CalculiX, 1.5 mm quadratic tetrahedra | 33,528 | 8.671 | 225 |

**Same mesh.** Given our voxels element for element, CalculiX returns our displacements and stresses to seven digits
in all three build orientations, walls and infill included. With its own surface contact for the wall it lands on the
same contact patch: sag within 0.001%, wall force 120.8 N against our 120.7 N.

**Independent mesh.** Tetrahedra that follow the real outline, with walls, skins and infill assigned from a 0.25 mm
map, give 8.5 to 8.7 mm of sag and 225 to 249 N. Our voxels give 8.0 to 9.1 mm and 217 to 264 N. Both families move
with element size by about the same amount, so the spread is the price of meshing a sharp inside corner, not of
voxels.

**Buckling.** On the same mesh our lowest buckling factor matches CalculiX's `*BUCKLE` to four digits (a column, and
the L-bracket with walls and infill: 17.527 against 17.530).

**The Rust core** (`core/`) matches the Python solver to ten digits on the cases above, with the same contact patch.

Two things this check found and fixed: the buckling routine could return a higher mode when its starting guess was
too high, and it read stress at element centres only, which put the L-bracket 5% high. And one thing about CalculiX:
its surface contact left the tetrahedral bracket stuck to the wall (5 mm of sag), so the tetrahedral runs use the
node-by-node push-only loop in `ccx.push_only`, with CalculiX doing each linear solve.

**Two parts in contact** (`two_part_check.py`): a beam lying loose across two pillars, pushed down at mid-span, so it
bears on the pillars' inner edges and lifts at its ends. CalculiX uses its surface contact on the same mesh.

| Grid | Sag, mm (ours / CalculiX) | Lift-off at the end, mm | Peak stress, MPa | Seconds |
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

| Build axis | Classes | Deflection, mm (ours / CalculiX) | Peak stress, MPa | Largest stress difference | Peak in-layer / between-layer index |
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
five digits (13,820.7 against 13,820.64 mm3). At 0.5 mm, 99.5% of the cells it calls wall or skin are ones our estimate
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
20,136 at 1 mm). The Orca and PrusaSlicer routes have not been run.

Not yet checked against CalculiX: a gap closing within one part (tested only against the gap size), and the sideways
tie that stops loose parts drifting.

None of this says the model matches a real print. It says the sums are done correctly. Broken parts come next.
