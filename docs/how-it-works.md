# How it works

## FEA, from scratch

Take the L-bracket. The questions are how far the shelf moves and what happens around the screw hole.
The bracket is divided into small elements. Each is a little block that stretches and shears in a known way
when its corners move, and neighbouring blocks share corners, so they have to move together. The corners at
the screws are held, the ones under the load are pushed, and at every corner the forces from all the blocks
touching it have to balance. That's tens of thousands of equations for a typical part, and solving them gives
how far every corner moved.

How much each block stretched is its strain. Strain times the material's stiffness is its stress, the force
per square millimetre (MPa) inside the plastic. The answer depends on where the loads go and how the fixings
are held. In the [shelf bracket example](../validation/), changing which elements were checked near the wall
roughly halved the predicted failure load.

## What's different about a print

A solid model with the same properties in every direction misses the hollow centre of the print
and the weaker bond between layers. A general-purpose FEA package can model both, with some work.
Here the print settings or G-code supply the wall and skin distribution, and the material axes
follow the build orientation. For the supplied PETG data, tensile strength across layers is
roughly half the in-layer value.

layerwise fills the mesh with little cubes on a grid, usually 0.5 to 1.5 mm across. Cubes are crude at curved
surfaces, which come out stepped, but they line up with the way a slicer thinks, in layers and lines, so each cube can
be told what's in it. With the Rust core and a slicer installed, layerwise reads the G-code
and estimates the fraction of each cell occupied by walls and skins. Otherwise it estimates the
shell from the wall count, line width and solid layers.

The cubes are linear eight-node elements (Hex8), not shells or beams. A thin wall with only one or two of
them through it comes out too stiff in bending, so a loaded section wants several cells across it. Stress is
read at each cube's centre and curved surfaces are stepped, so where the grid falls matters too. Run the
first version of a design with `--grid-shift` to see by how much.

Sparse infill contributes stiffness without modelling each strand. For infill fraction `f`, the
default stiffness relative to solid material is `min(1, 0.5*f + 1.6*f*f)`, about 11% at 15% infill.
That's an assumption, and it can't tell two patterns of the same density apart.

On a sliced run `f` is read from the G-code round each cell, averaged over about 10 mm or one pitch of the pattern if that
is wider. So adaptive cubic is softer in the middle of a part than near its skin, and a modifier zone with denser infill
stiffens only its own cells. Infill the slicer fills solid counts as solid plastic, for stiffness and for strength. Without
a slicer, `f` is the figure in the case. In sliced cells the solver blends shell and infill stiffness by wall and skin
fraction, rounded to discrete steps. The strength check includes cells with at least 25% shell
after rounding and cells at full stiffness. It doesn't check individual sparse infill strands.

Each cube's stiffness and strength also depend on which way the layers run through it. Strength gets checked twice,
along the layers and between them. Along them, the largest tension is held against the tensile strength, and the shear against
the shear strength, taken as the tensile strength over the square root of three. Between them, it is a quadratic interaction
of through-layer tension and shear on the layer plane. Plastic that is only squeezed is not checked, either way. The interaction rule is an
assumption: nobody has measured it on prints pulled and sheared at once. Whichever goes first is what
the result reports as `in-layer` or `between layers`. If the layers separate, try rotating the part.

At a sharp corner the single worst cell depends on the cell size more than on the part. So the reported
load doesn't come from the worst cell. For each failure mode it comes from the 99.8th percentile of the
checked cells, and the larger of the two sets `first_failure_N`. A few cells are already past their limit at
that load. [Reading the results](results.md) explains how to check for a small weak place.

## When a result can be scaled

While the part moves little and nothing changes about how it is held, doubling the force doubles the
stress. So the bracket is run at 100 N and the failure load scaled from that. A wall can push on the bracket
but can't pull it back, and the solver works out which nodes bear on it and which lift away.

A gap that closes breaks the rule. A clip stiffens suddenly when its jaws meet, and its deflection includes
the travel that closed the gap. The run flags this with `scaling_warning`: solve at each working load then,
and don't scale reactions or trust the scaled failure load.

Bending a long way breaks it too. The solver keeps the lever arm and the angle of the load as drawn, and in a part that
turns as it bends both change. So the run measures how far the part turns and sets `large_deflection` past 20 degrees,
at the applied load or at the failure load. Rotation is used instead of sag because sag misses a hook that swings
sideways: by its failure load the bungee hook, printed with z up, has moved 2% of its length along the pull and turned 12 degrees.

The limit comes from the exact curve of a thin bent line, worked out by
[large_deflection_check.py](../validation/large_deflection_check.py). The table is the true answer over the linear one.
The leg is the upright of a bracket, clamped at its foot, with the loaded arm at its top.

| The arm's end turns | Straight arm: sag, failure load | Leg as long as the arm | Leg 1.5 times the arm |
|---:|---:|---:|---:|
| 5 degrees | 1.00, 1.00 | 1.02, 0.98 | 1.04, 0.96 |
| 10 degrees | 0.99, 1.01 | 1.03, 0.96 | 1.07, 0.92 |
| 20 degrees | 0.95, 1.03 | 1.03, 0.93 | 1.11, 0.87 |
| 30 degrees | 0.90, 1.07 | 1.00, 0.93 | 1.11, 0.84 |
| 40 degrees | 0.84, 1.13 | 0.95, 0.94 | 1.09, 0.82 |

At 20 degrees the failure load is out by up to 13%, about what moving the grid does to a hook (11 to 17%). A bracket
with a leg as long as its arm fails sooner than the linear answer, because the load swings away from the wall as the
leg leans.

The model doesn't follow a hook slipping off a bar or a shelf creeping over time.

## How it's checked

The [validation record](../validation/) compares the L-bracket with CalculiX on the same voxels
and on an independent tetrahedral mesh. On its side, sag came out at 8.0 to 9.1 mm on the voxel grids and
8.5 to 8.7 mm on the tetrahedral meshes.

That checks the solver. The material figures and the failure rule have not been checked against a part
breaking; a test rig is on the way. The numbers rank designs and orientations. The absolute values are rough.
