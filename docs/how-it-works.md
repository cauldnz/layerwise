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
That's an assumption, and it can't tell two patterns of the same density apart. In sliced cells the solver blends shell and infill stiffness by wall and skin
fraction, rounded to discrete steps. The strength check includes cells with at least 25% shell
after rounding and cells at full stiffness. It doesn't check individual sparse infill strands.

Each cube's stiffness and strength also depend on which way the layers run through it. Strength gets checked twice,
along the layers against maximum principal tension and between them with a quadratic interaction of through-layer
tension and shear on the layer plane. Layers pressed together are not checked. The interaction rule is an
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
and don't scale reactions or trust the scaled failure load. The warning only knows about gaps. The model also
doesn't follow large rotations, a hook slipping off a bar or a shelf creeping over time, so a large
deflection at the scaled load is a reason to doubt it too.

## How it's checked

The [validation record](../validation/) compares the L-bracket with CalculiX on the same voxels
and on an independent tetrahedral mesh. On its side, sag came out at 8.0 to 9.1 mm on the voxel grids and
8.5 to 8.7 mm on the tetrahedral meshes.

That checks the solver. The material figures and the failure rule have not been checked against a part
breaking; a test rig is on the way. The numbers rank designs and orientations. The absolute values are rough.
