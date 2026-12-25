# How it works

## FEA, from scratch

For the L-bracket we need to know how much the shelf moves and what happens around the screw hole.
We divide the bracket into small elements. Each one is a little block that stretches and shears in a known way when its corners move, and neighbouring blocks share
corners, so they have to move together. You hold the corners where the screws are, push on the ones where the load
goes, and write down that at every corner the forces from all the blocks touching it have to balance. That's tens of
thousands of equations for a typical part, and solving them tells you how far every corner moved.

From how much each block got stretched you get its strain, and from the strain and the material's stiffness its
stress, the force per square millimetre (MPa) inside the plastic. The result depends on where you put the loads
and how much movement you allow at the fixings. In the [shelf bracket example](../validation/),
changing which elements we checked near the wall roughly halved the predicted failure load.

## What's different about a print

A solid model with the same properties in every direction misses the hollow centre of the print
and the weaker bond between layers. You can model both in a general-purpose FEA package.
Here the print settings or G-code supply the wall and skin distribution, and the material axes
follow the build orientation. For the supplied PETG data, tensile strength across layers is
roughly half the in-layer value.

layerwise fills the mesh with little cubes on a grid, usually 0.5 to 1.5 mm across. Cubes are crude at curved
surfaces, which come out stepped, but they line up with the way a slicer thinks, in layers and lines, so each cube can
be told what's in it. With the Rust core and a slicer installed, layerwise reads the G-code
and estimates the fraction of each cell occupied by walls and skins. Otherwise it estimates the
shell from the wall count, line width and solid layers.

These are linear eight-node hexahedra (Hex8), not shell or beam elements. Fully integrated Hex8 elements can be
too stiff in bending when a thin wall has only one or two cells through it. Centre stress, stepped surfaces and a
sharply changing load or contact patch make grid size and origin matter. A comparison of close designs needs at
least one `--grid-shift` or `--grid-spread` run on the baseline, and a thin member should have several cells
through its loaded section.

Sparse infill contributes stiffness without modelling each strand. For infill fraction `f`, the
default stiffness relative to solid material is `min(1, 0.5*f + 1.6*f*f)`, about 11% at 15% infill.
This is a modelling assumption. It can't distinguish the stiffness of two patterns at the same
effective density. In sliced cells the solver blends shell and infill stiffness by wall and skin
fraction, rounded to discrete steps. The strength check includes cells with at least 25% shell
after rounding and cells at full stiffness. It doesn't check individual sparse infill strands.

Each cube's stiffness and strength also depend on which way the layers run through it. Strength gets checked twice,
along the layers against maximum principal tension and between them with a quadratic interaction of through-layer
tension and resultant through-layer shear. Between-layer compression is not checked. The interaction is an
engineering assumption, not a failure envelope measured from mixed-mode print tests. Whichever goes first is what
the result reports as `in-layer` or `between layers`. If the layers separate, try rotating the part.

A sharp corner can make the peak stress depend heavily on cell size. For each failure mode we
take the 99.8th percentile of its positive indices in the checked cells. The larger of the two
sets the reported load. Some cells can already exceed their limit at that load.
`first_failure_N` is therefore a tail-screened estimate, not the load at the literal first failed cell.
[Reading the results](results.md) explains how to check for a local weakness.

## When can you scale a result?

For small displacements under proportional loading with unchanged, zero-gap constraints, doubling
the force doubles the stress. You can run the bracket at 100 N and scale the result.
A wall can push on the bracket but can't pull it back. The solver iterates to find which nodes
bear against it and which lift away.

If a clip closes a gap, the part can stiffen suddenly. Even after contact, the deflection includes
the travel needed to close the gap. Solve at each working load. Don't scale reactions or treat
the extrapolated failure load as reliable when `scaling_warning` appears. The model doesn't
follow large rotations, a hook slipping off a bar or a shelf creeping under load over time. A large scaled
deflection is another reason not to treat an extrapolated load as a failure prediction; `scaling_warning`
currently only identifies initial contact gaps.

## How it's checked

The [validation record](../validation/) compares the L-bracket with CalculiX on the same voxels
and on an independent tetrahedral mesh. In the historical y-up check, predicted sag varied from
8.0 to 9.1 mm on the voxel grids and 8.5 to 8.7 mm on the tetrahedral meshes.

None of that checks the material figures or the failure rule against a part actually breaking. Until there's a test
rig doing that, use the numbers to rank designs and orientations, and treat the absolute values as rough.
