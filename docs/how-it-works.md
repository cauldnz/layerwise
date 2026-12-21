# How it works

## FEA, from scratch

A beam has a textbook formula. A bracket with a fillet, two screw holes and a hollow leg doesn't, and that's what
finite element analysis is for. You cut the part into lots of small pieces simple enough to handle on their own. Each
one is a little block that stretches and shears in a known way when its corners move, and neighbouring blocks share
corners, so they have to move together. You hold the corners where the screws are, push on the ones where the load
goes, and write down that at every corner the forces from all the blocks touching it have to balance. That's tens of
thousands of equations for a typical part, and solving them tells you how far every corner moved.

From how much each block got stretched you get its strain, and from the strain and the material's stiffness its
stress, the force per square millimetre (MPa) inside the plastic. Compare that with what the plastic can stand and you
know where it gives out first, and at what load. The maths is old and well understood. Most of the skill is in the
inputs: the shape of the blocks, how the part is really held, and the material figures.

## What's different about a print

General-purpose FEA tools treat a part as one solid lump of the same material all the way through. A print isn't
that. It's two to six walls round the outside, a few solid layers top and bottom, and inside mostly air with a thin
lattice of infill. And it's built up in layers, which stick to each other far less well than the plastic holds
together along a line. For PETG the bond between layers keeps about half the plastic's tensile strength. A lot of
printed parts that should be strong snap cleanly along a layer line, and an ordinary FEA run won't see it coming.

layerwise fills the mesh with little cubes on a grid, usually 0.5 to 1.5 mm across. Cubes are crude at curved
surfaces, which come out stepped, but they line up with the way a slicer thinks, in layers and lines, so each cube can
be told what's in it. When a slicer is installed, layerwise slices the part and reads the G-code back. A cube that is
all wall gets full stiffness, one in the infill gets a small fraction of it, and the ones in between get a mix. With
no slicer it estimates the walls and infill from your settings.

Each cube's stiffness and strength also depend on which way the layers run through it. Strength gets checked twice,
along the layers against the plastic's own strength and between them against the layer bond in pull and in shear, and
whichever goes first is what the result reports as `in-layer` or `between layers`. That one word is often the most
useful thing in the output, because "between layers" usually means try printing it another way up.

The headline failure load isn't the single worst cube. On a grid of cubes, the stress at a sharp inside corner keeps
climbing as the cubes get smaller and never settles on a real number, so the headline is the load at which the worst
0.2% of the checked plastic reaches its limit. A separate figure, `weakest_spot_N`, catches the case where one small
place is the real problem.

## Why one run at 100 N is enough

The model is linear: double the load and every stress doubles. So you run it once at a convenient load, see how close
the worst plastic is to its limit, and scale. That's also its main limit. It can't follow a part through a big bend,
see it slip off a hook, or watch plastic creep under a shelf of books over a year.

Some supports aren't linear, though. A wall behind a bracket can push but not pull, so where the bracket tries to lift
away, the wall has to let go. layerwise handles that by solving, freeing the bits of wall that are pulling, and solving
again until nothing changes. Parts pressing on each other work the same way. It's why a case with a wall or contact
takes several times longer than one without.

## How it's checked

The validation scripts write layerwise's models out for [CalculiX](http://www.calculix.de), an established open-source
FEA code, and CalculiX gives the same displacements and stresses to seven digits. On CalculiX's own finer mesh of curved
elements the answers differ by about what you'd expect between two different meshes of the same part. Buckling is
checked against Euler's formula for a column, and the mass against the designers' own slicers. The record is in
[validation/](../validation/).

None of that checks the material figures or the failure rule against a part actually breaking. Until there's a test
rig doing that, use the numbers to rank designs and orientations, and treat the absolute values as rough.
