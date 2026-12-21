# How it works

## FEA in one page

Finite element analysis (FEA, or FEM for the method) is how engineers work out what a solid thing does under load
when it's too awkward a shape for a formula. A beam has a textbook equation. A bracket with a fillet, two screw holes
and a hollow leg doesn't.

So you cut the part into lots of small simple pieces, the elements, that you do know how to handle. Each element is a
little block that stretches and shears in a predictable way when its corners move. Neighbouring elements share
corners, so they have to move together. Hold some corners still where the screws are, push on others where the load
goes, and you get one big set of equations: for every corner, the forces from all the elements touching it have to
balance. Solve that and you know how far every corner moved. From how much each element got stretched you get its
strain, and from the strain and the material's stiffness its stress, which is force per area, in MPa.

The last step is comparing that stress with how much the plastic can take. Where the stress reaches the strength, the
part starts to fail.

That's all FEA is. The hard parts are getting the elements, the supports and the material right, and knowing how far
to believe the answer.

## What layerwise does differently

Most FEA tools assume the part is one solid, uniform material. A print isn't. It's walls, a skin top and bottom, and
mostly empty infill, built up in layers, and the joints between the layers are much weaker than the plastic along them.
Plenty of printed parts that look strong snap along a layer line at a fraction of the load the plastic itself could
take. So layerwise does four things a general tool doesn't:

- **The elements are cubes on a grid.** The mesh is filled with cubes of size `h` (usually 0.5 to 1.5 mm), which
  makes every part easy to mesh and makes the print easy to map onto it, because the slicer works in layers and lines
  too. The cost is that curved surfaces become steps, and the answer moves a little with where the grid falls.
- **Each cube knows what plastic it holds.** From the slicer's G-code (or an estimate) each cube is wall, skin,
  infill, or a mix, and gets the stiffness to match. Infill cubes are much softer.
- **The material is weaker in one direction.** Each cube's stiffness and strength depend on which way the layers run.
  Strength is checked twice: along the layers, against the plastic's tensile strength, and between them, against the
  layer bond in tension and shear. Whichever gives out first is what the result calls `in-layer` or `between layers`.
- **First failure is read across the part.** Stress at a sharp corner on a grid of cubes is never quite real, so the
  headline isn't the single worst cube. It's the load at which the worst 0.2% of the checked plastic reaches its limit.
  `weakest_spot_N` is there for the case where one small place matters more than that.

The model is linear: double the load, double the stress. That's why one run at 100 N tells you the failure load: it's
100 N scaled up until the stress hits the strength. It also means it can't see big bends, a part slipping off its
support, or plastic slowly creeping under a load left on for months.

## Supports and contact

Real supports aren't all glue. A wall behind a bracket pushes back but can't pull, so the bracket can lift off it. That
makes the problem non-linear, and layerwise solves it by repeating the solve: find which parts of the wall are being
pulled on, let them go, solve again, until it settles. Parts bearing on each other work the same way. That's why runs
with a wall or contact take several times longer than one solve.

## Checking it

The solver writes its models out for [CalculiX](http://www.calculix.de), an established open-source FEA code, and gets
the same answer on the same mesh to seven digits. On CalculiX's own finer mesh of curved elements the answers land
within the spread you'd expect between two different meshes. Buckling is checked against Euler's formula for a column.
All of that is in [validation/](../validation/). None of it says the material figures or the failure rule match a real
broken part. That needs printing and breaking parts, which is next.
