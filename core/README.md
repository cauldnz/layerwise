# layerwise-core

The Rust engine under layerwise. Python keeps the mesh loading, print structure, case files and reports; this does the
heavy numerics and reads G-code.

```
cargo build --release
```

## What it does

- **Static solve** on a voxel grid of 8-node bricks: conjugate gradients with geometric multigrid, no assembled
  matrix, every grid loop on all cores.
- **Push-only supports** (a wall) by active set. A fixed dof can be held at a given displacement in place of 0.
- **Springs to ground** on any dof: one-ended contact links, so they reach every multigrid level the same way.
- **Contact between parts, and gaps that close**: node pairs along grid axes, moderate springs carried onto every
  multigrid level, multipliers to remove the overlap. Frictionless, with an optional sideways tie.
- **Buckling**: lowest factors by LOBPCG with the same multigrid, so no factorisation and no memory wall.
- **Natural frequencies**: the same LOBPCG with a lumped mass per dof, about the supports and contact of the static solve.
- **A stiffness per cell class** (up to 255): Python makes one class per part, shell or infill, and bead direction,
  so each part can have its own build axis and material, and walls can be stiffer along the bead.
- **G-code**: `layerwise-core gcode file.gcode grid_mm out.bin` lays the extruded plastic onto the grid by feature
  (wall, skin, sparse infill) with the in-plane path direction.

File formats are documented at `read_problem` in `src/main.rs` and at the top of `src/gcode.rs`.

## Next

1. Slits thinner than a grid cell (a 0.22 mm lock slit), by cutting the grid along the gap.
2. Friction with a real coefficient.
3. Compact node numbering, so empty bounding-box space costs nothing.
