# layerwise-core

The Rust engine under layerwise. Python keeps the mesh loading, print structure, case files and reports; this does the
heavy numerics and reads G-code.

```
cargo build --release
```

## What it does

- **Static solve** on a voxel grid of 8-node bricks: conjugate gradients with geometric multigrid, no assembled
  matrix, every grid loop on all cores.
- **Push-only supports** (a wall) by active set.
- **Contact between parts, and gaps that close**: node pairs along grid axes, moderate springs carried onto every
  multigrid level, multipliers to remove the overlap. Frictionless, with an optional sideways tie.
- **Buckling**: lowest factors by LOBPCG with the same multigrid, so no factorisation and no memory wall.
- **G-code**: `layerwise-core gcode file.gcode grid_mm out.bin` lays the extruded plastic onto the grid by feature
  (wall, skin, sparse infill) with the in-plane path direction.

File formats are documented at `read_problem` in `src/main.rs` and at the top of `src/gcode.rs`.

## Next

1. Use the G-code path direction: stiffness and strength along the bead, not just in the layer.
2. A build axis and a material per part (the engine already takes a stiffness per cell class).
3. Slits thinner than a grid cell (a 0.22 mm lock slit), by cutting the grid along the gap.
4. Friction with a real coefficient.
5. Compact node numbering, so empty bounding-box space costs nothing.
6. Natural frequency, from the same eigen-solver.
