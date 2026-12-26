---
name: layerwise
description: Simulate a load-bearing FDM 3D-printed part with a voxel model to estimate sag and failure load, pick the print orientation, and check whether a design change helped. Use for brackets, hooks, clips, handles and other printed parts that carry load, from an STL, OBJ or 3MF.
---

# layerwise

Ask how the part is held, where the load acts, in which direction and how large it is. Get the filament,
wall count, line width, top and bottom layers, layer height and infill. Check what matters most to the user
(e.g. sag at the working load, mass or print time) and any limits. Record assumptions.

## Setup

From the repo root with Python 3.10+ in a virtual environment, run `python -m pip install -e .`.
For assemblies, self-contact or G-code, build the Rust core with `(cd core && cargo build --release)`.
For development, install `python -m pip install -e ".[test]"` and run `python -m pytest -q`.

With the core and a supported slicer on PATH (or `LAYERWISE_SLICER` set to its executable), the default
run uses G-code. Otherwise it estimates walls and infill. Check the log and use the same method throughout.

## Set up and check the model

1. Run `layerwise inspect part.stl`. Check bounds, holes and the labelled views against a known dimension
   in the source CAD. STL has no unit metadata: layerwise treats its coordinates as millimetres, so the
   number can look plausible in the wrong units. Use the coordinates the inspector reports. Check hook
   slots and bends against the CAD if the profile is missing or ambiguous.
2. Write `case.json` beside the mesh. Set `h` to `suggested_h`: six cells across `thinnest_section`, or
   fewer with an `h_warning`. Check that section is the thinnest the load crosses. If the load crosses
   `detail` or a smaller throat, use a sixth of its thickness. A gap narrower than a cell can disappear or remain,
   depending on where the grid lands. Use `"build_axis": "all"` to compare x, y and z up if orientation is
   open. Forces are totals in newtons, in mesh coordinates.

For example, with a wall at maximum x and a downward load along negative z, this is a complete case
for the generated `examples/l_bracket/l_bracket.stl`. The named case loads the top face across a band
centred 42 mm from the wall. The shipped case instead loads a patch around the hole.

```json
{
  "mesh": "l_bracket.stl", "h": 1, "build_axis": "all", "material": "PETG",
  "print": {"walls": 4, "line": 0.45, "top": 5, "bottom": 4, "layer": 0.2, "infill": 0.15},
  "load_case": {"type": "shelf_bracket", "wall": "x max", "down": "-z", "at": 42, "force": 100}
}
```

- Choose a [named case](docs/case-file.md#named-load-cases) and check its [limitations](docs/load-cases.md).
  Read [case-file.md](docs/case-file.md) for manual selectors, 3MF, G-code, assemblies, contact, springs,
  prescribed motion, buckling, modes, multiple loads, `keep` regions or slicer modifiers. Named cases place loads by bounds,
  not from the real contact area. `wall_hook`, for example, defaults to 100 N in a band two thirds of the
  way from the wall. Give `at` when the cord, strap or object bears elsewhere. `"fixing": "face"` bonds
  the whole face; do not use it as a shortcut for screws.
- Check `layerwise materials show PETG` (substitute the user's filament). Read [materials.md](docs/materials.md)
  for overrides, sources and workbook imports. Report when adhesion is estimated from datasheets.
- Run `layerwise expand case.json`, then `layerwise run case.json --dry-run`. Inspect the group bounds
  and `results/setup.png` (one per load case). A dry run checks placement for the first build orientation
  only: it does not slice, solve, check contact or prove the model is held. Correct any misplaced support
  or load before solving.

## Run and decide

```sh
layerwise run case.json --grid-shift --out old
layerwise run revised.json --out new
layerwise compare old/results.json new/results.json
```

`compare` also writes `compare_build_<axis>.html`: both results in 3D, side by side, with one camera.

Run the baseline first. Use `--grid-spread` instead of `--grid-shift` for a sliced assembly.
Inspect `map_build_<axis>.png` and the selected fields in `results.json` before proposing a change.
Read [results.md](docs/results.md) for field definitions and [how-it-works.md](docs/how-it-works.md)
for model assumptions. For several loads inspect each subfolder, including the governing case.

- Check sag at the working load, reactions against the applied forces, `weakest_spot_N`, `excluded_peak`,
  buckling if relevant, and unresolved print settings. If a local limit is below the working load, a
  skipped region may govern, reactions look wrong or deflection is large, investigate before recommending.
  Solve at the actual load for gaps. Never extrapolate through a change in contact.
- If a run warns that the part bends past 20 degrees (`large_deflection`), pass on which number it calls rough.
  `compare` still ranks such runs. Stiffen the part before reading much into its absolute load.
- Compare the same physical setup: material, print settings, slicer, support definition, load location and
  magnitude. Geometry can move between revisions; the fixings and contact patches still need to represent
  the same question. `compare` prints what changed above each table, and a `WARNING` when supports or loads
  differ: resolve it, or tell the user the verdicts answer two questions. It cannot see contact settings,
  `exclude_radius`, per-part print settings or custom material figures. Check those by hand.
- Try rotating a part failing between layers. For in-layer failure, try thickening the section or shortening
  the lever. A slicer modifier (more walls, solid infill) round a hot spot is often cheaper than
  changing the shape: see `modifiers` in case-file.md. Use the sensitivity map to choose one change. Recheck placement and rerun at the same `h`.
  Keep a change only if it meets the constraints and improves the chosen metric beyond measured noise.
  Treat `not judged` as inconclusive. Check the governing case hasn't changed before comparing sag.
- Report assumptions, orientation, mass, sag, support needs and the predicted failure location and mode.
  Quote `first_failure_N` with the p25 and p75 adhesion scenarios. Include fixing reactions at the working
  load, any trade-offs and the interactive `view_build_<axis>.html` when useful.

`first_failure_N` is a 99.8th-percentile screening result, not the load at the literal first failed cell.
It comes from linear Hex8 analysis and is sensitive to grid origin, thin members, sharp corners and the
contact patch. No printed part has been broken against a prediction. The one test
bar compared so far, solid PETG in bending, carried 1.4 times the predicted load (`validation/`): one shape, not a
margin to rely on. The model omits fatigue, creep, impact, heat and print defects; `"service_temp_C"` in a case only
warns near the material's heat limit. A fixed patch at a screw hole skips the plastic round it, so pull-through is only
checked when the screw is its own part in contact with the plate (`examples/screw_plate`). Never give a
safe load rating. Recommend physical testing where failure could hurt someone.
