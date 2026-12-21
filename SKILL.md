---
name: print-strength
description: Simulate a load-bearing FDM 3D-printed part as printed (layers, walls, infill) to predict where and at what load it first fails, pick the print orientation, and check whether a design change helped. Use for brackets, hooks, clips, handles and other printed parts that carry load, from an STL, OBJ or 3MF.
---

# print-strength

Test a printed part before it is printed, then improve it one measured change at a time. A run says at what load the
plastic first fails, where, whether along the layers or between them, and which way up is strongest.

The numbers are for comparing designs and orientations on the same grid. They are not load ratings.

## Setup

```
pip install -e .                      # Python 3.10+
(cd core && cargo build --release)    # the Rust core: needed for slicing, G-code and assemblies; rebuild after every pull
python -m pytest -q                   # about a minute
```

With Bambu Studio, Orca or PrusaSlicer on PATH (or `LAYERWISE_SLICER=/path/to/slicer`), every run slices the part
and simulates the walls and infill the slicer really made. Without one it uses an estimate and says so.

## The loop

1. **Ask the user** how the part is held (screws, a wall, a clamp), where the load goes and which way, in newtons,
   and the slicer settings: walls, top and bottom layers, infill, layer height. If the orientation is open, run all
   three.
2. **Inspect the mesh:** `layerwise inspect part.stl`. It prints the bounds, the round holes on each face, slots and
   inside bends, a suggested grid size, and saves three labelled views. Take coordinates from here, never guess them.
3. **Write `case.json`** beside the mesh. Use a named load case if one fits (below), and run `layerwise expand
   case.json` to see the supports and loads it stands for.
4. **Check the setup:** `layerwise run case.json --dry-run` draws `results/setup.png` and prints where each support
   and load landed. Look at the picture. Fix the selectors until every patch is where you meant.
5. **Run:** `layerwise run case.json`. It prints the time for one solve first; a wall, a panel or contact repeats the
   solve many times, so put long runs in the background. Use `--out DIR` to keep variants side by side, and `--quiet` to print only the summary lines.
6. **Look at the map** (`results/map_build_<axis>.png`) before quoting a number. Hot spots are ringed and numbered,
   the weakest small place is a diamond, green boxes say where to add plastic. `view_build_<axis>.html` is the same in
   3D, one file to give the user.
7. **Report** the predicted first-failure load and its range, what governs, mass, strength per gram, sag, and the
   force on each fixing. Then say what would raise it.
8. **Change one thing,** run again at the same `h`, and `layerwise compare old/results.json new/results.json` (or give
   it two case files and it runs them, and measures the grid noise too). Keep the change only if compare says it is
   better by more than noise.

The summary line each run prints holds the headline numbers. Read the fields you need from `results.json` rather
than the whole file.

## A case file

```json
{
  "mesh": "bracket.stl",
  "h": 1.0,
  "build_axis": "all",
  "material": "PETG",
  "print": {"walls": 4, "line": 0.45, "top": 5, "bottom": 4, "layer": 0.2, "infill": 0.15},
  "supports": [
    {"name": "screw", "type": "fixed", "where": {"all": [{"cylinder": {"axis": "x", "center": [0, 15, 18], "radius": 6.5}}, {"surface": true}]}},
    {"name": "wall", "type": "push_only", "where": {"plane": {"axis": "x", "at": "max"}}}
  ],
  "loads": [{"force": [0, 0, -100], "where": {"all": [{"plane": {"axis": "z", "at": "max"}}, {"cylinder": {"axis": "z", "center": [18, 15, 0], "radius": 6.5}}]}}]
}
```

- `h` is the grid size in mm: at least 6 cells across the thinnest loaded member. Compare only runs at the same `h`.
- `build_axis` is the mesh axis pointing up off the bed: `x`, `y`, `z`, or `all`.
- `fixed` holds a region still (a screw). `push_only` pushes back but cannot pull (a wall, a shelf, a panel).
- A `force` is the total on the region, in newtons. Results scale with load, so 100 N is a fine test load.
- Selectors are in mesh coordinates: `plane`, `box`, `cylinder`, `{"surface": true}`, `{"facing": "+z"}`, and `all`
  to intersect them.

Assemblies, contact, set displacements, springs, natural frequencies, several load cases on one part, keeping plastic
the load does not show, G-code you already have and bead direction are all in
[docs/case-file.md](docs/case-file.md). Read it when the part needs any of those.

## Named load cases

For a common part, put a `load_case` in place of `supports` and `loads` and the tool places them from the mesh's
bounds and screw holes. The two hooks need the slot or bend from `layerwise inspect`:

```json
"load_case": {"type": "shelf_bracket", "wall": "x max", "down": "-z", "force": 100}
```

Types: `shelf_bracket`, `wall_hook`, `cantilever_arm`, `pull_handle`, `tension_link`, `clip`, `foot`, `lug`,
`lever`, `beam`, `j_hook` (hung on a round bar), `over_edge_hook` (hung over a panel or door edge). Each one's keys
are in [docs/case-file.md](docs/case-file.md#named-load-cases); [docs/load-cases.md](docs/load-cases.md) says why
these and where each is weak. Always check the result with `layerwise expand`.

## What a result says

Per orientation, in `results.json`:

- `first_failure_N` and `governs`: the load at which the plastic first fails, and how. `between layers`: the layers
  are being pulled or sheared apart, so try another orientation first. `in-layer`: the plastic itself is the limit,
  so add section or shorten the lever.
- `strength.p25` / `p75`: the same with weak and strong layer adhesion. That is the range to quote.
- `weakest_spot_N`: where a small place fails before the part as a whole. Watch this when you thicken a hot spot.
- `sag_mm`, `mass_g`, `strength_to_weight_N_per_g`, `needs_supports`, `print_time_min`.
- `reactions_N`: force on each fixing at the test load. Scale it to the failure load.
- `hot_spots`, `sensitivity.add` and `sensitivity.remove`: where to change the part next.
- `buckling_N` (with `"buckling": true`): under about twice first failure means a member is too slender.

Every other field, and how the figures are worked out: [docs/results.md](docs/results.md).

## Materials

PETG ships with measured layer figures (MyTechFun). PLA, PLA-CF, PETG-CF, ABS, ASA, PC, PCTG, PAHT-CF and NYLON run
on datasheet figures, marked as such. A user with MyTechFun's Patreon workbook can run `layerwise materials import
<file.xlsx>` for measured figures; it stays on their machine and is never committed. A user's own figures go in the
case. Keys and units: [docs/materials.md](docs/materials.md).

## What to tell the user

Say "predicted", give the range, and say what was assumed. The plastic right round each screw is left out, so a
screw pulling through or a hole crushing is not checked: give the force on each fixing and say it needs checking
separately. Nothing here covers fatigue, impact, heat or a bad print. For anything where a failure could hurt someone,
print it and test it.
