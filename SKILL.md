---
name: print-strength
description: Predict how strong an FDM 3D-printed part is as printed (layer direction, walls, infill, buckling) and compare print orientations or design changes. Use when designing, reviewing or iterating a load-bearing printed part from an STL or 3MF.
---

# print-strength

Use this to test a load-bearing printed part before it is printed, and to improve a design one measured change at a
time. It answers three questions: at what load does the plastic first fail, where and why (along the layers or between
them), and which way up should it be printed.

## Setup

```
pip install -e .            # from this repo; needs Python 3.10+
(cd core && cargo build --release)   # optional: Rust solver core, 4 to 7 times faster, same answers
python -m pytest -q         # quick checks, a few seconds
```

## Workflow

1. **Get the facts from the user.** How the part is held (screws, a wall, a clamp). Where the load goes, in newtons,
   and which way. The slicer settings: walls, top and bottom layers, infill, layer height. If the print orientation
   is not decided, run all three.
2. **Inspect the mesh:** `layerwise inspect part.stl` (or `.3mf`). It prints the bounds, the round holes on each outer
   face with centre and diameter, a suggested grid size, and saves three labelled views. For a 3MF it also lists the
   objects and the slicer settings in the file. Use these coordinates for the selectors; do not guess them.
3. **Write a case file** next to the mesh (schema below).
4. **Run it:** `layerwise run case.json`. It prints the element count and a time estimate first, then progress. Runs
   over a minute or two should go in the background and be polled. Output: `results/results.json` and one map per
   orientation.
5. **Look at the map** before quoting a number. White dots are supports, magenta is the load. Check the red is where
   the part is thin or the layers are being pulled apart.
6. **Report** the predicted first-failure load with its range, what governs, mass, strength per gram, the
   sustained-load figure, and the reactions at the fixings. Then say what would raise it.
7. **Iterate.** Change one thing (orientation, a thickness, a brace, a fillet), run again at the same `h`, keep it
   only if the number moved the right way. Log each run.

## Case file

```json
{
  "mesh": "part.stl",
  "h": 1.0,
  "build_axis": "z",
  "material": "PETG",
  "print": {"walls": 4, "line": 0.45, "top": 5, "bottom": 4, "layer": 0.2, "infill": 0.15},
  "supports": [
    {"name": "wall screw", "type": "fixed", "where": {"all": [{"cylinder": {"axis": "x", "center": [0, 15, 18], "radius": 6.5, "from": 54}}, {"surface": true}]}},
    {"name": "wall", "type": "push_only", "where": {"plane": {"axis": "x", "at": "max"}}}
  ],
  "loads": [{"force": [0, 0, -100], "where": {"all": [{"plane": {"axis": "z", "at": "max"}}, {"cylinder": {"axis": "z", "center": [18, 15, 0], "radius": 6.5}}]}}],
  "buckling": false
}
```

- `mesh`: STL or OBJ in millimetres, or a Bambu/Orca `.3mf`. A 3MF is read as it sits on its plate, so its
  coordinates start wherever the designer put it. `"recentre": true` moves the part's lowest corner to the origin
  (then inspect with `--recentre` too). `"object": 1` or a name picks one of several objects.
- `build_axis`: the mesh axis that points up off the print bed: `"x"`, `"y"`, `"z"`, or `"all"` to compare the three.
  For a 3MF, `"z"` is how the designer sliced it.
- `print`: the slicer settings, or `"from_3mf"` to read them from the file (it logs what it read; profiles on a
  listing can differ, so check). Infill is modelled by density only, not pattern.
- `h`: grid size in mm. Use at least 6 across the thinnest loaded member. A finer grid gives a lower, truer number,
  so only compare runs made at the same `h`. Time is about 1 s per 850 elements per orientation.
- Selectors, all in mesh coordinates: `plane` (`axis`, `at`: `"max"`, `"min"` or a coordinate; it picks nodes within
  half a grid cell, and the run stops if it finds none), `box` (`min`, `max`), `cylinder` (`axis`, `center`,
  `radius`, optional `from` / `to` along the axis; only the two `center` values across the axis are used),
  `{"surface": true}`, and `all` to intersect them.
- `fixed` holds a region still (a screw in its hole). `push_only` is a surface that can push back but not pull, such
  as a wall behind a bracket: at `max` it pushes toward minus, at `min` toward plus; `"pushes": "+x"` overrides. One
  push-only plane per case.
- `force` is the total force on the part over the selected region, in newtons, shared equally between its nodes.
  Results scale with load, so 100 N is a fine test load.
- `exclude_radius` (default 2.5 mm): plastic this close to a support or load is left out of the strength check,
  because a rigid support makes the stress there unreal.
- `"buckling": true` adds the load at which a thin member bows out.
- **Several parts**: replace `"mesh"` with `"parts": [{"name": "bracket", "mesh": "a.stl"}, {"name": "strut", "mesh":
  "b.stl"}]`, each mesh in its assembled position. Faces that touch can push on each other but not pull, and slide
  freely. Add `{"part": "bracket"}` to a selector's `all` list to pick nodes on one part. `"contact": {"clearance":
  0.2}` gives touching faces their real fit, and `"friction": "stick"` stops them sliding. Needs the Rust core.
  A part may carry its own `"build_axis"`, `"material"` (a name, or a dict of your own figures) and `"print"`
  settings; whatever it leaves out comes from the case. The result lists each part's mass under `parts`.
- **A gap that can close** (a clip, a slot): `"contact": {"reach": 2.0}` pairs faces up to 2 mm apart, in one part or
  between parts. Gaps thinner than one grid cell are not seen: the grid fuses them.
- **Slice in the tool**: `"slice": true` runs a slicer for each build axis with the `print` settings and uses its
  G-code in place of the wall and infill estimate, so the test is of the real print. Prefer it whenever a slicer is
  there. It turns the part so `build_axis` is up (its low end on the bed); selectors and results stay in mesh
  coordinates. The slicer is `$LAYERWISE_SLICER`, else `bambu-studio`, `orca-slicer` or `prusa-slicer` on PATH; with
  none it logs `not slicing` and uses the estimate. Sliced without supports, skirt or brim. Other slicer settings go
  in by their own names: `"slice": {"sparse_infill_pattern": "gyroid"}`. G-code is kept in `results/cache`, so a
  repeat run does not slice again. Needs the Rust core; one mesh only, not `parts`.
- **G-code you already have**: `"gcode": "plate_1.gcode"` (Bambu Studio, Orca or PrusaSlicer; the mesh as it sat on the
  plate, z up) replaces the wall and infill estimate with what the slicer made, and takes the mass from it. Stiffness
  then moves about a third as much with grid size. Needs the Rust core.
- **Bead direction** (with `slice` or `gcode` only): `"bead": true` makes each shell cell whose plastic runs one way
  (walls, mostly) stiff and strong along the bead and weaker across it; crossed skins stay as they were. The
  across-bead figures are assumptions (equal to the across-layer ones), so it is off by default: use it to see whether
  a design leans on plastic being pulled across its walls. Compare runs with the same setting.

## Reading the result

- `strength.median.first_failure_N`: predicted static load at first failure. It is read at the 99.8th percentile of
  the checked elements, so a single sharp corner or grid step does not set the answer; `worst_element_N` is that
  single worst element, and `elements_past_failure_at_quoted_load` says how many are past the limit at the quoted load.
- `p25`, `p75`: the same with weak and strong layer adhesion. `tds` uses the filament maker's datasheet, the
  optimistic end. If all four match, in-layer strength governs and layer adhesion is not the limit.
- `governs`: `between layers` means the layers are being pulled or sheared apart. Try another orientation first.
  `in-layer` means the plastic itself is the limit. Add section, move material away from the bend, or shorten the arm.
- `reactions_N`: the force each support puts on the part at the applied load. Scale it to the failure load to see
  what each screw has to hold.
- `sustained_load_N`: one third of the static figure, a rule of thumb for loads left on. Plastic creeps.
- `buckling_N` below about twice the first-failure load means a member is too slender.
- `hot_spots`: up to five places working hardest, with position, part and whether layers or plastic govern there. Put
  material here, or take load away from here.
- `idle_share_of_shell`: the share of solid plastic working at under a tenth of the peak. High means mass to remove.
- `smooth_score_N`: a strength score averaged over the whole part. It moves smoothly with small design changes where
  `first_failure_N` can jump, so use it to tell whether a small change helped. It is not a failure load.
- `contact`: how many face pairs ended up touching, and the force across them.

The numbers are for ranking designs and finding the next change, not for rating a part. Change one thing, rerun at
the same `h`, and compare.

## Materials

PETG works out of the box. Its layer figures are family medians from MyTechFun's tests (mytechfun.com), used with his
credit. Other filaments need his full results table, which is for his Patreon supporters: the user gets the workbook
from https://www.patreon.com/mytechfun and runs `layerwise materials import <workbook.xlsx>`. It stays on their
machine. Never commit it or anything built from it. A user can also pass their own measured figures.

## What to say, and what not to

These are predictions from a linear simulation. Nothing here is a load rating. Say "predicted", give the range, and
say what was assumed.

**The fixings are not checked.** The plastic around each screw is excluded, so the tool cannot see a screw head
pulling through the part, the hole crushing, or the screw coming out of the wall. For a wall bracket that is often
what fails first. Report `reactions_N` scaled to the failure load and say the fixing has to be checked separately.

The model does not cover fatigue, impact, heat or a bad print. For anything where failure could hurt someone, print
it and test it.
