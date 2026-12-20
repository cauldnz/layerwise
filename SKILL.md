---
name: print-strength
description: Predict how strong an FDM 3D-printed part is as printed (layer direction, walls, infill, buckling) and compare print orientations or design changes. Use when designing, reviewing or iterating a load-bearing printed part from an STL or 3MF.
---

# print-strength

Use this to test a load-bearing printed part before it is printed, and to improve a design one measured change at a
time. It answers three questions: at what load does it first fail, where and why (along the layers or between them),
and which way up should it be printed.

## Setup

```
pip install -e .            # from this repo; needs Python 3.10+
python -m pytest -q         # 4 checks, about a second
```

## Workflow

1. **Get the facts from the user.** The mesh in millimetres. How it is held (screws, a wall, a clamp). Where the load
   goes, in newtons, and which way. The slicer settings that matter: walls, top and bottom layers, infill, layer
   height. If the print orientation is not decided, run all three.
2. **Write a case file** next to the mesh (schema below). Open the mesh first and read its bounds: every selector is
   in the mesh's own coordinates.
3. **Run it:** `layerwise run case.json`. It writes `results/results.json` and one map per orientation.
4. **Look at the map** before quoting a number. Check the red is where the part is thin or the layers are being pulled
   apart, not on a support or a load patch.
5. **Report** the predicted first-failure load with its range, what governs, the mass, strength per gram, and the
   sustained-load figure. Then say what would raise it.
6. **Iterate.** Change one thing (orientation, a thickness, a brace, a fillet), run again, keep it only if the number
   moved the right way. Log each run.

## Case file

```json
{
  "mesh": "part.stl",
  "h": 1.0,
  "build_axis": "z",
  "material": "PETG",
  "print": {"walls": 4, "line": 0.45, "top": 5, "bottom": 4, "layer": 0.2, "infill": 0.15},
  "supports": [
    {"type": "fixed", "where": {"all": [{"cylinder": {"axis": "x", "center": [0, 15, 18], "radius": 6.5, "from": 54}}, {"surface": true}]}},
    {"type": "push_only", "where": {"plane": {"axis": "x", "at": "max"}}}
  ],
  "loads": [{"force": [0, 0, -100], "where": {"all": [{"plane": {"axis": "z", "at": "max"}}, {"cylinder": {"axis": "z", "center": [18, 15, 0], "radius": 6.5}}]}}],
  "buckling": false
}
```

- `build_axis`: the mesh axis that points up off the print bed: `"x"`, `"y"`, `"z"`, or `"all"` to compare the three.
- `h`: grid size in mm. Aim for at least 4 across the thinnest loaded member. Halving `h` costs about 10x the time.
- Selectors: `plane` (`axis`, `at`: `"max"`, `"min"` or a coordinate), `box` (`min`, `max`), `cylinder` (`axis`,
  `center`, `radius`, optional `from` / `to` along the axis), `{"surface": true}`, and `all` to intersect them.
- `fixed` holds a region still (a screw in its hole). `push_only` is a surface that can push back but not pull, such
  as a wall behind a bracket. One push-only plane per case.
- `force` is the total over the selected region, in newtons. Results scale with load, so 100 N is a fine test load.
- `"buckling": true` adds the load at which a thin member bows out. It needs a lot of memory; use a coarser `h` if it
  fails.

## Reading the result

- `strength.median.first_failure_N`: predicted static load at first failure, with `p25` and `p75` from the spread of
  measured layer adhesion. `tds` uses the filament maker's datasheet, which is the optimistic end.
- `governs`: `between layers` means the layers are being pulled or sheared apart. Try another orientation first.
  `in-layer` means the plastic itself is the limit. Add section, move material away from the bend, or shorten the arm.
- `sustained_load_N`: one third of the static figure, a rule of thumb for loads left on. Plastic creeps.
- `buckling_N` below about twice the first-failure load means a member is too slender.

## Materials

PETG works out of the box. Its layer figures are family medians from MyTechFun's tests (mytechfun.com), used with his
credit. Other filaments need his full results table, which is for his Patreon supporters: the user gets the workbook
from https://www.patreon.com/mytechfun and runs `layerwise materials import <workbook.xlsx>`. It stays on their
machine. Never commit it or anything built from it. A user can also pass their own measured figures.

## What to say, and what not to

These are predictions from a linear simulation. Nothing here is a load rating. Say "predicted", give the range, and
say what was assumed. For anything where failure could hurt someone, the answer is to print it and test it. The model
does not cover fatigue, impact, heat, a bad print, or the screw pulling out of the wall.
