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
python -m pytest -q         # quick checks, about half a minute
```

Rebuild the core after every `git pull`: `(cd core && cargo build --release)`. A core older than the checkout stops
the run and says so.

## Workflow

1. **Get the facts from the user.** How the part is held (screws, a wall, a clamp). Where the load goes, in newtons,
   and which way. The slicer settings: walls, top and bottom layers, infill, layer height. If the print orientation
   is not decided, run all three. Each result says whether that orientation `needs_supports`; read it before
   choosing one, because the ranking is on strength alone.
2. **Inspect the mesh:** `layerwise inspect part.stl` (or `.3mf`). It prints the bounds, the round holes on each outer
   face with centre and diameter, a suggested grid size, and saves three labelled views in the folder you run it from
   (`--out DIR` to put them elsewhere). For a 3MF it also lists the objects and the slicer settings in the file. A 3MF
   with several objects stops with the list: pick one with `--object`, by index or name. Use these coordinates for the selectors; do not guess them. `profile` in the same report lists the part's slots (two faces, the closed end, which way it opens) and inside bends (centre, radius), which are what `over_edge_hook` and `j_hook` ask for.
3. **Write a case file** next to the mesh (schema below). If the part fits a named load case, use it and check it
   with `layerwise expand`.
4. **Check the setup before solving:** `layerwise run case.json --dry-run`. In a few seconds it writes
   `results/setup.png` and prints one line per support and load: node count, area, centre, extent and which faces of
   the part it sits on. Look at the picture. Each group has its own colour and name; fixed supports are squares,
   push-only supports are crosses with an arrow for the way they push, springs are diamonds, and each force is an
   arrow with its head at the centre of the patch it is spread over, its newtons written beside the part on a thin
   leader line. Filled marks are on the near side of the part, hollow ones on the far side; a mark drawn as an outline
   round another is a second group on the same nodes (a sliding stop on a push-only seat). A `keep` region is a grey
   outline. A load that lands on a face you did not mean (an underside, a side face) shows here. Fix the selectors
   until it is right.
5. **Run it:** `layerwise run case.json`. It prints the element count and a time for one solve first, then progress.
   A push-only support or contact repeats the solve, often many times: go by how long the first orientation took. Runs
   over a minute or two should go in the background and be polled. Output: `results/results.json` and one map per
   orientation. `--out DIR` sends the results elsewhere: use it to keep variants side by side, since a second run
   into the same folder overwrites the first. A key the case schema does not know stops the run, and so does a
   value it cannot use or a mesh that is not there: one line on stderr starting `layerwise:`, saying which field, what
   it got and what it takes, and exit code 1. `--debug` adds the Python traceback.
6. **Look at the map** before quoting a number. Each hot spot in `hot_spots` is ringed and numbered in that order, on
   the panel for the way it fails (along layers or between layers), and listed under the picture with its `spot_N`
   and whether it sets first failure; spots one behind another in the view share a ring. A diamond marks
   `weakest_spot_at_mm`, and stands in for the ring where that is a hot spot too. The run also writes `view_build_<axis>.html` beside each map: the same
   result in 3D, one file that opens in any browser with nothing to install. Drag to turn it, pinch or scroll to zoom,
   and use the cut slider to slice it open along x, y or z and see the stress inside. Give this file to the user when
   they want to look for themselves. It carries the same support and load marks as `setup.png`, each
   support with its reaction at the first-failure load, the same numbered rings and diamond as the map, a solid green
   box where to add plastic and a dashed cyan box where plastic is doing little. Check the red is where the part is thin or the layers are being pulled apart.
7. **Report** the predicted first-failure load with its range, what governs, mass, strength per gram, the
   sustained-load figure, and the reactions at the fixings. Then say what would raise it.
8. **Iterate.** Change one thing (orientation, a thickness, a brace, a fillet; `sensitivity` says where), run again at
   the same `h`, then `layerwise compare old/results.json new/results.json` (or two case files; it runs them). Keep
   the change only if compare says it is better by more than grid noise. Log each run.

## Named load cases

For a common kind of part, name the load case and let the tool place the supports and loads from the mesh's bounds and
screw holes. Put this in the case file in place of `supports` and `loads`:

```json
"load_case": {"type": "shelf_bracket", "wall": "x max", "down": "-z", "force": 100}
```

**Always run `layerwise expand case.json` and read the result**: it prints the case with the supports and loads written
out, which is exactly what will run. With `load_cases` it writes out every entry, each with its own supports and
loads, and the `case.json` a run leaves in each load case's folder holds the same. Faces are sides of the bounding box (`"x max"`), directions are signed axes
(`"-z"`), distances are mm from the face named. `force` defaults to 100 N. Supports or loads also listed in the case
are kept and added.

| `type` | Needs | Optional | What it sets up |
|---|---|---|---|
| `shelf_bracket` | `wall`, `down` | `at`, `fixing` | Screws in every hole on the wall face, the wall pushing back, load on the top face (10 mm around `at` mm from the wall if given). |
| `wall_hook` | `wall`, `down` | `at`, `fixing` | Same fixings, load hung `at` mm from the wall (default two thirds of the way out). |
| `cantilever_arm` | `wall`, `down` | `from`, `to`, `fixing` | Same fixings, load spread along the arm between `from` and `to` (default the outer three quarters). |
| `pull_handle` | `base` | `grip`, `pull`, `fixing` | Screws in the base, pulled straight off it over the middle `grip` mm of its length. |
| `tension_link` | | `axis`, `bite` | One end held, the other pulled, along `axis` (default the longest). `bite` is the length of each end gripped. |
| `clip` | `mouth`, `opens` | `action`, `depth`, `split` | One jaw tip held at the `mouth` face, the other pushed along `opens`; `"action": "close"` squeezes instead. |
| `foot` | `floor` | | Floor face held, load pressing on the opposite face, buckling on. |
| `lug` | `base`, `pin`, `pull` | `fixing` | Screws in the base, load on the wall of the largest hole along the `pin` axis. |
| `lever` | `pivot` | `held`, `held_length`, `grip`, `push` | Hub hole along `pivot` held, or the `held` end gripped; pushed sideways at the far end. |
| `beam` | `down` | `span`, `seat`, `at` | Both ends seated, load at mid-span (`at` is a fraction of the span). |
| `j_hook` | `bar`, `pull` | `grip`, `bite` | Hung on a round bar: `"bar": {"axis": "z", "center": [x, y], "radius": r}`. Give the real bar: one thinner than the bend is slid against the pull until it touches, and bears on the arc it touches. The bend is held where the bar bears, and pulled along `pull` on the last `bite` mm of the part, or on `grip`, a selector for where the cord bears. |
| `over_edge_hook` | `down`, `across`, `panel`, `seat`, `cradle` | `tug` | Hangs over a panel's edge. `across` is the axis through the panel, `panel` the two slot-face coordinates along it, `seat` the coordinate along `down` of the slot's closed end, `cradle` the two coordinates along `across` the load sits between. The panel pushes only. `"tug": 45` turns the load 45 degrees outwards: put both in `load_cases` and the lower governs. |

`"fixing": "face"` bonds the whole face where there are no screw holes (tape, glue). If the part is none of these,
write the selectors by hand as below. [docs/load-cases.md](docs/load-cases.md) has the reasoning and the weak points.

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
  (then inspect with `--recentre` too). `"object": 1` or a name picks one of several objects; with several and none
  named, the run stops and lists them.
- `build_axis`: the mesh axis that points up off the print bed: `"x"`, `"y"`, `"z"`, or `"all"` to compare the three.
  For a 3MF, `"z"` is how the designer sliced it.
- `print`: the slicer settings, or `"from_3mf"` to read them from the file (it logs what it read; profiles on a
  listing can differ, so check). Infill is modelled by density only, not pattern.
- `h`: grid size in mm. Use at least 6 across the thinnest loaded member. The numbers move a few percent either way
  with grid size, and not always downwards as the grid gets finer, so only compare runs made at the same `h` and
  trust rankings over values. `--grid-spread` measures the noise. One solve takes about a second per 13,000
  elements with the core on two threads, and per 850 without it.
- Selectors, all in mesh coordinates: `plane` (`axis`, `at`: `"max"`, `"min"` or a coordinate; it picks nodes within
  half a grid cell, and the run stops if it finds none), `box` (`min`, `max`), `cylinder` (`axis`, `center`,
  `radius`, optional `from` / `to` along the axis; only the two `center` values across the axis are used),
  `{"surface": true}`, `{"facing": "+z"}` (surface nodes on faces that look that way), and `all` to intersect them.
  `"outermost": "+z"` beside `all` keeps, of the nodes selected, the one furthest that way in each line: the top
  surface and not what lies under it. For a load resting on a part use both, as the named load cases do. A plane takes `"tol"` (mm) to widen or narrow its half-cell band.
- `fixed` holds a region still (a screw in its hole). `"dofs": "x"` (or `"xy"`, ...) holds it along those axes only.
  Every piece that carries load needs something that holds it along the load, or the run stops and names the axis.
  `push_only` is a surface that can push back but not pull, such
  as a wall behind a bracket: at `max` it pushes toward minus, at `min` toward plus; `"pushes": "+x"` overrides. A case
  may have several, each on its own plane and pushing its own way (a slot bearing on three sides).
- `force` is the total force on the part over the selected region, in newtons, shared equally between its nodes.
  Results scale with load, so 100 N is a fine test load.
- **A set displacement in place of a force** (press fit, snap fit, crush rib): `{"displacement": [0, 0.3, null],
  "where": ...}` in `loads` moves that region 0.3 mm along y, holds it in x and leaves z free. The result's
  `displacement` gives `force_N`, the force it takes, and `first_failure_mm`, how far it can be moved before the
  plastic first fails. With no force in the case, `applied_load_N` and `first_failure_N` are the force of the largest
  displacement load. Works with every support type and with contact; all loads scale together.
- **Spring support** (rubber feet): `{"type": "spring", "k": [145, 145, 2000], "where": ...}` is the total stiffness
  in N/mm along x, y and z, shared equally between the selected nodes; 0 leaves an axis free.
- **Natural frequency** (wobble): `"modal": {"masses": [{"kg": 7, "where": ...}], "modes": 3}` adds
  `modal.frequencies_Hz`, lowest first, and `motion_share_xyz`, how much of each mode's motion is along x, y and z.
  The part's own mass counts; each added mass is shared between its nodes as point masses. Supports, springs and
  contact are as the static solve left them, so the case still needs its loads. Shapes go to
  `results/modes_build_<axis>.npz`. Without the Rust core this factorises the matrix: small models only.
- `exclude_radius` (default 2.5 mm): plastic this close to a fixed support or a load is left out of the strength
  check, because a rigid patch makes the stress there unreal. A push-only support (a wall, a panel) is treated
  differently: only the one layer of cells touching the nodes that end up bearing is left out. Where the part has
  lifted off the wall, its plastic is checked, because on a screwed bracket that is where it first fails.
  `"exclude_bearing_only": false` brings back the rule used before 2026-12-21 (2.5 mm beside the whole push-only
  face), which read about twice too high on screwed brackets (validation/README.md). A support that only stops a
  part sliding can carry `"exclude": false` to leave nothing out beside it. The result's `excluded_peak` says how hard the worst
  skipped plastic is working (1 = the reported limit), where, and beside which support or load. Much of the time
  that peak is the unreal stress at a rigid support. But when it is beside a support that really bears over an
  area (a hook over an edge, a part resting on something), the weak place may be inside the skipped zone: the run
  warns when the peak is above 1.2 and beside a push-only support, and modelling the other body as a fixture part with contact settles it.
- `"buckling": true` adds the load at which a thin member bows out.
- **Several load cases on one part**: `"load_cases": [{"name": "down", "loads": [...]}, {"name": "tug", "loads": [...]}]`.
  Each entry may set `supports`, `loads` or a `load_case`, and anything it leaves out comes from the case. Each is
  run into its own folder under the results, with its own `setup.png` and maps, each headed with the case file and the load case's name. The top `results.json` then gives,
  per build orientation, every case's first failure and `load_factor` (first failure over the load that case was
  given), names the `governing_load_case` (the lowest factor) and carries its numbers as the headline, so `compare`
  judges on it. The summary line is the governing case's, then every other case's factor. `sensitivity` there is the envelope: add where any case wants it, remove only where every case can
  spare it. Give each case the load it really sees, since the factors are compared.
- `"keep": [selector, ...]` marks plastic that has a job this load case does not show (a lip that stops something
  sliding off, a hook tip). Blocks touching it are never listed under `remove`, and it is drawn on the pictures as a grey outline.
- `"view": "z"` sets the axis the stress maps look along. The default is the axis the part is thinnest in, so the
  profile shows; `"all"` also writes one map along each axis.
- **Several parts**: replace `"mesh"` with `"parts": [{"name": "bracket", "mesh": "a.stl"}, {"name": "strut", "mesh":
  "b.stl"}]`, each mesh in its assembled position. Faces that touch can push on each other but not pull, and slide
  freely. Add `{"part": "bracket"}` to a selector's `all` list to pick nodes on one part. `"contact": {"clearance":
  0.2}` gives touching faces their real fit, and `"friction": "stick"` stops them sliding. Needs the Rust core.
  A part may carry its own `"build_axis"`, `"material"` (a name, or a dict of your own figures: see Materials) and `"print"`
  settings; whatever it leaves out comes from the case. The result lists each part's mass under `parts`.
- **A fixture** is a part that is there to load or hold the printed parts and is not being designed: a glass panel,
  a board, a pin. `"fixture": true` on a part leaves it out of `mass_g`, strength per gram, the strength check, hot
  spots, idle share and the add/remove regions; it is still solved and still pushes on its neighbours. The result
  lists it under `fixtures`.
- **A part that is not printed** (a board, a steel pin): give it `"material": {"isotropic": true, "E": 2500, "nu": 0.3,
  "rho": 0.65}` (MPa, g/cm3). It is solid and the same in every direction. No such materials ship: use the user's
  figures. It is a fixture unless the part says `"fixture": false`. With that and `"strength"` (MPa) in the dict, its
  largest principal tension is checked against that and shows as `in-layer`.
- **A gap that can close** (a clip, a slot): `"contact": {"reach": 2.0}` pairs faces up to 2 mm apart, in one part or
  between parts. Gaps thinner than one grid cell are not seen inside one part: the grid fuses them. Between two parts
  placed with their real clearance (a hook on a panel with 0.3 mm a side), give a `reach` of at least one grid cell:
  the run warns when it is smaller, because then only faces already touching are paired.
- **Slicing (the default)**: when a slicer is found, every run slices the part for each build axis with the `print`
  settings and uses its G-code in place of the wall and infill estimate, so the test is of the real print.
  `"slice": false` in the case, or `layerwise run --no-slice`, uses the estimate instead: quicker, and the same on any
  machine. Each cell is as stiff as the share of it that is wall or skin plastic, the rest infill, so walls thinner than a
  cell still count; at the same `h` a sliced run still moves more with the grid than an unsliced one on some parts
  (8 cases at their own grids: first failure spread 6 to 16% across four grid shifts, against 3 to 13% unsliced), so measure it with `--grid-shift` before trusting a small gain.
  It turns the part so `build_axis` is up (its low end on the bed); selectors and results stay in mesh
  coordinates. The slicer is `$LAYERWISE_SLICER`, else `bambu-studio`, `orca-slicer` or `prusa-slicer` on PATH; with
  none it logs `not slicing` and uses the estimate. Sliced without skirt or brim, and with the slicer free to add
  supports where its own overhang check wants them: the part is still simulated on its own, and what the slicer added
  is reported. Other slicer settings go in by their own names: `"slice": {"sparse_infill_pattern": "gyroid"}`;
  `{"enable_support": "0"}` turns supports off. G-code is kept in `~/.cache/layerwise` (`$XDG_CACHE_HOME/layerwise`
  if that is set, or `$LAYERWISE_CACHE`), under a key made from the mesh as it lies on the bed and the settings. So a
  repeat run, another load on the same part or a second `--out` folder does not slice again: the log says `slicing`
  or `G-code from cache` for each orientation. Needs the Rust core. With `parts`, each
  printed part is sliced on its own, lying on its own bed with its own build axis and print settings; fixtures and
  parts that are not printed are left alone.
- **G-code you already have**: `"gcode": "plate_1.gcode"` (Bambu Studio, Orca or PrusaSlicer; the mesh as it sat on the
  plate, z up) replaces the wall and infill estimate with what the slicer made, and takes the mass from it. Stiffness
  then moves about a third as much with grid size. Needs the Rust core.
- **Bead direction** (with `slice` or `gcode` only): `"bead": true` makes each shell cell whose plastic runs one way
  (walls, mostly) stiff and strong along the bead and weaker across it; crossed skins stay as they were. The
  across-bead figures are assumptions (equal to the across-layer ones), so it is off by default: use it to see whether
  a design leans on plastic being pulled across its walls. Compare runs with the same setting.

## Reading the result

`results.json` is a list with one entry per build orientation. Each entry has:

- `print_time_min` and `support_mass_g` (sliced runs only): the slicer's own print time and the plastic it put into
  supports. The time is for the slicer's default speeds, not a particular printer's, so use it to compare
  orientations and designs. `compare` lists both.
- `needs_supports`: with `slice`, true when the slicer's supports weigh 5% of the part or more
  (`needs_supports_from: slicer`). Without it, from `overhang_area_mm2`, read off the
  grid: anything with nothing under it within 45 degrees, less spans up to `bridge_mm` (default 10) that have
  plastic at both ends. 5 mm2 or more sets the flag. The part is always simulated without supports. It is a flag,
  not a support plan, and it cannot see an overhang smaller than a grid cell. On nine example parts in three
  orientations each it agreed with Bambu Studio's own supports every time (validation/README.md).
- `unresolved_print_settings`: print settings thinner than one grid cell (walls, top or bottom skins). Without
  `slice`, a change to one of these may not show; `compare` warns when two runs differ in one.
- `slice_s`, `solve_s`, `total_s`: seconds this orientation spent in the slicer (0 when the G-code came from the
  cache or nothing was sliced), in the solver alone, and in all (reading the G-code, building the grid, the
  sensitivity sums and a `--grid-shift` or `--grid-spread` rerun included). With `load_cases` each is the sum over
  the cases.
- `first_failure_N` and `governs`: the headline pair, copied from `strength.median`.
- `sag_mm`: how far the loaded region moves along the load at `applied_load_N`. The model is linear, so it scales
  with load. It is the stiffness number: a change can leave strength alone and still make the part sag more.
- `strength.median.first_failure_N`: predicted static load at first failure. It is read at the 99.8th percentile of
  the checked elements, so a single sharp corner or grid step does not set the answer; `worst_element_N` is that
  single worst element, and `elements_past_failure_at_quoted_load` says how many are past the limit at the quoted load.
- `p25`, `p75`: the same with weak and strong layer adhesion. `tds` uses the filament maker's datasheet, the
  optimistic end. If all four match, in-layer strength governs and layer adhesion is not the limit.
- `strength.<level>.governs`: `between layers` means the layers are being pulled or sheared apart. Try another orientation first.
  `in-layer` means the plastic itself is the limit. Add section, move material away from the bend, or shorten the arm.
- `weakest_spot_N` and `weakest_spot_at_mm`: the load at which the weakest small place reaches its limit, from the
  failure index averaged over a ball two cells in radius. `first_failure_N` is a percentile over the whole part and
  cannot see a weak place only a few cells across; this can. When you thicken a hot spot, this is the number that
  should rise, and `compare` has a row for it. Use it at one grid size only: it rises as the grid is refined. The
  summary line prints it when it is under 0.8 of first failure.
- `first_failure_at`: where the headline comes from, up to three clusters of the elements at its percentile level
  with each one's share. Each hot spot says `sets_headline` (it lies in one of them) and carries its own `spot_N`.
  A hot spot with `sets_headline` false will not move first failure when you strengthen it; its `spot_N` will.
- `groups`: where each support and load landed: `nodes`, `area_mm2`, `centre_mm`, `box_mm` and `on_faces` (the sides
  of the part's bounding box it touches). Check a load's `box_mm` covers one face, not a slab through the part.
- `reactions_N`: the force each support, spring and displacement load puts on the part at the applied load. Scale it to the failure load to see
  what each screw has to hold.
- `sustained_load_N`: one third of the static figure, a rule of thumb for loads left on. Plastic creeps.
- `buckling_N` below about twice the first-failure load means a member is too slender.
- `hot_spots`: up to five places working hardest, with position, part and whether layers or plastic govern there. Put
  material here, or take load away from here.
- `idle_share_of_shell`: the share of solid plastic working at under a tenth of the peak. High means mass to remove.
- `smooth_score_N`: a strength score averaged over the whole part. It moves smoothly with small design changes where
  `first_failure_N` can jump, so use it to tell whether a small change helped. It is not a failure load.
- `sensitivity`: where to change the part next, on a coarse grid of blocks (about `block_mm`, a sixth of the longest
  side unless the case sets it; each axis is cut into whole equal blocks, so the result lists three sizes). `add` lists the regions where a gram buys the most: each has its box in mesh coordinates,
  part, plastic mass, share of the strain energy, `energy_per_mass` (1 = the part's average) and `peak_utilisation`
  (1 = at the limit at the first-failure load). `remove` lists regions under a quarter on both that hold no support
  or load: thin or hollow these. The maps draw both, and `sensitivity_build_<axis>.json` has every block. The sums are
  made twice, the second time with the blocks moved half a block; a region only one of the two finds is listed under
  `unstable`, not as advice. The place is firm; the box edges and the energy share still depend on the blocks. Plastic in
  neither list is doing average work: adding there costs mass for little, cutting there costs strength.
- `grid_shift`: only after `layerwise run case.json --grid-shift`, which runs the case again at the same `h` with the
  grid moved a quarter of a cell and records how far each number moved, as a fraction (the run also prints them
  under each orientation's summary line, as percentages). This is the noise that matters
  when two designs are compared at one `h`, and `layerwise compare` uses it first. Run it once on the first version
  of a design, or give `compare` the two case files and it does. Measure it: do not assume it. On eleven example
  cases first failure moved 1 to 16% (4% at the middle), and the two worst were parts held or loaded on a thin band
  of nodes, whose size changes as the grid moves. A sliced run can be shifted too and can move more (the sliced
  L-bracket on its side: 23%), because which cells count as wall depends on where the grid falls. Without a measured
  figure `compare` says "not judged" for the grid's numbers and gives no verdict on them. Not for a sliced assembly.
- `grid_spread`: only after `--grid-spread`, which runs the case again on a grid 1.25 times coarser. It is the noise
  between two grid sizes, a cautious floor that `compare` uses when there is no `grid_shift`.
- How `compare` judges mass: from G-code (`mass_source: gcode` on both) it is exact to 0.5%. From the grid at one
  `h`, B is called lighter when both its grid mass and its CAD volume went down, whatever the noise figure says, and
  "lighter with strength within noise" is reported as better per gram.
- `contact`: how many face pairs ended up touching, and the force across them.

The numbers are for ranking designs and finding the next change, not for rating a part. Change one thing, rerun at
the same `h`, and compare.

## Materials

`layerwise materials list` shows what works on this machine, and `layerwise materials show PLA` every figure with
its source. Each result carries `material_source`. There are three levels, best first:

1. **The user's own figures**: `"material": {...}` in the case, all eight of the first rows below, or
   `{"base": "PETG", "Xt": 50, "rho": 1.27}`: that family's figures with the ones given put in their place (a
   datasheet gives two or three, not eight). Only the figures given change: `Zt` and `S` stay the family's and do
   not follow a new `Xt`. `material_source` then names the family and the figures replaced.

   | key | unit | what it is |
   |---|---|---|
   | `Ep` | MPa | stiffness in the layer (a datasheet's X-Y bending modulus) |
   | `Ez` | MPa | stiffness across the layers (Z bending modulus) |
   | `nu` | none | Poisson's ratio; 0.38 if unknown |
   | `Gz_factor` | none | shear stiffness between layers, as a share of `Ez / (2 (1 + nu))`; 0.85 if unknown |
   | `Xt` | MPa | tensile strength in the layer (X-Y tensile) |
   | `Zt` | MPa | tensile strength across the layers, as printed (well under a datasheet's Z tensile) |
   | `S` | MPa | shear strength between layers |
   | `rho` | g/cm3 | density, as a datasheet gives it (PETG is 1.25, not 0.00125) |
   | `Ey`, `Yt`, `Sy` | MPa | optional, used only with `"bead": true`: stiffness, tensile and shear strength between neighbouring beads in one layer. Left out, they are `Ez`, `Zt`, `S` |

   Both kinds of dict take density in g/cm3. A printed-material `rho` under 0.02 is read as g/mm3, the unit before
   this table existed, and the run log says so. `materials show` prints each figure with its unit.
2. **Measured layer adhesion.** PETG ships: its layer figures are family medians from MyTechFun's tests
   (mytechfun.com), used with his credit. His full results table covers the other families and is for his Patreon
   supporters: the user gets the workbook from https://www.patreon.com/mytechfun and runs
   `layerwise materials import <workbook.xlsx>`. It stays on their machine. Never commit it or anything built from it.
3. **Datasheet figures**, for a family with no measured figures here (PLA, PLA-CF, PETG-CF, ABS, ASA, PC and PAHT-CF
   on Bambu Lab's sheets, PCTG on Essentium's, NYLON on Polymaker's PolyMide CoPA; the nylon figures are for dry
   plastic, and wet nylon is far softer and weaker). Stiffness and in-layer
   strength are the maker's sheet. A sheet's across-layer strength is for ideal coupons, so it is marked down by as
   much as PETG prints fall short of PETG's own sheet, and the layer shear ratio is PETG's: both assumptions, and
   `materials show` says so. The run log says when a case is on datasheet figures.

Do not compare a datasheet run with a measured one as if they were alike: `compare` warns when the two differ.

## What to say, and what not to

These are predictions from a linear simulation. Nothing here is a load rating. Say "predicted", give the range, and
say what was assumed.

**The fixings are not checked.** The plastic around each screw is excluded, so the tool cannot see a screw head
pulling through the part, the hole crushing, or the screw coming out of the wall. For a wall bracket that is often
what fails first. Report `reactions_N` scaled to the failure load and say the fixing has to be checked separately.

The model does not cover fatigue, impact, heat or a bad print. For anything where failure could hurt someone, print
it and test it.
