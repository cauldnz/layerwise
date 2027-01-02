# Reading results.json

`results.json` is a list with one entry per build orientation. Each entry has:

- `mass_g` and `strength_to_weight_N_per_g` are `null` when a printed part's material has no density, and `mass_note` says which.
  Add `"rho"` (g/cm3) to the material to get them. Strength and sag don't depend on it.
- `print_time_min` and `support_mass_g` (sliced runs only): the slicer's own print time and the plastic it put into
  supports. The time is for the slicer's default speeds, not a particular printer's, so use it to compare
  orientations and designs. `compare` lists both.
- `needs_supports`: on a sliced run, true when the slicer's supports weigh at least 5% of the part,
  with a 0.02 g minimum
  (`needs_supports_from: slicer`). Unsliced, from `overhang_area_mm2`, read off the
  grid: anything with nothing below it or in the eight neighbouring columns, less spans up to `bridge_mm` (default 10) that have
  plastic at both ends. 5 mm2 or more sets the flag. The part is always simulated without supports. It is a flag,
  not a support plan, and it cannot see an overhang smaller than a grid cell. On nine example parts in three
  orientations each it agreed with Bambu Studio's own supports every time (validation/README.md).
- `unresolved_print_settings`: print settings thinner than one grid cell (walls, top or bottom skins). On an
  unsliced run a change to one of these may not show; `compare` warns when two runs differ in one.
- `thinnest_section`: the thinnest section of the printed part with the fewest cells across it (`part`, `mm`, `at_mm`, `cells`), measured as
  `layerwise inspect` does. The run warns at three cells or fewer ([case-file.md](case-file.md), `h`).
- `slice_s`, `solve_s`, `total_s`: seconds this orientation spent in the slicer (0 when the G-code came from the
  cache or nothing was sliced), in the solver alone, and in all (reading the G-code, building the grid, the
  sensitivity sums and a `--grid-shift` or `--grid-spread` rerun included). With `load_cases` each is the sum over
  the cases.
- `first_failure_N` and `governs`: the headline pair, copied from `strength.median`. This is a percentile
  screening load, not a guarantee that every cell remains below its limit or a load at the literal first
  failed cell.
- `sag_mm` is the mean absolute displacement of loaded nodes along the resultant load direction
  at `applied_load_N`. Compare at the same working load.
- `local_infill` (sliced runs only): the lowest, mean and highest density of the sparse infill round any cell that is mostly infill
  (1 is solid), per part in an assembly. `print.infill` is the average outside any solid or modifier zone.
- `modifiers`: each modifier's name, the parts it covers, its print settings, how many cells it covers, and whether
  it was `applied` by the slicer or on the estimate.
- `scaling_warning` flags contact pairs with an initial gap. Solve at each load of interest.
  A gap can close and change the stiffness, invalidating extrapolated loads and reactions.
  `compare` withholds strength and buckling verdicts for flagged cases and compares sag only at equal loads.
- `heat_warning`: only when the case gives `service_temp_C` and it is within 10 C of the material's heat limit, above
  it, or there is no limit to check it against.
- `rotation_deg` and `rotation_deg_at_failure`: the furthest any place in the printed part turns, at the applied load and
  scaled to the first-failure load. A fixture doesn't count. Each figure is averaged over a ball two cells in radius.
- `large_deflection`: present when either of those is past 20 degrees, with a sentence saying which number is rough.
  Past the limit at the applied load, the sag is rough, and so is a failure load at or above it. Past it only at the
  failure load, the sag stands and the failure load is rough. With `load_cases` it names the case that bends most. The run prints it under the summary line.
  `compare` repeats it as a note and keeps its verdicts: a frame shaped like the strut bracket is 7% out at 40 degrees,
  and the brace adds 45%.
  [How it works](how-it-works.md#when-a-result-can-be-scaled) has the figures behind the limit.
- `strength.median.first_failure_N` is an estimate based on the checked cells. The solver takes
  the 99.8th percentile of positive failure indices separately for in-layer and between-layer failure.
  It divides the applied load by the larger percentile. `worst_element_N` uses the highest individual
  index. `elements_past_failure_at_quoted_load` counts cells already above their limit.
- `p25` and `p75` vary assumed layer adhesion. They don't give a confidence interval for a print.
  `tds` uses datasheet tensile strength where available. A fully specified custom material can give
  identical results at every level. Check `governs` to identify the limiting mode.
- `strength.<level>.governs`: `between layers` means the layers are being pulled or sheared apart. Try another orientation first.
  `in-layer` means the plastic itself is the limit. Try a thicker section at the bend or a shorter arm.
- `weakest_spot_N` and `weakest_spot_at_mm` identify a local weakness that the percentile may miss.
  The solver averages each index over checked cells within `min(2*h, 1.5 mm)`. Compare at the same
  grid size. The summary flags a spot below 80% of the headline load.
- `first_failure_at`: where the headline comes from, up to three clusters of the elements at its percentile level
  with each one's share. Each hot spot says `sets_headline` (it lies in one of them) and carries its own `spot_N`.
  After changing a hot spot, check both its local result and the overall result.
- `groups`: where each support and load landed: `nodes`, `area_mm2`, `centre_mm`, `box_mm` and `on_faces` (the sides
  of the part's bounding box it touches). Check a load's `box_mm` covers one face, not a slab through the part.
- `reactions_N`: the force each support, spring and displacement load puts on the part at the applied load. Check each fixing at the working load.
  Forces between parts in contact are left out, so a held fixture shows what its own support carries. `balance_check` is what is left
  when the supports are added to the load: it should be zero.
- Older files included `sustained_load_N` (static load divided by three). This field has been removed. The solver has no creep model.
- `buckling_N` estimates elastic buckling with the solved contact patch held fixed. A value below twice the failure estimate warrants a closer look. That threshold is a screening rule.
- `hot_spots`: up to five places working hardest, with position, part and whether layers or plastic govern there. Put
  material here, or take load away from here.
- `idle_share_of_shell`: the share of solid plastic working at below a tenth of the 99.8th percentile of the checked failure indices. Check other loads and functional requirements before removing material.
- `smooth_score_N`: a strength score averaged over the whole part. It moves smoothly with small design changes where
  `first_failure_N` can jump, so use it to tell whether a small change helped. It is not a failure load.
- `sensitivity`: where to change the part next, on a coarse grid of blocks (about `block_mm`, a sixth of the longest
  side unless the case sets it; each axis is cut into whole equal blocks, so the result lists three sizes). `add` lists candidates for reinforcement. Each has its box in mesh coordinates,
  part, plastic mass, share of the strain energy, `energy_per_mass` (1 = the part's average) and `peak_utilisation`
  (1 = at the limit at the first-failure load). `remove` lists regions under a quarter on both that hold no support
  or load: thin or hollow these. The maps draw both, and `sensitivity_build_<axis>.json` has every block. The sums are
  made twice, the second time with the blocks moved half a block; a region only one of the two finds is listed under
  `unstable`, not as advice. The box boundaries and energy fractions can still change substantially.
  Check a proposed edit by rerunning the model.
- `grid_shift`: only after `layerwise run case.json --grid-shift`, which runs the case three more times at the same `h`
  with the grid moved a quarter, a half and three quarters of a cell, and records how far each number spread across the
  four runs, as a fraction (the run also prints them under each orientation's summary line, as percentages). This is
  the noise that matters when two designs are compared at one `h`, and `layerwise compare` uses it first. Run it once on
  the first version of a design, or give `compare` the two case files and it does. It takes three times as long again.
  The part's outline on the grid is what moves: a 12.8 mm hook is 17 or 18 cells of 0.75 mm depending on where the grid
  starts, and its stiffness follows. On the bungee hook, tyre lever and wall hook, unsliced, first failure spread 13%, 17% and 11%.
  One rerun a quarter cell away, which is what this did before 26 December 2026, can read low: 4% on the wall hook. Without a measured figure `compare` says "not judged" for the grid's numbers and gives no verdict on them.
  Not yet for a sliced assembly: use `--grid-spread` there.
- `grid_spread`: only after `--grid-spread`, which runs the case again on a grid 1.25 times coarser. It is the noise
  between two grid sizes, an alternative estimate that `compare` uses when there is no `grid_shift`.
- How `compare` judges mass: from G-code (`mass_source: gcode` on both) the comparison uses a 0.5% tolerance. From the grid at one
  `h`, B is called lighter when its grid mass falls and its CAD volume drops by more than 0.05%, and
  "lighter with strength within noise" is reported as better per gram.
- `contact`: how many face pairs ended up touching, and the force across them.

When comparing case files, `compare` checks the case, mesh files and any supplied G-code against cached
inputs in `results/<case name>/`. It can't detect changes to an installed slicer, material database or solver.
Rerun explicitly into separate directories after changing those. Passing two results files compares them as saved.

Above each table `compare` prints what differs between the two setups. When nothing differs it prints nothing extra.

- `What changed from A to B` lists print settings, material, parts, modifiers, the source of the mass, and changes in
  the size of the load. These are often the point of the comparison. Sag is scaled to A's load, so a different load size
  alone is fair to compare, except with a gap in the contact, where it is a warning.
- `WARNING: A and B are not held and loaded the same way` lists a support or load found in one run only, a support of
  another kind or holding other axes, a load that acts another way or on another face, and a patch that moved or changed
  size. The verdicts still follow, but they may describe the setup and not the design. When the governing load case
  differs, the warning says so.

A patch counts as moved when it shifts more than two grid cells and more than 5% of the distance from support to load.
A shift between the two limits is only listed. Shifts are measured between supports and loads, so a mesh exported from
another origin, or turned by a quarter or half turn, does not warn when the saved mesh bounds show it. When they cannot,
the warning says which turn would explain the difference. A turn that puts another side of the part on the bed
warns. A wider wall face, a thicker plate round a screw, or a shelf that lifts its load does not. A longer arm in a
named case does, because the load moves out with it: the longer lever is a harder question, which may be intended. A
patch counts as resized when its area at least doubles or halves and a side changes by more than two and a half cells.

The check reads `results.json` only. It cannot see contact settings, `exclude_radius`, print settings given to one part of an
assembly, or the figures inside a custom material, because the results do not carry them. A field missing from an older file
is skipped, and a note says when supports and loads could not be checked. With several load cases, only the governing case's
supports and loads are compared.

`compare` also writes `compare_build_<axis>.html` for each orientation the two runs share, into B's results folder or `--out DIR`.
It is the two runs' 3D views side by side with one camera: turn, zoom, recolour or cut either and the other follows. The buttons
along the top take both to the whole part, a hot spot or the weakest spot of either run, so the place a verdict is about can be
checked in both. With several load cases each side shows its governing one. One file, opens offline; on a phone the panes stack.
If grid sensitivity is missing, rerun the baseline with `--grid-shift` (or `--grid-spread` for sliced assemblies).

## The pictures

**`setup.png`** (written by every run, and by `--dry-run` alone) shows where each support and load landed, before
anything is solved. Each group has its own colour and name. Fixed supports are squares. Push-only supports are crosses,
with an arrow for the way they push. Springs are diamonds. Each force is an arrow with its head at the centre of the
patch it is spread over, its newtons written beside the part on a thin line. Filled marks are on the near side of the
part, hollow ones on the far side. A mark drawn as an outline round another is a second group on the same nodes, such
as a sliding stop on a push-only seat. A `keep` region is a grey outline. A load on the wrong face, an
underside or a side face, shows up here. The pictures are drawn with the largest load pointing down the page. A view that
would show it pointing up is turned half a turn, and its title says so; the axis numbers then run the other way.

**`map_build_<axis>.png`** colours the part by how hard it is working, one panel for along the layers and one for
between them. Each entry in `hot_spots` is ringed and numbered, on the panel for the way it fails, and listed under the
picture with its `spot_N` and whether it sets first failure. Spots one behind another in the view share a ring. A
diamond marks `weakest_spot_at_mm`. Boxes tagged `add` are where to add plastic, `remove` where plastic is doing little.
Check the red is where the part is thin or the layers are being pulled apart, not at a support.

**`view_build_<axis>.html`** is the same result in 3D, in one HTML file. Drag to turn it, pinch
or scroll to zoom, and use the slider to cut it open along x, y or z. It carries the same marks, including
`keep` regions, with each support's force at the first-failure load. Share it when someone wants to inspect the result.

## When a run stops

A key the case, selector or material dict does not know, a value it cannot use, or a mesh that is not there stops the run with one line on
stderr starting `layerwise:`, saying which field, what it got and what it takes, and exit code 1. `--debug` adds the
Python traceback. A second run into the same results folder overwrites the first.
