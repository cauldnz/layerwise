# The case file

Everything a case file can say, and what each key does. [SKILL.md](../SKILL.md) has the short version.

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
  listing can differ, so check). Infill is modelled by density only, not pattern; a sliced run reads the density from place to place.
- `h`: grid size in mm. Use at least 6 cells across the thinnest loaded member. The numbers move a few percent either way
  with grid size, and not always downwards as the grid gets finer, so compare designs at the same `h`.
  The model uses linear Hex8 elements, which are too stiff in bending when few of them span the member: a plain
  cantilever's sag comes out 35% low with one cell across it, 13% with two, 4% with four and 2% with six
  ([validation](../validation/README.md)). A face that falls between grid lines costs more, up to 25% either way at four
  cells and 17% at six, so pick an `h` that divides the thickness. Use `--grid-shift` to check grid placement
  and `--grid-spread` to check grid size. One solve takes about a second per 13,000
  elements with the core on two threads, and per 850 without it.
- Where to get `h`: `layerwise inspect` measures the part and reports
  - `thinnest_section`: the thickness (`mm`), a place that has it (`at_mm`) and the direction it is measured along (`across`).
    It is the wall, flange or bar thickness that 5% of the surface is at or under, counting only surface with a parallel
    face opposite, so fillets, chamfers, sharp tips and small text do not set it. `detail` is the same at 1%, given when
    thinner. A smaller throat than that is not reported, and neither is a narrow slot or gap.
  - `suggested_h`: puts six cells across that section, or as many whole cells as 100,000 elements allow, and is never above
    2 mm. `suggested_h_gives` has the cells, elements and rough seconds for one solve. Before 26 December 2026 it was the
    longest side over 110.
  - `h_for_six_cells`: what six cells would cost. `h_warning` appears when the suggestion falls short of six.

  Inspect does not know where the load goes. If it passes through the `detail`, or a thinner place, set `h` from that. A
  run and a dry run warn when the thinnest section of a printed part gets three cells or fewer.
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
  Use the working load. A 100 N reference works for proportional loading with small deflections and no initial gap.
- **A set displacement in place of a force** (press fit, snap fit, crush rib): `{"displacement": [0, 0.3, null],
  "where": ...}` in `loads` moves that region 0.3 mm along y, holds it in x and leaves z free. The result's
  `displacement` gives `force_N`, the force it takes, and `first_failure_mm`, how far it can be moved before the
  plastic first fails. With no force in the case, `applied_load_N` and `first_failure_N` are the force of the largest
  displacement load. The extrapolation scales all loads together. It is unreliable across a closing gap.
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
  warns when the peak is above 1.2 and beside a push-only support, and modelling the other body as a fixture part with contact gives a second estimate.
- `"buckling": true` adds the load at which a thin member bows out.
- `"service_temp_C": 45` is the temperature the part works at. The run warns when that is above the material's heat
  limit or within 10 C under it (`heat_warning` in the results). The limit is `heat_limit_C` where the family has measured
  figures (PETG as shipped: 66 C), else the datasheet's heat deflection temperature at 1.8 MPa. With neither, as for
  PC as shipped or a material given only by the case's own figures, the run says it was not checked. The 10 C is a rule of thumb.
  The key changes no other number: strength and sag stay room-temperature figures.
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
  freely: only a weak sideways tie, a thousandth of the softer part's stiffness, stops a loose part drifting. Add `{"part": "bracket"}` to a selector's `all` list to pick nodes on one part. `"contact": {"clearance":
  0.2}` gives touching faces their real fit, and `"friction": "stick"` stops them sliding. Needs the Rust core.
  A part may carry its own `"build_axis"`, `"material"` (a name, or a dict of the case's own figures: see Materials) and `"print"`
  settings; whatever it leaves out comes from the case. The result lists each part's mass under `parts`.
- **A fixture** is a part that is there to load or hold the printed parts and is not being designed: a glass panel,
  a board, a pin. `"fixture": true` on a part leaves it out of `mass_g`, strength per gram, the strength check, hot
  spots, idle share and the add/remove regions; it is still solved and still pushes on its neighbours. The result
  lists it under `fixtures`. Hold it wherever suits, the faces in contact included.
- **A part that is not printed** (a board, a steel pin): give it `"material": {"isotropic": true, "E": 2500, "nu": 0.3,
  "rho": 0.65}` (MPa, g/cm3). It is solid and the same in every direction. No such materials ship: use the user's
  figures. It is a fixture unless the part says `"fixture": false`. With that and `"strength"` (MPa) in the dict, its
  largest principal tension is checked against that and shows as `in-layer`.
- **A gap that can close** (a clip, a slot): `"contact": {"reach": 2.0}` pairs faces up to 2 mm apart, in one part or
  between parts. Gaps near one grid cell wide may be missed or retained inside one part, depending on grid placement.
  Between two parts
  placed with their real clearance (a hook on a panel with 0.3 mm a side), give a `reach` of at least one grid cell:
  the run warns when it is smaller, because then only faces already touching are paired.
- **Slicing (the default when all prerequisites are present)**: with the Rust core and a slicer, a normal run slices the part for each build axis with the `print`
  settings and uses its G-code in place of the wall and infill estimate, to estimate the shell distribution and infill density.
  `"slice": false` in the case, or `layerwise run --no-slice`, uses the estimate instead: quicker, and the same on any
  machine. Each cell is as stiff as the share of it that is wall or skin plastic, the rest infill at the density the G-code has round it, so walls thinner than a
  cell still count; at the same `h` a sliced run still moves more with the grid than an unsliced one on some parts
  (8 cases at their own grids: first failure spread 6 to 16% across four grid shifts, against 3 to 13% unsliced), so measure it with `--grid-shift` before trusting a small gain.
  It turns the part so `build_axis` is up (its low end on the bed); selectors and results stay in mesh
  coordinates. The slicer is `$LAYERWISE_SLICER`, else `bambu-studio`, `orca-slicer`, `snapmaker-orca` or `prusa-slicer` on PATH; with
  none it logs `not slicing` and uses the estimate. Sliced without skirt or brim, and with the slicer free to add
  supports where its own overhang check wants them: the part is still simulated on its own, and what the slicer added
  is reported. Other slicer settings go in by their own names: `"slice": {"sparse_infill_pattern": "gyroid"}`
  in Bambu Studio and Orca, `"slice": {"fill_pattern": "gyroid"}` in PrusaSlicer. `{"enable_support": "0"}` turns
  supports off in the first two, `{"support_material": false}` in PrusaSlicer. At `"infill": 1.0` PrusaSlicer gets
  `fill_pattern` `rectilinear` unless the case names a pattern, because its default one refuses 100%.
  G-code is kept in `~/.cache/layerwise` (`$XDG_CACHE_HOME/layerwise` if that is set, or `$LAYERWISE_CACHE`), under a key made from the mesh as it lies on the bed and the settings. So a
  repeat run, another load on the same part or a second `--out` folder does not slice again: the log says `slicing`
  or `G-code from cache` for each orientation. Needs the Rust core. With `parts`, each
  printed part is sliced on its own, lying on its own bed with its own build axis and print settings; fixtures and
  parts that are not printed are left alone.
- **Modifiers**: a box or cylinder that prints with its own settings, as a modifier volume does in Bambu Studio or
  Orca. The usual one is more walls and solid infill round a screw hole, which costs a fraction of a gram and stops
  the plate splitting round the screw:

  ```json
  "modifiers": [{"name": "round the screw", "part": "plate",
                 "cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7, "from": 0, "to": 4},
                 "print": {"walls": 6, "infill": 1.0}}]
  ```

  `cylinder` takes axis, center, radius, and optionally from and to along the axis (default: the part's own
  extent). `box` takes min and max. `print` takes walls, infill, top, bottom and pattern; anything left out is the part's own
  setting. `pattern` is the slicer's own name for the infill pattern, such as `"cubic"`, `"gyroid"` or `"zig-zag"`, and applies to
  sliced runs. Adaptive cubic, support cubic and lightning are laid out for the whole part at once, so when the part uses one
  of them, a zone with its own density is sliced in cubic, or in zig-zag when it is solid, and the log says so. `part` names one part of an assembly; without it the modifier covers every printed part it overlaps. On a
  sliced run the modifier goes to the slicer as a real modifier volume, and the G-code shows what it made. That needs
  Bambu Studio or Orca: PrusaSlicer's command line has no way in for one, so the run stops and says so. Without a
  slicer, the estimate gives the cells inside the modifier its walls and infill. The setup picture outlines each
  modifier, and `results.json` lists them under `modifiers`. On a sliced run each
  zone has the infill density the G-code gives it, right up to its edge, and a zone filled solid is as stiff as solid
  plastic and checked for failure. [examples/screw_plate](../examples/screw_plate/) is the worked example.
- **G-code already sliced**: `"gcode": "plate_1.gcode"` (Bambu Studio, Orca or PrusaSlicer; the mesh as it sat on the
  plate, z up) replaces the wall and infill estimate with what the slicer made, and takes the mass from it. This fixes the orientation to z up. Needs the Rust core.
- **Bead direction** (with `slice` or `gcode` only): `"bead": true` makes each shell cell whose plastic runs one way
  (walls, mostly) stiff and strong along the bead and weaker across it; crossed skins stay as they were. The
  across-bead figures are assumptions (equal to the across-layer ones), so it is off by default: use it to see whether
  a design leans on plastic being pulled across its walls. Compare runs with the same setting.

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
write the selectors by hand as above. [load-cases.md](load-cases.md) has the reasoning and the weak points.
