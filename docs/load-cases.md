# Load cases: which ones, and why

A `load_case` block in a case file stands for the supports and loads of a common kind of part
(`layerwise/library.py`; `layerwise expand case.json` shows what it becomes). This page records how the twelve were chosen.

## What people print

MakerWorld search, sorted by downloads, 20 December 2026. "10th" is the download count of the tenth most downloaded
result, a rough measure of how deep the demand runs. Search matches loosely (the top "handle" is a scraper grip), so
read these as orders of magnitude.

| Search | 10th | | Search | 10th |
|---|---|---|---|---|
| handle | 55,000 | | pulley | 1,900 |
| phone stand | 49,000 | | furniture feet | 2,400 |
| clamp | 45,000 | | hose clip | 4,600 |
| spool holder, tool holder | 44,000 | | monitor riser | 6,700 |
| s hook | 34,000 | | knob | 6,800 |
| cable clip, bag clip | 31,000 | | shelf bracket | 9,100 |
| wall hook | 28,000 | | lever | 9,900 |
| hinge | 25,000 | | pegboard hook | 10,000 |
| headphone hanger | 18,000 | | carabiner, wrench | 12,000 |

## The twelve

Ten came from the search above. The two hooks, `j_hook` and `over_edge_hook`, were added later: hooks are common, and
the supports for a hook are fiddly to write by hand.

Each is something the solver can already do: a static load, screws held, a wall that pushes but cannot pull, and
buckling. Contact between parts and gaps that close are set in the case's `contact` block as before and work with any
load case.

| `type` | Stands for | Held | Loaded |
|---|---|---|---|
| `shelf_bracket` | shelf and corner brackets | screws in the wall face, wall pushes back | down on the top face, all of it or 10 mm around `at` |
| `wall_hook` | coat, towel, tool and pegboard hooks | same | hung at one distance from the wall |
| `cantilever_arm` | spool holders, headphone hangers, rails | same | spread along the arm |
| `pull_handle` | drawer and door handles | screws in the base, door pushes back | pulled away at the middle of the grip |
| `tension_link` | carabiners, S-hooks, chain links, straps | one end | pulled at the other end |
| `clip` | cable, hose and bag clips, clamps, snap fits | one jaw tip | the other jaw tip, opened or squeezed shut |
| `foot` | risers, furniture feet, stands | the floor face | pressed on the opposite face, buckling on |
| `lug` | pulley brackets, hinge leaves, eyes | screws in the base | pulled through the pin hole |
| `lever` | wrenches, cranks, tyre levers, knob wings | the hub hole, or one end in the hand | pushed sideways at the far end |
| `beam` | hanger bars, bridges, shelves between supports | both ends | pressed at mid-span |
| `j_hook` | S hooks, bungee and strap hooks, anything hung on a bar or rail | the inside of the bend, on the bar | pulled away from the bar at the other end |
| `over_edge_hook` | shower-screen and over-door hooks, shelf-edge and cubicle hangers | the panel: its edge and both faces, pushing only | on the cradle, straight down or tugged outwards |

## Left out

- **Hinges and print-in-place joints.** The top results are fidget toys, and a real hinge fails at a pin clearance
  thinner than a sensible grid. `lug` covers one leaf.
- **Phone and tablet stands.** Popular, but the load is a few newtons. Nobody needs a strength number.
- **Threads, knobs turned by hand, gears.** Torque through a thread or tooth is local contact the grid cannot resolve.
- **Anything flexible** (TPU straps, living hinges): large deflections, outside a linear model.

## Known weak points

- A screw is found only if its hole is round, opens on a bounding face and is under 16 mm across. If none is found
  the error lists the faces that do have holes. `"fixing": "face"` bonds the whole face.
- Loads go on a slice of the part's surface, not on the exact contact patch. Plastic within `exclude_radius` of a
  loaded surface is not checked, so keep `cantilever_arm`'s `from` beyond the root of the arm.
- `foot` bonds the floor face, so a foot that would rock or lift is not seen.
- `clip` splits the jaws at the middle of the part unless `split` says where the slot is.
- `lug` and `beam` have run only on test blocks, not on a published model yet.
- `j_hook` and `over_edge_hook` do not find their own geometry. Take it from `layerwise inspect`, which reports it
  under `profile`. Each slot gives `faces` (use as `panel`), `seat` and which way it `opens`; each bend gives its `center`
  and `radius`, where `j_hook`'s bar sits (give the real bar's radius if it is thinner). They are read from the
  section at mid-thickness along the part's thinnest axis, so a slot at an angle, or one that does not reach
  mid-thickness, is not found: take those from the CAD. Check them with `--dry-run`. `examples/bungee_hook`
  and `examples/shower_hook` are worked cases, with `keep` on the parts the load does not show.
- `j_hook` holds the bar seat rigidly, so a hook that would open and slide off the bar is not seen.
- `over_edge_hook` is one direction per load case. Put it in `load_cases` twice, straight down and with `"tug": 45`:
  the tug usually governs, because the hook pivots on the panel's edge. The panel is rigid and frictionless.
