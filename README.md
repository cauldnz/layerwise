# layerwise

AI-built slop on MakerWorld is a mild annoyance when it's dragons and fidget toys. When it's a shelf bracket, something
that holds weight over somebody's head, it's more of a worry. I found one listed as "strong" that any engineer would
look at twice, and its print profile laid it on the plate so the load goes straight across the layer lines, about the
weakest way you can print a bracket.

If an agent designs a bracket, I'd like it to be able to try it on its side, put a brace on it
and tell me how much difference either change made. That's what I built layerwise for.
It uses the print orientation, walls, skins and infill to estimate how far the part bends and where it might break.

![The L-bracket standing on one leg. Red is near failure: the layers in the upright leg are being pulled apart.](docs/images/l_bracket_3d.png)

## Try the bracket

Download the [ZIP](https://github.com/cauldnz/layerwise/archive/refs/heads/main.zip) and unpack it, or clone the repo.
You need Python 3.10 or later. In the folder with `pyproject.toml`:

```sh
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate.bat
python -m pip install -e .
python examples/l_bracket/make_stl.py
layerwise run examples/l_bracket/case.json --no-slice
```

That hangs 100 N, about 10 kg, from the shelf hole of a 60 mm bracket and prints one line for each way up:

```
build x (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 111.5 N (89.7-126.5), between layers, 6.8 N/g, sag 10.2209 mm at 100.0 N
build y: 18.87 g, first failure 224.6 N (224.6-224.6), in-layer, 11.9 N/g, sag 8.0491 mm at 100.0 N
build z (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 100.6 N (81.0-114.1), between layers, 6.1 N/g, sag 9.8792 mm at 100.0 N
```

The letter is the axis pointing up off the bed. On its side (y) the bracket takes about twice the load of
either upright print, where the load pulls the layers apart. The numbers in brackets are the same sum with
weaker and stronger layer bonding. On its side they don't move, because the plastic gives way along the
layers, not between them.

Look at the sag too. Even on its side this little bracket bends 8 mm in the model. That's a lot for a
calculation that assumes small movements, so I wouldn't lean on the exact figures. Open
`examples/l_bracket/results/view_build_y.html` to see where it's working hardest.

`--no-slice` estimates the walls and infill. For a closer look, install Rust, run
`(cd core && cargo build --release)` in a shell such as Bash, put Bambu Studio, OrcaSlicer or PrusaSlicer
on your PATH and leave off `--no-slice`. With Bambu Studio the estimates above came out at 108, 214 and 97 N.
The solver reads the toolpaths but still treats sparse infill as a region of reduced stiffness.

### What does a brace buy you?

The [strut example](examples/strut_bracket/) has the holes further out and two stops for a loose diagonal brace.
Compare that bracket with and without the brace, keeping the holes and stops the same. You'll need the Rust core
for contact between parts.

```sh
python examples/strut_bracket/make_stl.py
layerwise run examples/strut_bracket/case_no_strut.json --no-slice --grid-shift --out bare
layerwise run examples/strut_bracket/case.json --no-slice --out braced
layerwise compare bare/results.json braced/results.json
```

| PETG, y up, 1 mm grid | Mass | Sag at 100 N | Predicted failure |
|---|---:|---:|---:|
| Without brace | 19.50 g | 16.2 mm | 184 N |
| With brace | 23.15 g | 3.7 mm | 253 N |

For another 3.65 g the brace cuts the calculated sag by about three quarters. The unbraced deflection
is well outside what I'd trust this model to predict accurately. That's the version I'd test first.

`compare` also writes the two runs side by side in 3D. Turn one and the other follows:

![The bracket without and with its brace, side by side in 3D on one camera.](docs/images/strut_compare_3d.png)

### Reading the map

Back on the first L-bracket, printed standing up. The right-hand panel is how close the layers are to
pulling apart. It goes red up the wall side of the upright leg, above the screw, where the shelf is trying
to lever the bracket off the wall:

![Stress map of the L-bracket printed standing up. Left: along the layers. Right: between them.](docs/images/l_bracket_map.png)

The numbered rings are hot spots, the diamond is the weakest small place, and the boxes are where to try
adding or removing plastic. Every solved run also writes a 3D version you can open in a browser, turn round and
cut open. Here's one of my bungee hooks:

![A bungee hook in the 3D view, with the pull, a hot spot and a box where plastic would help.](docs/images/bungee_hook_3d.png)

## With an agent

Hand your agent [SKILL.md](SKILL.md). It's short and points into [docs/](docs/) for the rest. The loop is:
look at the mesh with `layerwise inspect`, write a case saying how the part is held and loaded, check it
with `--dry-run`, run it, change one thing, run `layerwise compare`. Look at the picture before solving.
It's easy to put the load on the underside of a shelf by accident.

![Where the screw, the wall and the load landed on the L-bracket.](docs/images/l_bracket_setup.png)

## What it actually does

The solver divides the part into small cubes and works out how far their corners move under load.
That's finite element analysis (FEA). The cubes near the outside usually represent solid walls or skins.
Most of the ones inside represent infill. Each cube has a print direction, so we can check whether
the layers are likely to pull apart. The supplied PETG data puts the tensile strength across layers at
roughly half the strength along them. [How it works](docs/how-it-works.md) explains the assumptions.

## How much to believe it

The sums are right. Given the same mesh of the L-bracket, layerwise and [CalculiX](http://www.calculix.de)
agree to seven digits. Whether the model is right is another matter. The [validation notes](validation/)
show how much the setup moves the answer: changing which cells we check near the wall took the shelf
bracket from 945 N to 477 N.

I haven't broken a real part against a prediction yet. I'm building a test rig. Until then, use layerwise
to compare designs, not to rate them. Sliding the grid a fraction of a cell moved the predicted failure
load by 11 to 17% on a bungee hook, a tyre lever and a wall hook, so run the first version of a design
with `--grid-shift` and don't believe a gain smaller than the spread it reports. The model doesn't cover
impact, fatigue, heat or creep. A screw pulling through is only checked if the screw is its own part, as
in the [screw plate](examples/screw_plate/). Don't use the numbers as load ratings.

## Materials

PETG ships with layer figures from Igor at [MyTechFun](https://www.mytechfun.com), who has tested more filament than
I'll ever print. His full table is for his [Patreon](https://www.patreon.com/mytechfun) supporters. If you're one,
this loads it on your own machine:

```sh
python -m pip install -e ".[unlock]"
layerwise materials import <workbook.xlsx>
```

Without it, PLA, ABS, ASA, PC, PCTG, nylon and the carbon-filled ones run on the makers' datasheets, marked
down by how far PETG prints fall short of PETG's own sheet.

## Examples

[examples/](examples/) has fourteen parts: two brackets and a screw plate made for this repo, two of my hooks
and my carabiner from MakerWorld, and eight of other people's MakerWorld models. The
[examples README](examples/README.md) gives each one's source and licence. The MIT licence covers the code.
The models keep their own.
