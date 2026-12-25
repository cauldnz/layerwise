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
Open a terminal in the folder containing `pyproject.toml`. You need Python 3.10 or later.
Create a virtual environment with `python -m venv .venv` (use `python3` if needed). Activate it with
`source .venv/bin/activate` on macOS or Linux, or `.venv\Scripts\activate.bat` in Windows Command Prompt.
Then run

```sh
python -m pip install -e .
python examples/l_bracket/make_stl.py
layerwise run examples/l_bracket/case.json --no-slice
```

This puts a 100 N load (roughly the weight of 10 kg) on the shelf hole. Look at the sag first. Even on its
side, the best of the three orientations, this little 60 mm bracket bends about 8 mm in the model.
That's a lot of movement for a calculation that assumes small deflections. I wouldn't rely on the exact
figures, particularly at higher loads. Open `examples/l_bracket/results/view_build_y.html` to see where it's working hardest.

```
build x (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 111.5 N (89.7-126.5), between layers, 6.8 N/g, sag 10.2209 mm at 100.0 N
build y: 18.87 g, first failure 224.6 N (224.6-224.6), in-layer, 11.9 N/g, sag 8.0491 mm at 100.0 N
build z (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 100.6 N (81.0-114.1), between layers, 6.1 N/g, sag 9.8792 mm at 100.0 N
```

The letter is the axis pointing up off the bed. On its side (y) the predicted failure load is about
twice that of either upright print. On end, the load pulls the layers apart. The numbers in brackets
show what happens when you change the assumed layer strength. All three y figures match because
the plastic fails along the layer in each calculation.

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

Back on the original L-bracket, look at the upright print. The right-hand panel shows the between-layer failure index. It goes red up the
wall side of the upright leg, above the screw, where the shelf is trying to lever the bracket off the wall:

![Stress map of the L-bracket printed standing up. Left: along the layers. Right: between them.](docs/images/l_bracket_map.png)

The numbered rings are hot spots, the diamond marks the weakest local region, and the boxes are where to try adding or
removing material. Every solved run also writes a 3D version you open in a browser, turn round and cut
open. Here's one of my bungee hooks:

![A bungee hook in the 3D view, with the pull, a hot spot and a box where plastic would help.](docs/images/bungee_hook_3d.png)

## With an agent

Hand your agent [SKILL.md](SKILL.md). It points into [docs/](docs/) for the rest. Start with `layerwise inspect`,
then write the case, check support and load placement with `--dry-run`, solve it, change one thing and use
`layerwise compare`. Check the picture before solving: it is easy to put the load on the underside of a shelf.

![Where the screw, the wall and the load landed on the L-bracket.](docs/images/l_bracket_setup.png)

## What it actually does

The solver divides the part into small cubes and works out how far their corners move under load.
That's finite element analysis (FEA). The cubes near the outside usually represent solid walls or skins.
Most of the ones inside represent infill. Each cube has a print direction, so we can check whether
the layers are likely to pull apart. The supplied PETG data puts the tensile strength across layers at
roughly half the strength along them. [How it works](docs/how-it-works.md) explains the assumptions.

## How much to believe it

For the L-bracket, the two solvers agreed to seven digits on displacements and stresses in the
same-mesh check with [CalculiX](http://www.calculix.de). The [validation notes](validation/) also
show what happened when the mesh and supports changed. Just changing which cells we checked
near the wall took the shelf bracket from 945 N to 477 N.

I haven't checked the predictions against a real part breaking yet. I'm working on a test rig.
For now, use layerwise to compare designs and check how sensitive the ranking is to the setup.
Moving the grid changed predicted failure loads by up to 16% in one set of tests. Measure that
sensitivity with `--grid-shift` before judging small changes. The model doesn't cover impact, fatigue,
heat or creep. A screw pulling through is only checked if you model the screw as its own part, as the
[screw plate](examples/screw_plate/) does. Don't use the results as load ratings.

## Materials

PETG ships with layer figures from Igor at [MyTechFun](https://www.mytechfun.com), who has tested more filament than
I'll ever print. His full table is for [Patreon](https://www.patreon.com/mytechfun) supporters. Install the importer with `python -m pip install -e ".[unlock]"`. Then `layerwise
materials import <workbook.xlsx>` loads it on your own machine. Without it, PLA, ABS, ASA, PC, PCTG, nylon and the
carbon-filled ones run on the makers' datasheets, with an estimated correction based on PETG tests.

## Examples

[examples/](examples/) has thirteen parts: two brackets of ours, a range of published MakerWorld models, and a couple
of my hooks. The examples README lists sources and licences. The MIT licence covers the code. The models keep their own licences.
