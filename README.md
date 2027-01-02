# layerwise

AI-built slop on MakerWorld is a mild annoyance when it's dragons and fidget toys. When it's a shelf bracket, something
that holds weight over somebody's head, it's more of a worry. One such bracket was listed as "strong", though any engineer would
look at it twice, and its print profile laid it on the plate so the load goes straight across the layer lines, about the
weakest way to print a bracket.

An agent that designs a bracket should be able to try it on its side, put a brace on it
and say how much difference either change made. layerwise was built for that.
It uses the print orientation, walls, skins and infill to estimate how far the part bends and where it might break.

![The L-bracket standing on one leg. Red is near failure: the layers in the upright leg are being pulled apart.](docs/images/l_bracket_3d.png)

## Try it with an agent

layerwise is made to be driven by a coding agent. This prompt runs as it stands, on a shelf bracket that
ships in the repo:

```
Clone https://github.com/cauldnz/layerwise and install it the way its README says.
Read its SKILL.md and follow it.

Test examples/shelf_bracket/shelf_bracket.stl. It is screwed to a wall through its two holes and
carries 10 kg at the outer end of the shelf. It will be printed in PETG with 3 walls and 20% infill.

1. Show me setup.png, the picture of where you put the screws and the load, and wait for my OK.
2. Run it every way up. Tell me which way to print it, how much that matters, and where it breaks first.
3. Tell me where layerwise says to add plastic.

Take every number from layerwise. Don't estimate.
```

The picture it should stop and show looks like this: two wall screws held, the wall pushing back, 100 N
on the outer shelf hole.

![Where the screws, the wall and the load landed on the shelf bracket.](docs/images/shelf_bracket_setup.png)

Without a slicer installed, and on the 1.24 mm grid `layerwise inspect` suggests, the answer should come back
close to 425 N lying on its side (z up), where it breaks first in the wall leg beside the upper screw, 380 N
with x up, and 205 N with y up, where the layers of the wall leg are pulled apart. The worst way up carries
half the best. Another grid moves the figures by 10 to 20%, and the order stays the same.

For another part, attach its STL and change the second paragraph to say how that part is held and loaded. [More prompts](docs/prompts.md)
cover comparing two versions, getting the pictures and the 3D view, and improving a design step by step.

## Try it by hand

Download the [ZIP](https://github.com/cauldnz/layerwise/archive/refs/heads/main.zip) and unpack it, or clone the repo.
You need Python 3.10 or later. In the folder with `pyproject.toml`:

```sh
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate.bat
python -m pip install -e .
python examples/l_bracket/make_stl.py
layerwise run examples/l_bracket/case.json --no-slice
```

That hangs 100 N, about 10 kg, from the shelf hole of a 60 mm bracket and prints a result for each way up:

```
build x (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 111.5 N (89.7-126.5), between layers, 6.8 N/g, sag 10.2209 mm at 100.0 N
build y: 18.87 g, first failure 209.5 N (209.5-209.5), in-layer, 11.1 N/g, sag 8.0491 mm at 100.0 N
  WARNING: bends 13.4 degrees at the applied load, 28 by failure. A linear model is good to about 20, so the failure load is rough.
build z (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 100.6 N (81.0-114.1), between layers, 6.1 N/g, sag 9.8792 mm at 100.0 N
```

The letter is the axis pointing up off the bed. On its side (y) the bracket takes about twice the load of
either upright print, where the load pulls the layers apart. The numbers in brackets are the same sum with
weaker and stronger layer bonding. On its side they don't move, because the plastic gives way along the
layers, not between them.

Look at the sag too. Even on its side this little bracket bends 8 mm in the model. That's a lot for a
calculation that assumes small movements, so the exact figures deserve little weight. Open
`examples/l_bracket/results/view_build_y.html` to see where it's working hardest.

`--no-slice` estimates the walls and infill. For a closer look, install Rust, run
`(cd core && cargo build --release)` in a shell such as Bash, put Bambu Studio, OrcaSlicer, Snapmaker Orca
or PrusaSlicer on your PATH and leave off `--no-slice`. With Bambu Studio the estimates above came out at 112, 212 and 101 N.
The solver reads the toolpaths, including how dense the sparse infill is in each place, and treats that infill as softer plastic.

On Windows, building the core also needs the Visual Studio C++ Build Tools. Check that `py --version` says 3.10 or
later. If it doesn't, name a newer Python you have installed in the first line, such as `py -3.14 -m venv .venv`;
with an older one, `pip install` fails with a misleading "setup.py not found". In PowerShell, from the repo folder:

```powershell
py -m venv .venv
.venv\Scripts\python.exe -m pip install -e .
cd core; cargo build --release; cd ..
$env:LAYERWISE_SLICER = "C:\Program Files\Bambu Studio\bambu-studio.exe"   # full path to your slicer's .exe
.venv\Scripts\layerwise.exe run examples\l_bracket\case.json
```

`$env:` lasts until you close the window. Set `LAYERWISE_SLICER` in your user environment variables to keep it.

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
| Without brace | 19.50 g | 16.2 mm | 172 N |
| With brace | 23.15 g | 3.7 mm | 250 N |

For another 3.65 g the brace cuts the calculated sag by about three quarters. The unbraced deflection
is well outside what this model can be trusted to predict accurately. That's the version to test first.

`compare` also writes the two runs side by side in 3D. Turn one and the other follows:

![The bracket without and with its brace, side by side in 3D on one camera.](docs/images/strut_compare_3d.png)

### Reading the map

Back on the first L-bracket, printed standing up. The right-hand panel is how close the layers are to
pulling apart. It goes red up the wall side of the upright leg, above the screw, where the shelf is trying
to lever the bracket off the wall:

![Stress map of the L-bracket printed standing up. Left: along the layers. Right: between them.](docs/images/l_bracket_map.png)

The numbered rings are hot spots, the diamond is the weakest small place, and the boxes are where to try
adding or removing plastic. Every solved run also writes a 3D version you can open in a browser, turn round and
cut open. Here's a bungee hook:

![A bungee hook in the 3D view, with the pull, a hot spot and a box where plastic would help.](docs/images/bungee_hook_3d.png)

## What it actually does

The solver divides the part into small cubes and works out how far their corners move under load.
That's finite element analysis (FEA). The cubes near the outside usually represent solid walls or skins.
Most of the ones inside represent infill. Each cube has a print direction, so the solver can check whether
the layers are likely to pull apart. The supplied PETG data puts the tensile strength across layers at
roughly half the strength along them. [How it works](docs/how-it-works.md) explains the assumptions.

## How it differs from other stress checks

Most stress checks, in CAD packages and in AI design tools such as Claude's 3D Builds, work from the designed
shape and know little or nothing about how it will be printed. A printed part is not its CAD shape. It is a
shell of walls and skins round sparse infill, laid down in layers that bond less well than the plastic itself.

layerwise works from the print. With a slicer installed it slices the part and reads the G-code, so each cell
holds the wall and skin plastic the printer would put there, and the layers run the way they would be printed.
Change the wall count, add a slicer modifier or turn the part over, and the model changes with it. Sparse
infill is the exception: it is softer plastic, as dense as the G-code makes it in each place, not modelled strand by strand.

Run on the same two PETG parts, 3D Builds and layerwise put the weak spot in the same place, within a few
millimetres. They differed on the load by two to four times, 3D Builds being the more cautious. Only layerwise
could say what turning a part over would do: a ring went from 354 N on edge to 666 N lying flat.

## How much to believe it

layerwise is for choosing between designs: which way up, with a brace or without, three walls or six. It says
which change helped and roughly how much.

The arithmetic is checked. On the same mesh of the L-bracket it agrees with [CalculiX](http://www.calculix.de)
to seven digits. The absolute numbers are softer. Changing which cells are checked near the wall took the
shelf bracket from 945 N to 477 N ([validation notes](validation/)), and sliding the grid a fraction of a
cell moves a hook's failure load by 11 to 17%. `--grid-shift` measures that spread for a part. A gain smaller
than it isn't a gain.

No printed part has been broken against a prediction yet; a test rig is on the way. One test bar has been compared:
MyTechFun's solid PETG bending bar carried 1.4 times the [predicted load](validation/). Impact, fatigue, heat and
creep aren't modelled, and a screw pulling through is only caught when the screw is its own part, as in the
[screw plate](examples/screw_plate/). The numbers are not load ratings.

## Materials

PETG ships with layer figures from Igor's tests at [MyTechFun](https://www.mytechfun.com). His full table is for his [Patreon](https://www.patreon.com/mytechfun) supporters. If you're one,
this loads it on your own machine:

```sh
python -m pip install -e ".[unlock]"
layerwise materials import <workbook.xlsx>
```

Without it, PLA, ABS, ASA, PC, PCTG, nylon and the carbon-filled ones run on the makers' datasheets, marked
down by how far PETG prints fall short of PETG's own sheet.

## Examples

[examples/](examples/) has fifteen parts: two brackets and a screw plate made for this repo, two hooks
and a carabiner by the author from MakerWorld, eight MakerWorld models by other designers, and a gate latch fix. The
[examples README](examples/README.md) gives each one's source and licence. The MIT licence covers the code.
The models keep their own.
