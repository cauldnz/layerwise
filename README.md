# layerwise

AI-built slop on MakerWorld is a mild annoyance when it's dragons and fidget toys. When it's a shelf bracket, something
that holds weight over somebody's head, it's more of a worry. I found one listed as "strong" that any engineer would
look at twice, and its print profile laid it on the plate so the load goes straight across the layer lines, about the
weakest way you can print a bracket.

Using AI to design parts isn't the problem. As with software, the problem is an AI with no way to test what it made,
so it ends up confidently wrong. layerwise is that test. It simulates a part the way it will actually be printed, walls,
infill and layers, and tells an agent (or you) roughly what load it fails at, where, and whether a change made it
better.

![The L-bracket standing on one leg. Red is near failure: the layers in the upright leg are being pulled apart.](docs/images/l_bracket_3d.png)

## Trying it

```
pip install -e .
python examples/l_bracket/make_stl.py
layerwise run examples/l_bracket/case.json
```

```
build x (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 111.5 N (89.7-126.5), between layers, 6.8 N/g, sag 10.2209 mm at 100.0 N
build y: 18.87 g, first failure 224.6 N (224.6-224.6), in-layer, 11.9 N/g, sag 8.0491 mm at 100.0 N
build z (NEEDS SUPPORTS: 1558 mm2 of overhang): 16.45 g, first failure 100.6 N (81.0-114.1), between layers, 6.1 N/g, sag 9.8792 mm at 100.0 N
```

Same bracket, printed three ways up. Lying on its side (y) it holds about twice what it does standing on a leg. Stood
up, the load peels the layers apart, and printed layers hold onto each other much less well than the plastic holds
together along a line.

That run guessed where the walls and infill go. Build the Rust core (`cd core && cargo build --release`) and have
Bambu Studio, Orca or PrusaSlicer installed, and it slices the part itself and simulates what the slicer actually
laid down. For this bracket that gives 108, 214 and 97 N, so the guess was a little generous. The core is also much
faster, and assemblies need it.

The map from the stood-up run shows why. The right-hand panel is stress between the layers, and it goes red up the
wall side of the upright leg, above the screw, where the shelf is trying to lever the bracket off the wall:

![Stress map of the L-bracket printed standing up. Left: along the layers. Right: between them.](docs/images/l_bracket_map.png)

The numbered rings are hot spots, the diamond is the weakest small place, and the boxes are where more plastic would
help or where plastic is doing nothing. Every run also writes a 3D version you open in a browser, turn round and cut
open. Here's one of my bungee hooks:

![A bungee hook in the 3D view, with the pull, a hot spot and a box where plastic would help.](docs/images/bungee_hook_3d.png)

## With an agent

Hand your agent [SKILL.md](SKILL.md). It's kept short and points into [docs/](docs/) for the rest. The loop goes:
look at the mesh with `layerwise inspect`, write a case saying how the part is held and loaded, check it with
`--dry-run`, run it, change one thing, run `layerwise compare`. Most mistakes happen at the `--dry-run` step, a load
put on the underside of a shelf instead of the top, say, and the picture it draws makes those easy to spot:

![Where the screw, the wall and the load landed on the L-bracket.](docs/images/l_bracket_setup.png)

The agent gets proper numbers back, but they're for comparing, this version against the last one or flat against on
end, not for writing on a label.

## What it actually does

It's finite element analysis (FEA), the standard way to work out what an awkward shape does under load: chop the part
into thousands of small blocks, hold it where it's held, push where it's pushed, and solve for how much each block
stretches. Stretch gives stress, and where the stress reaches what the material can take, it starts to fail.

Ordinary FEA treats the part as one solid, even lump of material. A print is mostly air inside, with walls and skins
round it, and it's laid down in layers that are its weak point. For PETG the bond between layers keeps roughly half the
plastic's tensile strength. layerwise builds all of that into the model, along with screws that hold, walls that push
but don't pull, buckling, and several parts bearing on each other. [docs/how-it-works.md](docs/how-it-works.md) goes
through it properly.

## How much to believe it

The solver gets the same answers as CalculiX, an established open-source FEA code, on the same mesh, to seven digits.
Buckling lands within 3 to 12% of Euler's formula and predicted masses came within 4 g of the designers' slicers on
seven published brackets. Details in [validation/](validation/).

What it hasn't been checked against is a real part breaking. That needs a test rig, and I'm working on one. Until
then the numbers are good for ranking and rough as absolutes. They also move a few percent with the grid size and
where the grid falls, more on sliced runs, which is why `compare` tells you when a difference is too small to mean
anything. It's linear and static, so no fatigue, impact, heat or creep, and it doesn't check a screw pulling through,
though it gives you the force on each one.

## Materials

PETG ships with layer figures from Igor at [MyTechFun](https://www.mytechfun.com), who has tested more filament than
I'll ever print. His full table is for [Patreon](https://www.patreon.com/mytechfun) supporters, and `layerwise
materials import <workbook.xlsx>` loads it on your own machine. Without it, PLA, ABS, ASA, PC, PCTG, nylon and the
carbon-filled ones run on the makers' datasheets, with the layer strength knocked down to what real prints manage.

## Examples

[examples/](examples/) has thirteen parts: two brackets of ours, a range of published MakerWorld models, and a couple
of my hooks. Each folder says where the model came from and its licence. The code is MIT; the models keep their own
licences.
