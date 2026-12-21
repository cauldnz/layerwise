# layerwise

layerwise simulates a 3D-printed part as it will actually be printed, layers and all, and tells you roughly what load
it will fail at and where. I built it so AI agents designing printed parts have a way to test their work and improve
it, instead of drawing something that looks strong and calling it done. It works fine by hand too.

It's for comparing things: this design against the last one, on its side against standing up, with the fillet or
without. Don't read the numbers as load ratings.

![The L-bracket standing on one leg, coloured by how hard each part is working. Red is near failure: the layers in the upright leg being pulled apart.](docs/images/l_bracket_3d.png)

## Try it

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

That's one L-bracket printed three ways up. On its side (y) it holds about twice what it does standing on a leg,
because standing up the load pulls the layers apart, and printed layers don't stick to each other nearly as well as
the plastic holds together along them.

Those numbers come from an estimate of where the walls and infill go. If you have Bambu Studio, Orca or PrusaSlicer
installed and build the Rust core (`cd core && cargo build --release`), each run slices the part and simulates what
the slicer actually made, which gives 108, 214 and 97 N for this bracket. The core is also several times faster, and
you need it for assemblies.

Each run draws a map per orientation. Here's the bracket standing up: the left panel is stress along the layers, the
right is stress between them, and the red down the back of the upright leg is where it lets go. The numbered rings are
the hot spots, the diamond is the weakest small place, and the boxes say where plastic would help and where it's
doing nothing.

![Stress map of the L-bracket printed standing up, along the layers and between them.](docs/images/l_bracket_map.png)

## Using it with an agent

Give your agent [SKILL.md](SKILL.md). It's short on purpose and points to the reference pages in [docs/](docs/) when
the agent needs more: how the simulation works in [how-it-works.md](docs/how-it-works.md), every case file option is in [case-file.md](docs/case-file.md), every result field in
[results.md](docs/results.md), materials in [materials.md](docs/materials.md), and the named load cases (shelf
bracket, wall hook, handle, clip and so on) in [load-cases.md](docs/load-cases.md).

The loop it teaches is simple. Look at the mesh with `layerwise inspect`, write a case saying how the part is held and
loaded, check where the supports and loads landed with `--dry-run`, run it, look at where it's working hardest, change
one thing, and run `layerwise compare` to see whether the change actually helped or was just grid noise.

The `--dry-run` picture is the one that saves the most grief. It shows every support and load where it actually
landed, before anything is solved, so a load sitting on the wrong face is obvious:

![Where the screw, the wall and the load landed on the L-bracket, from three sides and at an angle.](docs/images/l_bracket_setup.png)

## What's in it

The model knows which plastic is wall, skin and infill, and that the joint between layers is weaker than the plastic
itself (for PETG, roughly half the tensile strength and four fifths of the shear). Screws hold, walls push but don't
pull, thin struts can buckle, and several parts can bear on each other. Each run writes stress maps and a 3D view you
can open in a browser, turn around and cut open, plus a rough map of where extra plastic would do the most good and
where it's doing nothing.

The 3D view is a single HTML file with nothing to install. This is one of my bungee hooks, printed with x up and the
cord pulling down on it:

![A bungee hook in the 3D view: stress colours, the pull, one hot spot and a box where plastic would help.](docs/images/bungee_hook_3d.png)

## What FEA is, briefly

layerwise is a finite element analysis (FEA) tool. FEA is how engineers work out what an awkward-shaped part does under
load: cut it into thousands of small blocks whose behaviour is simple, make neighbouring blocks move together, hold it
where it's held, push where it's pushed, and solve for how every block stretches. The stretch gives the stress in each
block, and where the stress reaches what the material can take, the part starts to fail.

General FEA tools treat a part as one solid, even material. A print is walls, skins and mostly empty infill, laid down
in layers that stick to each other far less well than the plastic holds together, and printed parts often break along
a layer line. layerwise builds that into the model. [docs/how-it-works.md](docs/how-it-works.md) explains it properly.

## How far to trust it

The solver gives the same answers as CalculiX on the same mesh, buckling matches Euler's formula to within a few
percent, and predicted masses came within a few grams of the designers' own slicers. The details are in
[validation/](validation/). What hasn't happened yet is breaking real printed parts and comparing. That's next.

It's a linear, static model. It doesn't do fatigue, impact or heat, and it doesn't check screws pulling through,
although it tells you the force on each one so you can. Results also shift a few percent with the grid size, so
compare designs at the same grid and let `compare` tell you whether a difference is real.

## Materials

PETG ships with layer strength figures from Igor at [MyTechFun](https://www.mytechfun.com), who has tested a huge
amount of filament. His full table is for his [Patreon](https://www.patreon.com/mytechfun) supporters; if you're one,
`layerwise materials import <workbook.xlsx>` adds the other filaments on your machine. PLA, ABS, ASA, PC, PCTG, nylon
and the carbon-filled ones work without it, from the makers' datasheets, with the layer strength marked down to match
what real prints manage.

## Examples and licence

[examples/](examples/) has thirteen parts to try: two brackets of ours, a handful of published MakerWorld models and
two of my hooks. Each says where it came from and its licence. The code is MIT; the example models keep their own
licences.
