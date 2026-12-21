# layerwise

Strength testing for 3D-printed parts, built for AI agents that design them.

Give it a mesh, how the part is held, where the load goes and your slicer settings. It tells you the load at which
the part first fails, where, whether it fails along the layers or between them, and which way up to print it. Then it
tells you where to add plastic and where to take it away, so an agent can change the design, run it again and see if
it got better.

The point is comparison, not certification. Is this version stronger than the last one? Is it stronger on its side or
standing up? Did that fillet help? The absolute numbers are predictions, not load ratings.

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

The same bracket, the same plastic, three ways up. Printed on its side it carries about twice what it does standing on a
leg, because standing up the load pulls the layers apart.

That run used an estimate of the walls and infill. Install Bambu Studio, Orca or PrusaSlicer and build the Rust core
(`cd core && cargo build --release`), and every run slices the part and simulates the print the slicer really made:
108, 214 and 97 N here. The core is also four to seven times faster, and needed for assemblies.

Before writing a case, `layerwise inspect part.stl` gives the bounds, the screw holes, slots and bends.
`layerwise run case.json --dry-run` draws where the supports and loads landed before anything is solved. Bambu and
Orca 3MF files load directly, slicer settings included.

## With an agent

Point your agent at [SKILL.md](SKILL.md). It is the short version: the loop, a case file, named load cases, the
result fields that matter, and what to tell the user. The full reference is in [docs/](docs/), and the skill says
when to read each page:

- [docs/case-file.md](docs/case-file.md): every key a case file takes.
- [docs/results.md](docs/results.md): every field in `results.json`.
- [docs/materials.md](docs/materials.md): material figures, and how to add your own.
- [docs/load-cases.md](docs/load-cases.md): why these twelve named load cases, and where each is weak.

## What it models

- **The print, not the CAD.** Which plastic is wall, top and bottom skin, and sparse infill, from the slicer's G-code
  or an estimate. It weighs the part the same way.
- **Layers.** A print is weaker between layers than along them. PETG's layer joint keeps about 48% of the tensile
  strength and 81% of the shear strength (medians of MyTechFun's tests).
- **Supports that behave.** Screws hold. A wall pushes back but cannot pull.
- **Buckling**, for thin struts.
- **Assemblies.** Printed parts that bear on each other, gaps that close under load, and solid parts that are not
  printed (a wooden shelf, a glass panel).
- **Fits, feet and wobble.** A load can be a set displacement, such as a 0.3 mm press fit, and it reports the force
  that takes. Supports can be springs, for rubber feet. It can give the first natural frequencies.
- **Named load cases** for twelve common parts: shelf brackets, wall hooks, handles, clips, feet, levers, hooks hung
  on a bar or over a door, and more.
- **What to change next.** Hot spots, idle plastic, and a map of where a gram of plastic does the most good.
- **A 3D view.** Every run writes one HTML file per orientation: turn it, zoom it, cut it open. No install, no network.
- **Did it help.** `layerwise compare a/results.json b/results.json` says which design is better on what, and which
  differences are too small to trust.

## How it is checked

- Against CalculiX, an established FEA code: the same answers on the same mesh, and within the usual spread on an
  independent tetrahedral mesh. Details in [validation/](validation/).
- Buckling agrees with Euler's column formula within 3 to 12%, depending on grid size.
- Set displacements, springs, solid parts and natural frequencies match CalculiX and hand formulas for a bar.
- Predicted mass was within 0 to 4 g of the designers' slicers on seven published brackets.
- A bar pulled along and across its layers fails at the two strengths it was given.
- The add-and-remove map was followed and defied on two brackets, eight changes in all. Each moved the way the map
  said.
- Nothing has been checked against a broken part yet. That comes next and will be published here.

## Limits

Linear, static, small deflections. No fatigue, impact or heat. The plastic round each screw is left out, so a screw
pulling through the part is not checked; the tool gives the force on each fixing so you can check that yourself.

The answer moves with the grid. The example on its side gives 233 N at a 1.5 mm grid, 225 N at 1 mm and 195 N at
0.75 mm, and moving the grid by a fraction of a cell can shift a result by a few percent, more on sliced runs. So
compare designs at one grid size, and let `compare` tell you whether a difference is bigger than that noise.

## Material data

PETG ships with the tool. Its layer figures come from Igor at [MyTechFun](https://www.mytechfun.com), who tests a great
deal of filament; the absolute figures are from Bambu Lab's PETG Basic datasheet. His full results table is for his
[Patreon](https://www.patreon.com/mytechfun) supporters. If you have it, `layerwise materials import <workbook.xlsx>`
adds measured figures for the other filaments, on your machine only.

PLA, PLA-CF, PETG-CF, ABS, ASA, PC, PCTG, PAHT-CF and nylon work without it, on makers' datasheets. A datasheet's
strength across layers comes from ideal test pieces, so it is marked down by as much as real PETG prints fall short of
PETG's own sheet. That is an assumption, and every result on datasheet figures says so.

## Examples

[examples/](examples/) has thirteen parts to try it on: our own L-bracket and strut bracket, published MakerWorld
models under their designers' licences, and two of our hooks. Each folder says where the model came from and under
what licence.

MIT licence for the code. The example models keep their own licences; see [examples/README.md](examples/README.md).
