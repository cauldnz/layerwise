# layerwise

Skills for your AI to do engineering test simulations on your 3D printable models.

Predicts how strong an FDM-printed part is **as printed**. Give it a mesh, how it is held, where the load goes and your
slicer settings. It tells you the load at which the part first fails, whether it fails along the layers or between
them, and which way up to print it.

It is built to be used by an AI agent as a skill ([SKILL.md](SKILL.md)), so the agent can test its own design and
improve it, not just draw one. It works fine by hand too.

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

Same bracket, same plastic, three ways up. Printed on its side it carries more than twice what it does standing on a
leg. That output is the wall and infill estimate, from a machine with no slicer. With Bambu Studio, Orca or PrusaSlicer
installed it slices each orientation and reads the G-code (it says `(sliced)` on each line), giving 108, 214 and 97 N:
the real print is a little weaker here. That takes about a minute, or about 13 seconds with the Rust solver core
(`cd core && cargo build --release`; same answers, uses every core, and needed for assemblies, G-code and big buckling runs). `layerwise inspect` shows a mesh's bounds and screw holes before you
write a case, `layerwise run case.json --dry-run` draws where your supports and loads landed before anything is solved, and Bambu/Orca 3MF files load directly with their slicer settings. [examples/](examples/) has four
real CC BY models to try it on.

## What it models

- **The print, not the CAD.** For the orientation you choose it works out which plastic is perimeter wall, top or
  bottom skin, and sparse infill, and weighs the part.
- **Layers.** A print is weaker between layers than along them. For PETG the layer joint keeps about 48% of the
  tensile strength and about 81% of the shear strength (medians of MyTechFun's tests).
- **Supports that behave.** Screws hold; a wall can push but not pull.
- **Buckling**, for thin struts.
- **Assemblies.** Several printed parts that bear on each other, and gaps that close under load. Each part can have
  its own print orientation, material and slicer settings, or be a plain solid that is not printed (a wooden board).
- **Fits, feet and wobble.** A load can be a set displacement (a 0.3 mm interference fit) and the tool reports the
  force it takes. Supports can be springs (rubber feet). `"modal"` gives the first natural frequencies with masses
  placed on the part.
- **The slicer's own print.** By default it runs Bambu Studio, Orca or PrusaSlicer itself, once per build
  orientation, and reads the walls, skins and infill from the G-code in place of its own estimate. Without a slicer,
  or with `"slice": false` or `--no-slice`, it uses the estimate and says so. `"bead": true` also uses the direction each wall line runs in.
- **Named load cases.** `"load_case": {"type": "wall_hook", ...}` sets up the screws, wall and load for ten common
  kinds of part; `layerwise expand` shows what it wrote. [Why these ten](docs/load-cases.md).
- **What to change next.** Each run lists the hot spots, how much plastic is idle, a smooth score for telling
  whether a small change helped, and a coarse map of where to add plastic and where to take it away.
- **A 3D view you can turn.** Every run writes one HTML file per orientation beside its maps: the part coloured by
  how hard it is working, with the supports, loads and the place it first fails marked. Drag, zoom, and cut it open
  with a slider. No install and no network: it is a single file.
- **Did the change help.** `layerwise compare old/results.json new/results.json` prints one small table and says
  which design is better on what, and which differences are within grid noise.

## How it is checked

- Against CalculiX, an established FEA code: identical answers on the same mesh, and within the mesh-to-mesh spread
  on an independent tetrahedral mesh. Details in [validation/](validation/).
- Buckling agrees with Euler's column formula within 3 to 12%, depending on grid size.
- Set displacements, springs, solid parts and natural frequencies match CalculiX on the same mesh and hand formulas
  for a bar.
- Predicted mass was within 0 to 4 g of the designers' slicers on seven published brackets.
- A bar pulled along and across its layers fails at the two input strengths.
- The add/remove map's advice was followed and defied on two brackets, eight changes in all; each moved the way the
  map said.
- Nothing has been checked against a broken part yet. That comes next and will be published here.

## Limits

Linear, static, small deflections. No fatigue, impact or heat. The plastic right around each screw is left out, so
screw pull-through is not checked; the tool reports the force on each fixing so you can check it yourself. The answer
moves with grid size: the example on its side gives 233 N at 1.5 mm, 225 N at 1 mm and 195 N at 0.75 mm, so compare
designs at one grid size. Treat results as predictions for comparing designs, never as a load rating.

## Material data

PETG ships with the tool. Its layer figures come from Igor at [MyTechFun](https://www.mytechfun.com), who tests a great deal
of filament. His full results table is for his [Patreon](https://www.patreon.com/mytechfun) supporters. If
you have it, `layerwise materials import <workbook.xlsx>` brings in measured layer figures for the other filaments on
your machine. The absolute PETG numbers are from Bambu Lab's PETG Basic datasheet.

PLA, PLA-CF, PETG-CF, ABS, ASA, PC and PAHT-CF also work without the table, on Bambu Lab's datasheets, as do PCTG (Essentium's sheet) and
NYLON (Polymaker PolyMide CoPA, dry), with the across-layer strength marked down by
as much as PETG prints fall short of PETG's own sheet. That is an assumption, stated wherever the numbers appear.

MIT licence.
