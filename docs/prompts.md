# Prompts to try

layerwise is driven by a coding agent, so most of using it is asking well. These are prompts to paste and
change. Each assumes the agent has already cloned the repo, installed it and read `SKILL.md`; the
[first prompt in the README](../README.md#try-it-with-an-agent) does that.

An agent needs four things to test a part: the file, how it is held, where the load goes and how big it is,
and how it will be printed. A prompt that leaves one out gets a guess.

## A part of one's own

```
Test bracket.stl with layerwise. It is screwed to a wall through the two holes in its back plate, and a
shelf rests on its top face with 15 kg on it. PETG, 4 walls, 25% infill, 0.2 mm layers.

Show me setup.png and wait for my OK before solving.
```

The agent writes a case file, then shows where the screws and the load landed. Check that picture. A load
on the wrong face gives a confident answer to the wrong question.

## Which way up

```
Run it every way up. Give me a table: way up, failure load, sag at my load, whether it needs supports.
Then tell me which you would print and why.
```

One line comes back for each of the three ways up. The spread between them is often the biggest gain on
offer, and it costs no plastic.

## Seeing the result

```
Send me the stress map for the way up you recommend, and the 3D view file so I can open it myself.
```

Every solved run writes these beside its `results.json`. Ask for them by name if the agent only describes them.

| File | What it shows |
|---|---|
| `setup.png` | Where each support and load landed, before anything is solved |
| `map_build_<axis>.png` | Stress against strength, along the layers and between them, with the hot spots numbered |
| `view_build_<axis>.html` | The same in 3D: turn it, zoom, cut it open. One file, opens in any browser, offline |
| `compare_build_<axis>.html` | Two runs side by side in 3D with one camera |

The letter in the name is the axis that points up off the bed.

## Where it is weak, and where it is idle

```
Where does it break first, and how? Where does layerwise say to add plastic, and where is plastic doing
little? Mark them on a picture.
```

"How" matters. Between layers means the layers are being pulled apart, and turning the part is the first
thing to try. In-layer means the plastic itself has given way, and the section needs to be thicker or the
lever shorter.

## Did a change help?

```
Here is version 2, bracket_v2.stl, with a brace under the shelf. Same screws, same load, same print settings.
Compare it with the first using layerwise compare. Run the first with --grid-shift so the comparison knows
its noise. Send me the table and the side-by-side 3D file.
```

`compare` gives a verdict on each number: better, worse or within grid noise. A gain inside the noise is not
a gain. Change one thing between versions, or the verdict cannot say which change did it.

## Improving a design, one step at a time

```
Improve this bracket for strength per gram. Change one thing at a time. After each change run layerwise
compare against the best version so far and keep the change only if it is better beyond the noise.
Stop after five changes and give me a table of what you tried, what it did and what you kept.
```

This needs an agent that can edit the model, so give it the CAD source (OpenSCAD, build123d, a script) and
not only the STL.

## Print settings

```
Same part, same load. Compare 3 walls and 15% infill with 6 walls and 10% infill. Slice both so the walls
are modelled from the G-code.
```

This one needs a slicer installed (Bambu Studio, OrcaSlicer, Snapmaker Orca or PrusaSlicer) and the Rust core built.
Without them layerwise estimates the walls, and a wall-count change thinner than a grid cell may not show.

## Another material

```
Run the same case in PLA and in PETG and compare them. Tell me which figures are measured and which come
from a datasheet.
```

PETG ships with measured layer adhesion. Other families run on datasheet figures unless the full MyTechFun
table has been imported ([materials](materials.md)).

## A part that rests on something

```
The hook hangs over the top edge of a 10 mm glass shower screen and holds a 3 kg towel. Model the glass as
its own part so the hook bears on it by contact. Run it pulled straight down and tugged 45 degrees outwards.
```

Contact between parts needs the Rust core. The run reports each load case and says which one governs.

## What not to ask

```
What load is this bracket rated for?
```

layerwise will not answer that, and an agent using it should not either. The numbers rank designs. They have
not been checked against broken parts ([how much to believe it](../README.md#how-much-to-believe-it)).
