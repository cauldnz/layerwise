# Gate latch: why it snaps, and a fix

A latch keeper printed in ASA-CF at 45 degrees sheared at the notch the first time it was used. The thinnest part of
the arm is at the notch, and that is where the layers pull apart.

![Original and fix under the same pull](images/gate-latch-fix.png)

## Download

| File | What it is | Print |
|---|---|---|
| [gate_latch_dropin_thicker.stl](https://github.com/cauldnz/layerwise/raw/main/examples/gate_latch/gate_latch_dropin_thicker.stl) | Same plate, screw holes, arm centre line, notch and ramp. 16 mm arm, 4 mm more behind the notch. Needs a gate with room for an arm 3 mm wider on each side | ASA, flat on its side, supports, 6 walls, 60 % gyroid |
| [gate_latch_modified.stl](https://github.com/cauldnz/layerwise/raw/main/examples/gate_latch/gate_latch_modified.stl) | No supports. Arm flush to one edge of the plate, so the arm and screw positions change | ASA, flat on its side, 6 walls, 40 % gyroid |

**Keeping your own file?** Print it flat on its side with supports, 6 walls and 80 % gyroid.

Sizes were taken from photos, with M5 screws. Both files are CC0.

## Strength

Each figure is the simulated failure load as a multiple of the test load: a 20 kg gate pull, a 20 kg ramp hit and a
6 kg side knock, with the plate held flat to the post. ≤ marks an upper bound.

| Claude 3D Builds | Gate pull | Ramp hit | Side knock |
|---|---|---|---|
| Original, 45°, 4 walls | 0.72× | 1.2× | 1.17× |
| Your shape, on its side, 80 % | ≤2.74× | 2.67× | 2.78× |
| Thicker drop-in | 4.06× | 3.51× | 4.26× |
| Modified | 3.63× | 3.14× | 3.03× |

| layerwise 0.1.0 | Gate pull | Ramp hit | Side knock |
|---|---|---|---|
| Original, 45°, 4 walls | 1.85× | 3.02× | 3.74× |
| Your shape, on its side, 80 % | 3.85× | 5.72× | 5.93× |
| Thicker drop-in | 6.06× | 7.86× | 14.3× |
| Modified | 5.97× | 7.18× | 11.9× |

layerwise 0.2.0 puts both fixes within 1 % of these.

| Print cost | Part | Supports | Time | Fits the old holes |
|---|---|---|---|---|
| Original, 45° | 46 g | 1 g | 4.2 h | yes |
| Your shape, on its side | 65 g | 14 g | 5.6 h | yes |
| Thicker drop-in | 71 g | 12 g | 5.9 h | yes |
| Modified | 59 g | none | 4.7 h | no |

## Orientation and material

- On its side beats 45 degrees: the pull runs along the layers.
- On its back uses about half the support. layerwise scores it close to on its side, 3D Builds far lower.
- Use plain ASA over ASA-CF here. The carbon fibre added no strength in the simulation, and Bambu's data sheets give
  plain ASA about 3 times the impact strength along the layers.
- PETG comes out about 30 % stronger in layerwise. ASA handles sun and heat better.

## Run it yourself

```sh
layerwise run examples/gate_latch/case_dropin.json
layerwise run examples/gate_latch/case_modified.json
```

The [page](page/) folder has the full comparison with 3D stress views: download the four HTML files into one folder
and open `index.html`.
