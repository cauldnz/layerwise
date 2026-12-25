"""How many cells across a section are enough (issue 121): python validation/cells_check.py   (a few minutes)
1. An 80 x 8 x 4 mm cantilever, solid and isotropic, 1 N at the tip, against beam theory with shear: once with the 4 mm a
   whole number of cells, once with it a little under and a little over a half cell, where the grid rounds it furthest.
2. The tyre lever's 6.5 mm stem, solid, z up, at four grid positions each."""
import json, os, sys, tempfile, trimesh
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from layerwise import case as C
L, W, T, E, nu, P = 80.0, 8.0, 4.0, 2000.0, 0.3, 1.0; quiet = lambda *a: None

def beam(d, n):
    c = dict(mesh="beam.stl", h=T / n, slice=False, print=dict(infill=1.0), material=dict(isotropic=True, E=E, nu=nu, rho=1.2, strength=40), supports=[dict(type="fixed", where=dict(plane=dict(axis="x", at="min")))],
             loads=[dict(force=[0, 0, -P], where=dict(plane=dict(axis="x", at="max")))])
    return C.run(c, d, log=quiet)[0]["sag_mm"]

with tempfile.TemporaryDirectory() as d:
    m = trimesh.creation.box((L, W, T)); m.apply_translation((L / 2, W / 2, T / 2)); m.export(os.path.join(d, "beam.stl"))
    theory = P * L ** 3 / (3 * E * W * T ** 3 / 12) + 1.2 * P * L / (E / (2 * (1 + nu)) * W * T); print(f"beam theory {theory:.4f} mm\ncells  sag error  n + 0.4  n + 0.6")
    for n in (1, 2, 3, 4, 6, 8): print(f"{n:5d}  " + "  ".join(f"{beam(d, q) / theory - 1:+8.1%}" for q in (n, n + 0.4, n + 0.6)))
lever = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "tyre_lever"); c = json.load(open(os.path.join(lever, "case.json"))); c.update(build_axis="z", slice=False, print=dict(c["print"], infill=1.0))
print("lever: h, cells across 6.5 mm, mean sag, lowest, highest")
for h in (3.25, 2.17, 1.63, 1.08, 0.75, 0.54):
    s = [C.run(dict(c, h=h), lever, log=quiet, shift=q)[0]["sag_mm"] for q in (0.0, 0.25, 0.5, 0.75)]; print(f"{h:5.2f}  {6.5 / h:4.1f}  {sum(s) / 4:5.1f}  {min(s):5.1f}  {max(s):5.1f}")
