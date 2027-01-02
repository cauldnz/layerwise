"""Bead direction from G-code, checked against CalculiX on the same mesh: the example L-bracket, sliced, held at its
screw hole (no wall, so only the material model is being compared) with 100 N on the shelf. Every (shell or infill,
bead direction) class becomes a CalculiX element set with orthotropic constants and its own *ORIENTATION.
Run: python validation/bead_check.py [build axis x|y|z] [h]   (needs the Rust core, a slicer and ccx)."""
import json, os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.dirname(__file__))
from layerwise import fea, materials, slicer, case as C
from layerwise.voxelise import load
import ccx

here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); cs = json.load(open(os.path.join(here, "case.json")))
b = sys.argv[1] if len(sys.argv) > 1 else "y"; h = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
mesh, _ = load(os.path.join(here, "l_bracket.stl")); mat = materials.material("PETG"); pr = C.print_settings(cs["print"])
s = C.as_sliced(mesh, slicer.gcode(mesh, b, pr, 1250, "PETG", os.path.join(here, "results", "cache")), h, b)
f = s["infill"]; pr = dict(pr, infill=f, infill_E=round(min(1.0, 0.5 * f + 1.6 * f ** 2), 3))
M = fea.Model(s["solid"], s["lo"], h, C.AX[b], mat=mat, pr=pr, sym_y=False, log=lambda *a: None, shell=s["shell"], bead=s["bead"], dense=s["dense"], fill=s["fill"])
ms = C.select(M, cs["supports"][0]["where"]); ml = C.select(M, cs["loads"][0]["where"]); tip = 3 * np.nonzero(ml)[0] + 2
fixed = np.concatenate([3 * np.nonzero(ms)[0] + d for d in range(3)]); F = np.zeros(3 * M.nn); F[tip] = -100.0 / ml.sum()
t = time.time(); u = M.solve(fixed, F, tol=1e-10); t1 = time.time() - t; r = M.indices(u)
t = time.time(); u2, S2, _ = ccx.same_mesh(M, fixed, F); t2 = time.time() - t; r2 = M.indices(u2); a = M.aligned
print(f"build {b}, h {h}: {len(M.en)} elements, {len(M.classes)} classes, {a.sum()} elements with a bead direction ({s['aligned_share_of_shell']:.0%} of shell)")
print(f"| | layerwise | CalculiX |\n|---|---|---|\n| Deflection at the load, mm | {-u[tip].mean():.5f} | {-u2[tip].mean():.5f} |")
print(f"| Peak stress, MPa | {np.abs(r['sig']).max():.3f} | {np.abs(S2).max():.3f} |")
print(f"| Largest element stress difference, any component | {np.abs(r['sig'] - S2).max() / np.abs(S2).max():.1e} of peak | |")
for nm, k in (("in-layer", "fi_in"), ("between-layer", "fi_il")): print(f"| Peak {nm} index (from each code's displacements) | {r[k].max():.4f} | {r2[k].max():.4f} |")
print(f"| Seconds | {t1:.1f} | {t2:.1f} |")
