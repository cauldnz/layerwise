"""Several push-only planes in one case (issue #35), against CalculiX on the same mesh.

A 20 x 10 x 10 mm block sits in a slot: a floor under it and a wall at each end, all three able to push only. It is
loaded on one end of its top face, down and towards the far wall, so it bears on the floor and that wall and comes off
the near wall. CalculiX does each linear solve; the loop that decides which nodes bear is the node-by-node one
layerwise uses (hold a node that moves into a plane, let go of one the plane would have to pull).

    python validation/multi_push_check.py
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ccx
from layerwise import fea

h = 1.0; M = fea.Model(np.ones((20, 10, 10), bool), (0, 0, 0), h, 2, sym_y=False, log=lambda *a: None); X = M.X; nd = 3 * M.nn
planes = [("floor", 2, X[:, 2] < 1e-9, 1.0), ("near wall", 0, X[:, 0] < 1e-9, 1.0), ("far wall", 0, X[:, 0] > 20 - 1e-9, -1.0)]
cd = np.concatenate([3 * np.nonzero(m)[0] + a for _, a, m, _ in planes]); sg = np.concatenate([np.full(int(m.sum()), s) for _, _, m, s in planes])
guide = np.nonzero((np.abs(X[:, 0] - 10) < 1.1) & (np.abs(X[:, 1] - 5) < 2.1) & (X[:, 2] < 1e-9))[0]; fixed = 3 * guide + 1           # stops it sliding along y, nothing else
top = np.nonzero((X[:, 2] > 10 - 1e-9) & (X[:, 0] > 12 - 1e-9))[0]; F = np.zeros(nd); F[3 * top + 2] = -100.0 / len(top); F[3 * top] = 30.0 / len(top)

u = M.solve(fixed, F, contact=(cd, sg, cd), tol=1e-9); ours = M.act[cd].copy(); R = M.R

act = np.ones(len(cd), bool)                                                  # the same start: bearing everywhere
for it in range(30):
    u2, S2, _ = ccx.same_mesh(M, np.concatenate([fixed, cd[act]]), F, forces=True); RF = ccx.read_dat.RF.ravel() - F     # CalculiX prints K u at a held node; the support force is that less the load applied there
    rel = act & (RF[cd] * sg < -1e-9); add = ~act & (u2[cd] * sg < -1e-7); print(f"  CalculiX pass {it}: {act.sum()} bearing, release {rel.sum()}, add {add.sum()}")
    if rel.sum() + add.sum() == 0: break
    act = (act & ~rel) | add

print(f"{len(M.en)} elements. Nodes bearing: ours {ours.sum()}, CalculiX {act.sum()}, differing {int((ours != act).sum())}")
o = 0
for name, a, m, s in planes:
    k = int(m.sum()); print(f"  {name:9s} force on the block: ours {R[cd[o:o + k]].sum():8.3f} N, CalculiX {RF[cd[o:o + k]][act[o:o + k]].sum():8.3f} N; bearing {ours[o:o + k].sum()} / {act[o:o + k].sum()} of {k} nodes"); o += k
print(f"  largest displacement: ours {np.abs(u).max():.6f} mm, CalculiX {np.abs(u2).max():.6f} mm; largest difference {np.abs(u - u2).max():.2e} mm")
r, r2 = M.indices(u), M.indices(u2); print(f"  peak in-layer index: ours {r['fi_in'].max():.5f}, CalculiX displacements through our stress routine {r2['fi_in'].max():.5f}")
