"""Two printed parts: a beam lying loose across two pillars of a base, pushed down at mid-span. The beam bends, bears on
the pillars' inner edges and lifts off their outer edges. Our contact pairs against CalculiX's surface contact, same mesh.
python validation/two_part_check.py [h] [mixed]: `mixed` prints the base in PETG with z up and the beam in a soft
material (SOFT below, made-up round figures) with x up, to check a build axis and material per part."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.dirname(__file__))
from layerwise import fea, materials
import ccx
h = float(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != "mixed" else 1.0; c = lambda mm: int(round(mm / h))
lab = np.zeros((c(40), c(12), c(16)), np.int32); lab[:, :, :c(4)] = 1; lab[:c(8), :, c(4):c(10)] = 1; lab[c(32):, :, c(4):c(10)] = 1; lab[:, :, c(10):] = 2
SOFT = dict(Ep=120.0, Ez=90.0, nu=0.45, Gz_factor=0.85, Xt=30.0, Zt=18.0, S=14.0, rho=1.2e-3); mixed = "mixed" in sys.argv
M = fea.Model(lab, (0, 0, 0), h, 2, mat=materials.material("PETG"), sym_y=False, log=lambda *a: None, parts=[{}, dict(build=0, mat=SOFT)] if mixed else None); X = M.X; b2 = M.node_body == 1
base = np.nonzero((X[:, 2] < 1e-9) & ~b2)[0]; guide = np.nonzero(b2 & (np.abs(X[:, 0] - 20) < 1e-9) & (X[:, 2] > 16 - 1e-9))[0]
load = np.nonzero(b2 & (X[:, 2] > 16 - 1e-9) & (np.abs(X[:, 0] - 20) <= 2 + 1e-9))[0]
fixed = np.concatenate([3 * base + d for d in range(3)] + [3 * guide, 3 * guide + 1]); F = np.zeros(3 * M.nn); F[3 * load + 2] = -200.0 / len(load)
M.find_pairs(); M.tangent = 0.0; t = time.time(); u = M.solve(fixed, F, tol=1e-9); t1 = time.time() - t
pz = [(a, b) for a, b, _ in M.pairs]; closed = int(M.closed.sum()); force = -M.C[[b for a, b in pz]].sum()
print(f"ours: sag {-u[3 * load + 2].mean():.4f}, {closed} of {len(M.pairs)} pairs closed, {len(M.core_info[chr(112)+"asses"])} passes, {M.core_info[chr(99)+"g_total"]} cg its, {t1:.1f}s", flush=True)
t = time.time(); u2, S2, _ = ccx.same_mesh(M, fixed, F, contact=ccx.pair_faces(M, 2)); t2 = time.time() - t; r = M.indices(u)
print(f"h {h}: {len(M.en)} elements, {len(M.pairs)} pairs, {closed} closed, {M.core_info['cg_total']} cg its")
print(f"| | layerwise | CalculiX |\n|---|---|---|\n| Sag at the load, mm | {-u[3 * load + 2].mean():.4f} | {-u2[3 * load + 2].mean():.4f} |")
back = np.nonzero(b2 & (X[:, 2] < 10 + 1e-9) & (X[:, 0] < 1e-9))[0]
print(f"| Lift-off at the beam's end, mm | {u[3 * back + 2].mean():.4f} | {u2[3 * back + 2].mean():.4f} |")
for nm, k in (("base", 0), ("beam", 1)): e = M.ebody == k; print(f"| Peak stress in the {nm}, MPa | {np.abs(r['sig'][e]).max():.2f} | {np.abs(S2[e]).max():.2f} |")
print(f"| Median element stress difference | {np.median(np.abs(r['sig'] - S2).max(1)) / np.abs(S2).max():.1e} of peak | |")
print(f"| Force across the joint, N | {abs(force):.2f} | 200 applied |\n| Seconds | {t1:.1f} | {t2:.1f} |")
