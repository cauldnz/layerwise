"""Held displacements, isotropic parts, springs to ground and natural frequencies against CalculiX on the same mesh.
python validation/features_check.py [h]. The model is two_part_check's: a beam lying loose across two pillars of a base.
A: the beam's middle is moved down 0.3 mm (contact pairs + a held displacement).
B: the beam is an isotropic board, the base stands on springs, 200 N at mid-span (CalculiX: SPRING1 elements).
C: the base alone on those springs with 2 kg on the pillar tops: natural frequencies (CalculiX: our lumped masses as
   MASS elements, so the eigen-solve is compared, not the mass lumping).
D: a block against a push-only wall, one patch screwed, its far end moved 0.2 mm toward the wall and 0.1 mm down."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.dirname(__file__))
from layerwise import fea, materials
import ccx
h = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0; c = lambda mm: int(round(mm / h)); quiet = lambda *a: None; PETG = materials.material("PETG")
lab = np.zeros((c(40), c(12), c(16)), np.int32); lab[:, :, :c(4)] = 1; lab[:c(8), :, c(4):c(10)] = 1; lab[c(32):, :, c(4):c(10)] = 1; lab[:, :, c(10):] = 2
BOARD = dict(isotropic=True, E=2500.0, nu=0.3, rho=0.65)                     # round figures for a particleboard-like solid
def table(rows): print("| | layerwise | CalculiX |\n|---|---|---|"); [print(f"| {a} | {b} | {c_} |") for a, b, c_ in rows]
def model(parts=None, one=False):
    M = fea.Model(np.where(lab == 1, 1, 0) if one else lab, (0, 0, 0), h, 2, mat=PETG, sym_y=False, log=quiet, parts=parts); X = M.X; b2 = M.node_body == 1
    base = np.nonzero((X[:, 2] < 1e-9) & ~b2)[0]; top = b2 & (X[:, 2] > 16 - 1e-9); guide = np.nonzero(top & (np.abs(X[:, 0] - 20) < 1e-9))[0]
    return M, X, b2, base, guide, np.nonzero(top & (np.abs(X[:, 0] - 20) <= 2 + 1e-9))[0]
def joint(M): return abs(M.C[[b for a, b, _ in M.pairs]].sum())
def stress(M, u, S2): r = M.indices(u); return f"{np.abs(r['sig']).max():.2f}", f"{np.abs(S2).max():.2f}", f"{np.median(np.abs(r['sig'] - S2).max(1)) / np.abs(S2).max():.1e} of peak"

print(f"A: beam's middle moved down 0.3 mm, h = {h}")
M, X, b2, base, guide, load = model(); nd = 3 * M.nn; ub = np.zeros(nd); ub[3 * load + 2] = -0.3
fixed = np.concatenate([3 * base + d for d in range(3)] + [3 * guide, 3 * guide + 1, 3 * load + 2]); M.find_pairs(); M.tangent = 0.0; u = M.solve(fixed, np.zeros(nd), tol=1e-9, ubar=ub)
u2, S2, _ = ccx.same_mesh(M, fixed, np.zeros(nd), contact=ccx.pair_faces(M, 2), ubar=ub, forces=True); end = np.nonzero(b2 & (X[:, 2] < 10 + 1e-9) & (X[:, 0] < 1e-9))[0]; s = stress(M, u, S2)
table([("Force it takes, N", f"{-M.R[3 * load + 2].sum():.2f}", f"{-ccx.read_dat.RF[load, 2].sum():.2f}"), ("Force across the joint, N", f"{joint(M):.2f}", ""),
       ("Lift-off at the beam's end, mm", f"{u[3 * end + 2].mean():.4f}", f"{u2[3 * end + 2].mean():.4f}"), ("Peak stress, MPa", s[0], s[1]), ("Median element stress difference", s[2], "")])

print("\nB: isotropic board on a PETG base that stands on springs, 200 N at mid-span")
M, X, b2, base, guide, load = model([{}, dict(mat=BOARD)]); K3 = (300.0, 300.0, 2000.0); k = np.zeros(nd)
for d in range(3): k[3 * base + d] = K3[d] / len(base)
fixed = np.concatenate([3 * guide, 3 * guide + 1]); F = np.zeros(nd); F[3 * load + 2] = -200.0 / len(load); M.find_pairs(); M.tangent = 0.0; u = M.solve(fixed, F, tol=1e-9, spring=k)
u2, S2, _ = ccx.same_mesh(M, fixed, F, contact=ccx.pair_faces(M, 2), spring=k); s = stress(M, u, S2)
table([("Sag at the load, mm", f"{-u[3 * load + 2].mean():.4f}", f"{-u2[3 * load + 2].mean():.4f}"), ("Base sinks on its springs, mm (200 N / 2000 N/mm = 0.1)", f"{-u[3 * base + 2].mean():.4f}", f"{-u2[3 * base + 2].mean():.4f}"),
       ("Force in the springs, N", f"{M.R[3 * base + 2].sum():.2f}", "200 applied"), ("Board's end moves up, mm", f"{u[3 * end + 2].mean():.4f}", f"{u2[3 * end + 2].mean():.4f}"),
       ("Peak stress, MPa", s[0], s[1]), ("Median element stress difference", s[2], "")])

print("\nC: the base alone on the same springs, 2 kg on the pillar tops: natural frequencies, Hz")
M, X, b2, base, guide, load = model(one=True); n1 = 3 * M.nn; k = np.zeros(n1); tops = X[:, 2] > 10 - 1e-9; mass = M.dof_mass([(2.0, tops)]); F = np.zeros(n1); F[3 * base + 2] = -1.0; none = np.array([], int)
for d in range(3): k[3 * base + d] = K3[d] / len(base)
M.solve(none, F, spring=k, modal=(mass, 6)); ours = list(M.hz); ccx.same_mesh(M, none, F, spring=k, mass=mass, freq=6); theirs = list(ccx.read_dat.hz)
os.environ["LAYERWISE_CORE"] = "off"; M.solve(none, F, spring=k, modal=(mass, 6)); del os.environ["LAYERWISE_CORE"]
print("| Mode | layerwise core | layerwise without the core | CalculiX |\n|---|---|---|---|"); [print(f"| {i + 1} | {a:.3f} | {b:.3f} | {c_:.3f} |") for i, (a, b, c_) in enumerate(zip(ours, M.hz, theirs))]

print("\nD: block against a push-only wall, one patch screwed, its free end moved 0.1 mm down")
M = fea.Model(np.ones((c(30), c(12), c(16)), bool), (0, 0, 0), h, 2, mat=PETG, sym_y=False, log=quiet); X = M.X; nd = 3 * M.nn
wall = np.nonzero(X[:, 0] > 30 - 1e-9)[0]; screw = wall[(np.abs(X[wall, 2] - 12) <= 2 + 1e-9) & (np.abs(X[wall, 1] - 6) <= 2 + 1e-9)]; end = np.nonzero(X[:, 0] < 1e-9)[0]
ub = np.zeros(nd); ub[3 * end + 2] = -0.1; fixed = np.concatenate([3 * screw + d for d in range(3)] + [3 * end + 2]); cd = 3 * np.setdiff1d(wall, screw)
u = M.solve(fixed, np.zeros(nd), contact=(cd, -1.0, cd[:0]), tol=1e-9, ubar=ub); u2, S2, _ = ccx.same_mesh(M, fixed, np.zeros(nd), wall=ccx.voxel_wall(M, wall, 0, 1), ubar=ub, forces=True); s = stress(M, u, S2)
table([("Force it takes, N", f"{-M.R[3 * end + 2].sum():.2f}", f"{-ccx.read_dat.RF[end, 2].sum():.2f}"), ("Wall pushes back, N", f"{-M.R[cd].sum():.2f}", ""), ("Wall nodes in contact", f"{int(M.act[cd].sum())} of {len(cd)}", ""),
       ("Free end moves along x, mm", f"{u[3 * end].mean():.5f}", f"{u2[3 * end].mean():.5f}"), ("Peak stress, MPa", s[0], s[1]), ("Median element stress difference", s[2], "")])
