"""The example L-bracket three ways: our voxel solver, CalculiX on the same voxels, CalculiX on an independent
tetrahedral mesh. Run: python validation/l_bracket_check.py [build axis x|y|z]  (a few minutes)."""
import json, os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, os.path.dirname(__file__))
from scipy.spatial import cKDTree
from layerwise import fea, materials, case as C
from layerwise.voxelise import voxelise, load
import ccx

here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); cs = json.load(open(os.path.join(here, "case.json")))
mesh, _ = load(os.path.join(here, "l_bracket.stl")); mat = materials.material("PETG"); P = 100.0
pr = dict(fea.PRINT); pr.update(cs["print"]); pr["infill_E"] = round(0.5 * pr["infill"] + 1.6 * pr["infill"] ** 2, 3)
b = "xyz".index(sys.argv[1]) if len(sys.argv) > 1 else 1

def failure(sig, shell, ok, w=None):
    """Use the production percentile for voxels and weight unequal tetrahedra by volume."""
    p, q = [a for a in range(3) if a != b]; sh = {(0, 1): 3, (1, 2): 4, (0, 2): 5}
    sn = sig[:, b]; tau = np.hypot(sig[:, sh[tuple(sorted((b, p)))]], sig[:, sh[tuple(sorted((b, q)))]])
    m_, r_ = (sig[:, p] + sig[:, q]) / 2, np.hypot((sig[:, p] - sig[:, q]) / 2, sig[:, sh[(p, q)]]); s1, s2 = m_ + r_, m_ - r_
    fin = np.maximum(np.maximum(s1, 0) / mat["Xt"], np.sqrt(np.maximum(s1, 0) * np.maximum(-s2, 0)) / mat["Sp"]); fil = np.hypot(np.maximum(sn, 0) / mat["Zt"], tau / mat["S"]); m = shell & ok
    if w is None:
        result = C.first_failure(dict(fi_in=fin, fi_il=fil), m, P)
        return result["first_failure_N"], result["governs"]
    def percentile(index):
        positive = m & (index > 0)
        return ccx.weighted_percentile(index[positive], w[positive], 99.8) if positive.any() else 0.0
    a, c = percentile(fin), percentile(fil)
    return P / max(a, c), "between layers" if c >= a else "in-layer"

rows = []
for h in (1.5, 1.0, 0.75):
    solid, lo = voxelise(mesh, h); M = fea.Model(solid, lo, h, b, mat=mat, pr=pr, sym_y=False, log=lambda *a: None)
    ms = C.select(M, cs["supports"][0]["where"]); mw = C.select(M, cs["supports"][1]["where"]); ml = C.select(M, cs["loads"][0]["where"])
    fixed = np.concatenate([3 * np.nonzero(ms)[0] + d for d in range(3)]); cd = 3 * np.nonzero(mw)[0]; tip = 3 * np.nonzero(ml)[0] + 2
    F = np.zeros(3 * M.nn); F[tip] = -P / ml.sum()
    t = time.time(); u = M.solve(fixed, F, contact=(cd, -1.0, cd[:0]), tol=1e-9); t1 = time.time() - t; r = M.indices(u)
    # Use the same exclusion mask for both solvers so the comparison isolates stress differences.
    ok = cKDTree(M.X[ms | ml]).query(M.ec)[0] >= cs.get("exclude_radius", 2.5)
    bearing = mw & M.act[0::3]
    ok &= ~bearing[M.en].any(axis=1)
    f1, g1 = failure(r["sig"], M.isshell, ok); rows.append((f"ours, {h} mm voxels", len(M.en), u[tip].mean(), f1, g1, t1))
    if h >= 1.0:
        t = time.time(); u2, S2, _ = ccx.same_mesh(M, fixed, F, wall=ccx.voxel_wall(M, np.nonzero(mw)[0], 0, 1)); t2 = time.time() - t
        f2, g2 = failure(S2, M.isshell, ok); rows.append((f"CalculiX, same {h} mm voxels", len(M.en), u2[tip].mean(), f2, g2, t2))
    print(rows[-1], flush=True)

import gmsh
fine = 0.25; sf, lof = voxelise(mesh, fine); shell_f = fea.as_printed(sf, fine, b, pr)
for size in (2.0, 1.5):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); o = gmsh.model.occ
    wall = o.addBox(54, 0, 0, 6, 30, 60); shelf = o.addBox(0, 0, 54, 60, 30, 6); body, _ = o.fuse([(3, wall)], [(3, shelf)])
    h1 = o.addCylinder(50, 15, 18, 14, 0, 0, 3.1); h2 = o.addCylinder(18, 15, 50, 0, 0, 14, 3.1); o.cut(body, [(3, h1), (3, h2)]); o.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", size); gmsh.option.setNumber("Mesh.MeshSizeMin", size / 3); gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 16)
    gmsh.option.setNumber("Mesh.ElementOrder", 2); gmsh.option.setNumber("Mesh.SecondOrderLinear", 1); gmsh.model.mesh.generate(3)
    tags, X, _ = gmsh.model.mesh.getNodes(); X = X.reshape(-1, 3); idx = np.zeros(int(tags.max()) + 1, int); idx[tags.astype(int)] = np.arange(len(tags))
    tets = idx[gmsh.model.mesh.getElementsByType(11)[1].astype(int)].reshape(-1, 10); tri = idx[gmsh.model.mesh.getElementsByType(9)[1].astype(int)].reshape(-1, 6); gmsh.finalize()
    tets = tets[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]                           # gmsh -> CalculiX mid-edge order
    surf = np.zeros(len(X), bool); surf[tri.ravel()] = True; cen = X[tets[:, :4]].mean(1)
    v = X[tets[:, :4]]; vol = np.abs(np.einsum("ij,ij->i", np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), v[:, 3] - v[:, 0])) / 6
    ijk = np.clip(((cen - lof) / fine).astype(int), 0, np.array(sf.shape) - 1); shell = shell_f[ijk[:, 0], ijk[:, 1], ijk[:, 2]]
    r_s = np.hypot(X[:, 1] - 15, X[:, 2] - 18); ms = surf & (r_s <= 6.5) & (X[:, 0] >= 54 - 1e-6); mw = np.abs(X[:, 0] - 60) < 1e-6
    ml = (np.abs(X[:, 2] - 60) < 1e-6) & (np.hypot(X[:, 0] - 18, X[:, 1] - 15) <= 6.5)
    lf = ccx.tet_faces(tets, ml); area = 0.0
    for e, lab in lf: q = X[tets[e, list(ccx.TET_FACE[lab])]]; area += 0.5 * np.linalg.norm(np.cross(q[1] - q[0], q[2] - q[0]))
    fixed = np.concatenate([3 * np.nonzero(ms)[0] + d for d in range(3)]); d = "/tmp/ccx_tet"; os.makedirs(d, exist_ok=True); p = os.path.join(d, "tet.inp")
    sets = {"SHELL": np.nonzero(shell)[0], "INFILL": np.nonzero(~shell)[0]}
    mats = {"SHELL": ccx.engineering_constants(mat, b), "INFILL": ccx.engineering_constants(mat, b, pr["infill_E"])}
    t = time.time(); U, S, act = ccx.push_only(p, X, tets, "C3D10", sets, mats, fixed, np.zeros(3 * len(X)), np.nonzero(mw & ~ms)[0], 0, 1, 4, pressure=(lf, P / area), log=lambda *a: None); t3 = time.time() - t
    ok = cKDTree(X[ms | ml]).query(cen)[0] >= cs.get("exclude_radius", 2.5)
    ok &= ~act[tets].any(axis=1)
    f3, g3 = failure(S, shell, ok, vol)
    mass = mat["rho"] * (vol[shell].sum() + pr["infill"] * vol[~shell].sum())
    rows.append((f"CalculiX, {size} mm quadratic tets", len(tets), U[ml, 2].mean(), f3, g3, t3)); print(rows[-1], f"mass {mass:.2f} g, load area {area:.1f} mm2", flush=True)

print(f"\nL-bracket, build axis {'xyz'[b]}, {P:.0f} N on the shelf hole\n| Solver and mesh | Elements | Sag at the load, mm | First failure, N | Governs | Seconds |\n|---|---|---|---|---|---|")
for n, ne, sag, f, g, t in rows: print(f"| {n} | {ne} | {-sag:.3f} | {f:.0f} | {g} | {t:.0f} |")
