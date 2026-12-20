"""Cross-checks against CalculiX (ccx), an established open-source structural FEA code.

same_mesh(): our voxel model, element for element, solved by ccx (C3D8). Checks our stiffness, assembly and solve.
tet_mesh(): the same part meshed independently with 10-node tetrahedra (gmsh), walls/skins/infill assigned from a fine
voxel map. Checks what the voxel grid itself costs.
Needs `ccx` on the path (Debian/Ubuntu: apt install calculix-ccx) and, for tet_mesh, `pip install gmsh`."""
import os, subprocess, tempfile, numpy as np

def engineering_constants(mat, b, scale=1.0):
    Ep, Ez, nu = mat["Ep"] * scale, mat["Ez"] * scale, mat["nu"]; E = [Ep, Ep, Ep]; E[b] = Ez
    Gp = Ep / (2 * (1 + nu)); Gz = mat["Gz_factor"] * Ez / (2 * (1 + nu)); G = lambda i, j: Gz if b in (i, j) else Gp
    return [E[0], E[1], E[2], nu * E[0] / Ep, nu * E[0] / Ep, nu * E[1] / Ep, G(0, 1), G(0, 2), G(1, 2)]

def _material(f, name, c):
    f.write(f"*MATERIAL, NAME={name}\n*ELASTIC, TYPE=ENGINEERING CONSTANTS\n" + ", ".join(f"{v:.9g}" for v in c[:8]) + f",\n{c[8]:.9g}, 0\n")

def write_inp(path, X, elems, etype, sets, mats, fixed_dofs, F, buckle=0, wall=None, pressure=None, forces=False, contact=None, orient=None):
    """sets: {name: element index array}; mats: {name: 9 engineering constants}; fixed_dofs, F in our 3*node+dir numbering.
    orient: {name: 3x3 whose first two columns are the material's axes 1 and 2 in global coordinates} (default: global).
    wall: (node ids, axis, side, faces) for a push-only support: the wall lies on the +side (1) or -side (-1) of those nodes;
    faces is a list of (element index, ccx face label) that make up the part's contact surface."""
    with open(path, "w") as f:
        f.write("*NODE, NSET=NALL\n"); f.writelines(f"{i + 1}, {p[0]:.9g}, {p[1]:.9g}, {p[2]:.9g}\n" for i, p in enumerate(X))
        for name, idx in sets.items():
            f.write(f"*ELEMENT, TYPE={etype}, ELSET={name}\n"); f.writelines(f"{e + 1}, " + ", ".join(str(n + 1) for n in elems[e]) + "\n" for e in idx)
        f.write("*ELSET, ELSET=EALL\n" + "\n".join(sets) + "\n")
        if wall is not None:                                                 # push-only support: frictionless contact with a fixed block
            nodes, axis, side, faces = wall; n0 = len(X); e0 = len(elems); o = [i for i in range(3) if i != axis]
            lo = X[nodes].min(0) - 2.0; hi = X[nodes].max(0) + 2.0; at = X[nodes][:, axis].mean(); far = at + side * 5.0
            def corner(c, i, j): q = [0.0, 0.0, 0.0]; q[axis] = c; q[o[0]] = (lo, hi)[i][o[0]]; q[o[1]] = (lo, hi)[j][o[1]]; return q
            ring = [(0, 0), (1, 0), (1, 1), (0, 1)]; pts = [corner(at, i, j) for i, j in ring] + [corner(far, i, j) for i, j in ring]
            v = np.array(pts); order = list(range(8))
            if np.linalg.det(np.array([v[1] - v[0], v[3] - v[0], v[4] - v[0]])) < 0: order = [0, 3, 2, 1, 4, 7, 6, 5]
            f.write("*NODE, NSET=NBLOCK\n"); f.writelines(f"{n0 + i + 1}, {q[0]:.9g}, {q[1]:.9g}, {q[2]:.9g}\n" for i, q in enumerate(pts))
            f.write(f"*ELEMENT, TYPE=C3D8, ELSET=EBLOCK\n{e0 + 1}, " + ", ".join(str(n0 + k + 1) for k in order) + "\n")
            f.write("*SURFACE, NAME=SWALL\n" + f"{e0 + 1}, S1\n" + "*SURFACE, NAME=SPART\n"); f.writelines(f"{e + 1}, {lab}\n" for e, lab in faces)
            f.write("*CONTACT PAIR, INTERACTION=WALL, TYPE=SURFACE TO SURFACE\nSPART, SWALL\n*SURFACE INTERACTION, NAME=WALL\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n1.e5\n")
            f.write("*MATERIAL, NAME=BLOCK\n*ELASTIC\n210000, 0.3\n*SOLID SECTION, ELSET=EBLOCK, MATERIAL=BLOCK\n*BOUNDARY\nNBLOCK, 1, 3, 0\n")
        if contact is not None:                                              # two face lists, (element, label) each: slave, master
            for nm, faces in zip(("SA", "SB"), contact): f.write(f"*SURFACE, NAME={nm}\n"); f.writelines(f"{e + 1}, {lab}\n" for e, lab in faces)
            f.write("*CONTACT PAIR, INTERACTION=PARTS, TYPE=SURFACE TO SURFACE\nSA, SB\n*SURFACE INTERACTION, NAME=PARTS\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n1.e5\n")
        for name, c in mats.items():
            _material(f, name, c); R = (orient or {}).get(name)
            if R is not None: f.write(f"*ORIENTATION, NAME=O{name}\n" + ", ".join(f"{v:.9g}" for v in list(R[:, 0]) + list(R[:, 1])) + "\n")
            f.write(f"*SOLID SECTION, ELSET={name}, MATERIAL={name}" + (f", ORIENTATION=O{name}\n" if R is not None else "\n"))
        f.write("*BOUNDARY\n"); f.writelines(f"{d // 3 + 1}, {d % 3 + 1}, {d % 3 + 1}, 0\n" for d in np.unique(fixed_dofs))
        f.write("*STEP\n*STATIC\n*CLOAD\n"); nz = np.nonzero(F)[0]; f.writelines(f"{d // 3 + 1}, {d % 3 + 1}, {F[d]:.12g}\n" for d in nz)
        if pressure is not None: f.write("*DLOAD\n"); f.writelines(f"{e + 1}, P{lab[1:]}, {pressure[1]:.9g}\n" for e, lab in pressure[0])
        f.write("*NODE PRINT, NSET=NALL\nU\n" + ("*NODE PRINT, NSET=NALL\nRF\n" if forces else "") + "*EL PRINT, ELSET=EALL, GLOBAL=YES\nS\n*END STEP\n")
        if buckle: f.write(f"*STEP\n*BUCKLE\n{buckle}\n*CLOAD\n"); f.writelines(f"{d // 3 + 1}, {d % 3 + 1}, {F[d]:.12g}\n" for d in nz); f.write("*END STEP\n")

def run(path, threads=2):
    job = path[:-4]; env = dict(os.environ, OMP_NUM_THREADS=str(threads), CCX_NPROC_EQUATION_SOLVER=str(threads))
    p = subprocess.run(["ccx", "-i", os.path.basename(job)], cwd=os.path.dirname(job), env=env, capture_output=True, text=True)
    if not os.path.exists(job + ".dat"): raise RuntimeError(p.stdout[-2000:])
    return job + ".dat", p.stdout

def read_dat(dat, nn, ne, nip):
    """nodal displacements (nn x 3), element stress averaged over its integration points (ne x 6, ours order xx yy zz xy yz zx),
    buckling factors."""
    U = np.zeros((nn, 3)); S = np.zeros((ne, 6)); mode = None; fac = []; read_dat.RF = RF = np.zeros((nn, 3))
    for line in open(dat):
        t = line.split()
        if not t: continue
        if t[0] == "displacements": mode = "u"; continue
        if t[0] == "forces": mode = "f"; continue
        if t[0] == "stresses": mode = "s"; S[:] = 0; continue                 # a contact run prints every increment: keep the last
        if t[0] == "B" and "U" in t: mode = "b"; continue
        if mode == "b":
            if len(t) == 2 and t[0].isdigit(): fac.append(float(t[1]))
            continue
        if not t[0].isdigit(): continue
        if mode == "f" and len(t) == 4: RF[int(t[0]) - 1] = [float(v) for v in t[1:]]
        if mode == "u" and len(t) == 4: U[int(t[0]) - 1] = [float(v) for v in t[1:]]
        if mode == "s" and len(t) == 8: sxx, syy, szz, sxy, sxz, syz = [float(v) for v in t[2:]]; S[int(t[0]) - 1] += np.array([sxx, syy, szz, sxy, syz, sxz]) / nip
    return U, S, fac

def same_mesh(M, fixed, F, buckle=0, workdir=None, wall=None, contact=None):
    """Solve model M (layerwise.fea.Model) in ccx on the identical mesh: one element set per class of M, each with its
    own engineering constants in the print's axes and a CalculiX *ORIENTATION that points those axes (build axis, bead
    direction). Returns u (as ours), centre stress in global axes, buckling factors."""
    from layerwise import fea
    d = workdir or tempfile.mkdtemp(); p = os.path.join(d, "same.inp"); sets, mats, orient = {}, {}, {}
    for i, c in enumerate(M.classes):
        E, nu, G = fea.ortho(M.parts[c["part"]]["mat"], c["angle"] is not None); nm = f"C{i}"
        sets[nm] = np.nonzero(M.ecls == i)[0]; mats[nm] = [c["scale"] * e for e in E] + list(nu) + [c["scale"] * g for g in G]; orient[nm] = c["R"]
    write_inp(p, M.X, M.en, "C3D8", sets, mats, fixed, F, buckle, wall, contact=contact, orient=orient); dat, out = run(p); same_mesh.log = out; U, S, fac = read_dat(dat, M.nn, len(M.en), 8)
    return U.ravel(), S, fac

HEX_FACE = {(0, -1): "S6", (0, 1): "S4", (1, -1): "S3", (1, 1): "S5", (2, -1): "S1", (2, 1): "S2"}

def voxel_wall(M, nodes, axis, side):
    """the wall tuple for write_inp: element faces of voxel model M that lie wholly on the given wall nodes."""
    on = np.zeros(M.nn, bool); on[nodes] = True; cnt = on[M.en].sum(1); els = np.nonzero(cnt >= 4)[0]
    return (nodes, axis, side, [(e, HEX_FACE[(axis, side)]) for e in els])

TET_FACE = {"S1": (0, 1, 2), "S2": (0, 3, 1), "S3": (1, 3, 2), "S4": (2, 3, 0)}

def tet_faces(tets, on):
    """(element, face label) for every tet face whose three corner nodes are all flagged in `on`."""
    out = []
    for lab, c in TET_FACE.items(): out += [(int(e), lab) for e in np.nonzero(on[tets[:, c]].all(1))[0]]
    return out

def weighted_percentile(v, w, pct):
    o = np.argsort(v); c = np.cumsum(w[o]); return float(v[o][np.searchsorted(c, pct / 100 * c[-1])])

def push_only(path, X, elems, etype, sets, mats, fixed_dofs, F, nodes, axis, side, nip, pressure=None, log=print):
    """A push-only wall on `nodes` by the same node-by-node active set layerwise uses, with CalculiX doing each linear
    solve: hold a node once it moves into the wall, let it go once the wall would have to pull on it.
    (CalculiX's own surface contact is used for the same-mesh check; on quadratic tetrahedra it left the face stuck
    to the wall in our runs, so the independent check uses this loop.)"""
    act = np.zeros(len(X), bool)
    for it in range(20):
        write_inp(path, X, elems, etype, sets, mats, np.concatenate([fixed_dofs, 3 * np.nonzero(act)[0] + axis]), F, pressure=pressure, forces=True)
        dat, _ = run(path); U, S, _ = read_dat(dat, len(X), len(elems), nip); RF = read_dat.RF
        rel = act & (RF[:, axis] * side > 1e-9); add = np.zeros(len(X), bool); add[nodes] = U[nodes, axis] * side > 1e-7; add &= ~act
        log(f"    pass {it}: {act.sum()} held, release {rel.sum()}, add {add.sum()}")
        if rel.sum() + add.sum() <= max(1, 0.02 * act.sum()): break
        act = (act & ~rel) | add
    return U, S, act

def pair_faces(M, axis):
    """(upper-part faces, lower-part faces) for CalculiX from M.pairs along one axis: cell faces whose four nodes are all paired."""
    lo = np.zeros(M.nn, bool); up = np.zeros(M.nn, bool)
    for a, b, _ in M.pairs:
        if a % 3 == axis: lo[int(a) // 3] = True; up[int(b) // 3] = True
    f = lambda on, side: [(int(e), HEX_FACE[(axis, side)]) for e in np.nonzero(on[M.en].sum(1) >= 4)[0]]
    return f(up, -1), f(lo, 1)
