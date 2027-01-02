"""Layer-aware voxel FEA for FDM-printed parts.

1. As-printed structure for a build axis, without a slicer: each layer gets its perimeter walls (in-layer distance to
   the outline <= wall count x line width) and top/bottom skins (air within N layers above or below). The rest is
   sparse infill: reduced stiffness, no strength credit. Mass falls out of this.
2. Stiffness transversely isotropic about the build axis; each part may have its own build axis and material. Where
   G-code gives a cell one clear bead direction, that cell is orthotropic: stiff and strong along the bead.
3. Two strength checks per shell element, in the element's own print axes: in the layer and between layers
   (Model.indices).
4. Linear eigenvalue buckling about a solved load case, and natural frequencies with lumped masses.
5. A part may instead be a plain isotropic solid (wood, metal): no layers, walls or infill.
Hex8 elements on a regular grid, multigrid-preconditioned CG, push-only supports by active set, springs to ground,
supports held at a given displacement. The solve runs in the
Rust core (core/, all cores) when it has been built, and in pyamg otherwise: same answers, see validation/.
The material is a dict from materials.material(family, level), with a source for every number.
"""
import json, math, os, subprocess, tempfile, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.ndimage as ndi

OFF = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
XI = 2.0 * OFF - 1

from . import materials as _materials

REQUIRED = ("Ep", "Ez", "nu", "Gz_factor", "Xt", "Zt", "S", "rho")
_keys = lambda ks: ", ".join(json.dumps(k) for k in ks)
BEAD = (("Ey", "Ez"), ("Yt", "Zt"), ("Sy", "S"))                             # across-bead figures and the across-layer ones they default to


def override(m, over):
    """A family's dict with some figures replaced (`over`, rho in g/mm3). Nothing else moves with them, except that an
    across-bead figure not given follows its across-layer one, and in-layer shear strength its tensile one, as in the family."""
    was = m.get("Sp", 0) / m["Xt"]; m = _materials.Material(m, **over); m["provenance"] = dict(m.get("provenance", {}), **{k: "the case's own figure" for k in over})
    for k, z in BEAD:
        if z in over and k not in over: m[k] = m[z]; m["provenance"][k] = f"= {z}, the case's own figure"
    if "Xt" in over and "Sp" not in over and was: m["Sp"] = was * m["Xt"]; m["provenance"]["Sp"] = f"{was:.3f} x Xt, the case's own figure"
    m["source"] = f"{m['source']}, with the case's own {', '.join(over)}"; m["overrides"] = over; return m


def resolve_material(mat=None, log=None):
    """None -> PETG median; a family name -> its median; a dict of the user's own figures is checked and turned into
    what the solver reads. Density comes in as g/cm3 and leaves as g/mm3, the unit every dict past this point is in
    (so is a dict from materials.material, which passes through). A printed dict's rho under 0.02 can only be the
    g/mm3 this took before issue 78: it is read as that, and `log` is told.
    {"base": "PETG", "Xt": 50} is that family with the figures given put in place of its own.
    {"isotropic": true, "E": MPa, "nu": .., "rho": g/cm3, "strength": MPa (optional)} is a part that is not printed:
    the same in every direction, solid, checked against `strength` (largest principal tension) only if it is given."""
    if mat is None: mat = "PETG"
    if isinstance(mat, str): return _materials.material(mat)
    if isinstance(mat, _materials.Material): return mat
    material_meta = ("Sp", "creep_60s_factor", "heat_limit_C", "torque_layer_ratio", "family", "level",
                     "anchor", "source", "provenance", "warnings", "overrides")
    if "source" in mat and all(k in mat for k in ("family", "level", "anchor", "provenance", "warnings")):
        odd = [k for k in mat if k not in REQUIRED + tuple(k for k, _ in BEAD) + material_meta]
        missing = [k for k in REQUIRED if k not in mat]
        if odd: raise ValueError(f'material: unknown key {_keys(odd)} in a resolved-material dict.')
        if missing: raise ValueError(f'material: resolved-material dict lacks {_keys(missing)}.')
        if mat.get("rho") is not None and mat["rho"] >= 0.02:
            raise ValueError('material: a copied resolved-material dict uses "rho" in g/mm3, but this value looks like g/cm3. Use a named material with "base" overrides, or provide a custom dict without material metadata.')
        return _materials.Material(mat)
    if mat.get("isotropic"):
        odd = [k for k in mat if k not in ("isotropic", "E", "nu", "rho", "strength")]
        if odd: raise ValueError(f'material: unknown key {_keys(odd)} in an "isotropic" dict. The keys are "isotropic", "E", "nu", "rho" and "strength".')
        lacks = [k for k in ("E", "nu") if k not in mat]
        if lacks: raise ValueError(f'material: the "isotropic" dict lacks {_keys(lacks)}. It takes "E" (MPa), "nu", "rho" (g/cm3) and, to have it checked, "strength" (MPa).')
        if "base" in mat: raise ValueError('material: "base" starts from a printed family, so it cannot go with "isotropic"')
        X = float(mat.get("strength", math.inf)); return _materials.Material(mat, Ep=mat["E"], Ez=mat["E"], Gz_factor=1.0, Xt=X, Zt=X, S=X, rho=mat["rho"] * 1e-3 if mat.get("rho") is not None else None, source="the case's own figures")
    mat = dict(mat); figures = REQUIRED + ("Sp",) + tuple(k for k, _ in BEAD)
    if mat.get("rho") is not None:
        if mat["rho"] < 0.02 and log: log(f'material: "rho": {mat["rho"]:g} is read as g/mm3, the unit before this version ({1000 * mat["rho"]:g} g/cm3). Give "rho" in g/cm3.')
        if mat["rho"] >= 0.02: mat["rho"] *= 1e-3
    if "base" in mat:
        base = mat.pop("base"); odd = [k for k in mat if k not in figures]
        if not isinstance(base, str): raise ValueError(f'material: "base" takes the name of a family, such as "PETG"; got {json.dumps(base)}')
        if odd: raise ValueError(f'material: {_keys(odd)} cannot be put over "base": {json.dumps(base)}. The figures that can: {_keys(figures)}.')
        m = _materials.material(base); return override(m, mat) if mat else m
    missing = [k for k in REQUIRED if k not in mat]
    if missing: raise ValueError(f'material: the dict lacks {_keys(missing)}. A printed material takes {_keys(REQUIRED)} (MPa, "rho" in g/cm3; the table is in docs/materials.md). '
                                 'To give only some figures and take the rest from a family, add "base": "PETG" to the dict.')
    odd = [k for k in mat if k not in figures]
    if odd: raise ValueError(f'material: unknown key {_keys(odd)} in a printed-material dict. The figures that can be given are {_keys(figures)}.')
    return _materials.Material(mat, source="the case's own figures")


FORMAT = "LWS5"                # the problem-file tag this package writes; `layerwise-core --version` prints the one it reads
_core_checked = {}

def core_check(exe):
    """Stop with the fix if the built core is older than this checkout (a core from before the check prints no tag)."""
    if exe not in _core_checked:
        run = subprocess.run([exe, "--version"], capture_output=True, text=True); _core_checked[exe] = run.stdout.strip()
    if _core_checked[exe] != FORMAT:
        raise RuntimeError(f"The Rust core is older than this checkout (it reads {_core_checked[exe] or 'an earlier format'}, this package writes {FORMAT}). "
                           "Rebuild it: (cd core && cargo build --release). Do this after every git pull.")
    return exe

def core_path():
    """The Rust solver binary, if built: $LAYERWISE_CORE, or core/target/release next to the package."""
    p = os.environ.get("LAYERWISE_CORE") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "core", "target", "release", "layerwise-core" + (".exe" if os.name == "nt" else ""))
    return p if p != "off" and os.path.exists(p) else None

def solve_rate():
    """Elements per second for one solve: measured on the examples (two threads, 15,000 to 54,000 elements), or the Python solver."""
    return 6500 * (os.cpu_count() or 2) if core_path() else 850


PRINT = dict(line=0.45, walls=5, top=6, bottom=4, layer=0.2, infill=0.15, infill_E=0.08)


def infill_stiffness(f):
    """Sparse infill's stiffness next to solid plastic, from its density."""
    return np.where(np.asarray(f) >= 0.99, 1.0, np.minimum(1.0, 0.5 * np.asarray(f, float) + 1.6 * np.asarray(f, float) ** 2))

LEVELS = 8                     # wall-share steps for a sliced cell's stiffness (issue 93)
CHECK_AT = 0.25                # a sliced cell at least this much wall is checked for failure: over eight cases it moved least with the grid (issue 93)
BINS = 8                       # bead directions a cell can take: 22.5 degrees apart
VOIGT = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))


def ortho(m, bead=False):
    """Engineering constants in the print's own axes: 1 in the layer (along the bead when `bead`), 2 across it in the
    layer, 3 up through the layers. Returns E (3), nu (12, 13, 23), G (12, 13, 23). Without a bead direction the layer
    is the same in every in-layer direction. With one, across-bead figures come from Ey (default Ez: see materials)."""
    Ep, Ez, nu, k = m["Ep"], m["Ez"], m["nu"], m["Gz_factor"]; Ey = m.get("Ey", Ez) if bead else Ep; E = (Ep, Ey, Ez)
    G = ((k * Ey if bead else Ep) / (2 * (1 + nu)), k * Ez / (2 * (1 + nu)), k * Ez / (2 * (1 + nu)))
    return E, tuple(nu * E[i] / max(E[i], E[j]) for i, j in ((0, 1), (0, 2), (1, 2))), G


def frame(b, angle=0.0):
    """Columns: the print's axes 1, 2, 3 in mesh coordinates, for build axis b and an in-layer angle as the slicer
    sees it (slicer x and y are the two mesh axes that follow b in the order x, y, z, x)."""
    R = np.zeros((3, 3)); p, q = (b + 1) % 3, (b + 2) % 3; c, s = math.cos(angle), math.sin(angle)
    R[p, 0], R[q, 0], R[p, 1], R[q, 1], R[b, 2] = c, s, -s, c, 1.0; return R


def D_matrix(m, b, angle=None):
    """6x6 stiffness (xx,yy,zz,xy,yz,zx) in mesh axes for build axis b. angle None: transversely isotropic about b.
    An angle (radians, in the layer): orthotropic, stiff axis along the bead."""
    E, nu, G = ortho(m, angle is not None); S = np.diag([1 / E[0], 1 / E[1], 1 / E[2], 1 / G[0], 1 / G[2], 1 / G[1]])
    for (i, j), v in zip(((0, 1), (0, 2), (1, 2)), nu): S[i, j] = S[j, i] = -v / E[i]
    D = np.linalg.inv(S); R = frame(b, angle or 0.0); C = np.zeros((3, 3, 3, 3))
    for x, (i, j) in enumerate(VOIGT):
        for y, (k, l) in enumerate(VOIGT): C[i, j, k, l] = C[j, i, k, l] = C[i, j, l, k] = C[j, i, l, k] = D[x, y]
    C = np.einsum("ip,jq,kr,ls,pqrs->ijkl", R, R, R, R, C)
    return np.array([[C[i, j, k, l] for k, l in VOIGT] for i, j in VOIGT])


def B_at(q, h):
    dN = np.zeros((8, 3))
    for i in range(8):
        for d in range(3):
            o = [1 + XI[i, k] * q[k] for k in range(3)]; o[d] = XI[i, d]; dN[i, d] = o[0] * o[1] * o[2] / 8
    dN *= 2 / h; B = np.zeros((6, 24))
    for i in range(8):
        x, y, z = dN[i]
        B[0, 3*i] = x; B[1, 3*i+1] = y; B[2, 3*i+2] = z
        B[3, 3*i] = y; B[3, 3*i+1] = x; B[4, 3*i+1] = z; B[4, 3*i+2] = y; B[5, 3*i] = z; B[5, 3*i+2] = x
    return B


def Ke(D, h):
    g = 1 / math.sqrt(3); K = np.zeros((24, 24))
    for a in (-g, g):
        for b in (-g, g):
            for c in (-g, g):
                B = B_at((a, b, c), h); K += B.T @ D @ B * (h / 2) ** 3
    return K


def as_printed(solid, h, b, pr=PRINT, mirror_axis=None):
    """shell mask (walls + top/bottom) for build axis b. mirror_axis: a symmetry plane sits at index 0 of that axis."""
    s = solid
    if mirror_axis is not None: s = np.concatenate([np.flip(solid, mirror_axis), solid], mirror_axis)
    sl = np.moveaxis(s, b, 0); wall = np.zeros_like(sl)
    for k in range(sl.shape[0]):
        if sl[k].any(): wall[k] = sl[k] & (ndi.distance_transform_edt(np.pad(sl[k], 1))[1:-1, 1:-1] * h <= pr["walls"] * pr["line"] + 0.5 * h)
    cap = np.zeros_like(sl)
    for name, sgn in (("top", 1), ("bottom", -1)):
        for d in range(1, int(round(pr[name] * pr["layer"] / h)) + 1):
            sh = np.zeros_like(sl)
            if sgn > 0: sh[:-d] = sl[d:]
            else: sh[d:] = sl[:-d]
            cap |= sl & ~sh
    shell = np.moveaxis(wall | cap, 0, b)
    if mirror_axis is not None: shell = np.take(shell, range(solid.shape[mirror_axis], 2 * solid.shape[mirror_axis]), mirror_axis)
    return shell & solid


class Model:
    """parts: one dict per part label, any of build (axis 0..2), mat, pr; what is missing comes from build, mat, pr.
    fill: per cell, the density of its sparse infill (gcode.local_fill); without it each part has the one in its pr.
    bead: per cell, the bead direction bin (0..BINS-1, angle = bin x 180/BINS degrees as the slicer sees it) or -1."""
    def __init__(self, solid, lo, h, build, mat=None, pr=PRINT, sym_y=True, solid_print=False, log=print, shell=None, mass=None, parts=None, bead=None, dense=None, check_at=CHECK_AT, modifiers=None, fill=None):
        t0 = time.time(); self.h, self.lo, self.log = h, np.asarray(lo, float), log
        labels = np.asarray(solid).astype(np.int32); solid = labels > 0; self.labels = labels; self.nbody = int(labels.max()) if labels.size else 1   # bool, or 1..n per part
        self.parts = [dict(b=q.get("build", build), mat=resolve_material(q.get("mat", mat), log), pr=q.get("pr", pr)) for q in (parts or [{}] * self.nbody)]
        self.b, self.mat = self.parts[0]["b"], self.parts[0]["mat"]         # the first part's, for one-part callers
        self.solid = solid; n = np.array(solid.shape); self.n = n; self.sym_y = sym_y; self.pairs = None; self.ubar = self.spring = self.shapes = None
        if shell is not None: self.shell = shell & solid                    # from the slicer's G-code
        elif solid_print: self.shell = solid.copy()
        else:
            self.shell = np.zeros_like(solid)
            for b, q in enumerate(self.parts): self.shell |= labels == b + 1 if q["mat"].get("isotropic") else as_printed(labels == b + 1, h, q["b"], q["pr"], 1 if sym_y else None)
        rho = lambda q: _materials.STAND_IN_RHO if q["mat"]["rho"] is None else q["mat"]["rho"]      # case.run reports no mass for a part without a density
        soft = None if fill is None else infill_stiffness(fill)                 # per cell: how stiff its infill is next to solid
        if modifiers and shell is None:                                       # the estimate, with modifiers (modifiers.py): their walls, skins and infill in their cells
            dense = self.shell.astype(float); fill = np.zeros(labels.shape)
            soft = np.ones(labels.shape)
            for b, q in enumerate(self.parts): fill[labels == b + 1] = q["pr"]["infill"]; soft[labels == b + 1] = q["pr"]["infill_E"]
            fill[self.shell] = 1.0
            for mask, over, labs in modifiers:
                for b, q in enumerate(self.parts):
                    R = mask & (labels == b + 1)
                    if b + 1 not in labs or q["mat"].get("isotropic") or not R.any(): continue
                    pm = dict(q["pr"], **over); f = float(pm["infill"])
                    sm = as_printed(labels == b + 1, h, q["b"], pm, 1 if sym_y else None) & R; core = R & ~sm & ~self.shell
                    dense[sm] = 1.0; fill[sm] = 1.0; self.shell |= sm
                    if "infill" in over: soft[core] = infill_stiffness(f); fill[core] = f
        self.fill = np.where(self.shell, 1.0, fill if fill is not None else np.array([0.0] + [q["pr"]["infill"] for q in self.parts])[labels])   # how full each cell is, for sharing out the mass
        if fill is None: self.part_mass = [(2 if sym_y else 1) * rho(q) * h ** 3 * float((self.shell & (labels == b + 1)).sum() + q["pr"]["infill"] * (~self.shell & (labels == b + 1)).sum()) for b, q in enumerate(self.parts)]
        else: self.part_mass = [(2 if sym_y else 1) * rho(q) * h ** 3 * float(self.fill[labels == b + 1].sum()) for b, q in enumerate(self.parts)]
        self.mass = sum(self.part_mass) if mass is None else mass
        ei, ej, ek = np.nonzero(solid); self.eijk = (ei, ej, ek); ne = len(ei)
        gid = lambda i, j, k: (i * (n[1] + 1) + j) * (n[2] + 1) + k; NG = int(np.prod(n + 1)); self.NG = NG; self.ebody = labels[ei, ej, ek] - 1
        en = np.stack([gid(ei + o[0], ej + o[1], ek + o[2]) for o in OFF], 1) + self.ebody[:, None] * NG       # each part keeps its own copy of a shared grid point
        used, inv = np.unique(en, return_inverse=True); self.en = inv.reshape(ne, 8); nn = len(used); self.nn = nn; self.node_body = used // NG; self.used = used; used = used % NG
        ii = used // ((n[1] + 1) * (n[2] + 1)); jj = (used // (n[2] + 1)) % (n[1] + 1); kk = used % (n[2] + 1)
        self.X = self.lo + h * np.stack([ii, jj, kk], 1)
        # one class per (part, wall share, bead direction): its own stiffness, element matrix and axes. Without `dense` a cell is
        # shell or infill. With it (sliced: the share of the cell that is wall or skin plastic) the cell's stiffness is that share
        # of solid plus the rest as infill, in LEVELS steps: a yes/no cut at half moved whole rows of cells across it when the
        # grid moved a part of a cell, and first failure with them (issue 93).
        isshell = self.shell[ei, ej, ek]; lv = LEVELS if dense is not None else 1
        lvl = np.rint(np.clip(dense[ei, ej, ek], 0, 1) * lv).astype(int) if dense is not None else isshell.astype(int)
        ebin = np.where(lvl > 0, bead[ei, ej, ek], -1) if bead is not None else np.full(ne, -1)
        # the infill's stiffness has steps of its own, a tenth apart, each taken at the mean of its cells. As extra wall share it fell between
        # the LEVELS: 10% infill came out a third as stiff as it should, and dense infill was checked for failure as if it were wall (issue 136)
        ef = np.array([q["pr"]["infill_E"] for q in self.parts])[self.ebody] if soft is None else np.clip(soft[ei, ej, ek], 1e-3, 1.0); ef = np.where(ef > 0.97, 1.0, ef); step = 1.1; all_steps = True
        while True:
            fk = np.zeros(ne, int) if soft is None else np.rint(np.log(ef) / math.log(step)).astype(int); fk = np.where(ef == 1.0, 1, np.minimum(fk, 0))      # 1: solid
            fk = np.where(lvl >= (lv if all_steps else lv / 2), 2, fk)                                                                                     # 2: mostly wall, one mean for the part
            keys, self.ecls = np.unique(np.stack([self.ebody, lvl, ebin, fk], 1), axis=0, return_inverse=True)
            if len(keys) <= 255 or (lv == 1 and step > 2): break                    # too many classes for the core: coarser steps, infill first
            if all_steps: all_steps = False
            elif step < 2: step = step ** 1.6
            else: lvl = np.rint(lvl / lv * (lv // 2)).astype(int); lv //= 2
        ek_ = self.ebody * 4096 + fk; at, inv = np.unique(ek_, return_inverse=True); inv = inv.ravel(); mean = np.bincount(inv, ef) / np.bincount(inv); soft_of = dict(zip(at.tolist(), mean.tolist()))
        if len(keys) > 255: raise ValueError(f"{len(keys)} material classes; the solver takes 255")
        self.ecls = self.ecls.ravel(); self.classes = []
        for part, l, k, s in keys:
            q = self.parts[part]; ang = None if k < 0 else k * math.pi / BINS; w = l / lv; sc = w + (1 - w) * soft_of[int(part) * 4096 + int(s)]
            self.classes.append(dict(part=int(part), shell=bool(w >= check_at), wall=w, angle=ang, scale=sc, R=frame(q["b"], ang or 0.0), D=sc * D_matrix(q["mat"], q["b"], ang)))
        self.Dc = np.stack([c["D"] for c in self.classes]); self.Kc = np.stack([Ke(D, h) for D in self.Dc]); self._K = None
        self.scale = np.array([c["scale"] for c in self.classes])[self.ecls]; self.aligned = ebin >= 0
        self.isshell = np.array([c["shell"] for c in self.classes])[self.ecls] | (self.scale == 1.0)   # checked for failure; full infill counts as shell
        dofs = (3 * self.en[:, :, None] + np.arange(3)).reshape(ne, 24); self.dofs = dofs
        self.surf = np.bincount(self.en.ravel(), minlength=nn) < 8
        self.ec = self.lo + h * (np.stack([ei, ej, ek], 1) + 0.5)
        log(f"  {ne} elements, {nn} nodes, shell {self.shell.sum() / solid.sum():.0%}, mass {self.mass:.1f} g, {len(keys)} classes, {time.time() - t0:.0f}s")

    @property
    def K(self):
        """Assembled stiffness matrix: built on first use (the pyamg path and buckling need it, the Rust core does not)."""
        if self._K is None:
            rows = np.repeat(self.dofs, 24, 1).ravel(); cols = np.tile(self.dofs, (1, 24)).ravel(); nd = 3 * self.nn
            self._K = sp.csr_matrix((self.Kc[self.ecls].ravel(), (rows, cols)), shape=(nd, nd))
        return self._K

    def find_pairs(self, clearance=0.0, reach=0.0):
        """Contact pairs: surface nodes that face each other along a grid axis, on different parts or across a gap in
        one part. Parts that touch on the grid are paired at `clearance` (their real fit, which the grid cannot see);
        faces up to `reach` mm apart are paired at their grid distance. Each pair is (lower dof, upper dof, gap): the
        lower one may not pass the upper one. Frictionless, small sliding."""
        n = self.n; nb = self.nbody; out = []; look = {int(v): i for i, v in enumerate(self.used)}; NG = self.NG
        for d in range(3):
            below = []; above = []
            for b in range(1, nb + 1):
                m = np.moveaxis(self.labels == b, d, 0); q = np.zeros((m.shape[0], m.shape[1] + 1, m.shape[2] + 1), bool)
                q[:, :-1, :-1] |= m; q[:, 1:, :-1] |= m; q[:, :-1, 1:] |= m; q[:, 1:, 1:] |= m
                lo_ = np.zeros((m.shape[0] + 1,) + q.shape[1:], bool); hi_ = lo_.copy(); lo_[1:] = q; hi_[:-1] = q; below.append(lo_); above.append(hi_)
            any_b = np.any(below, 0); any_a = np.any(above, 0); idx = np.moveaxis(np.arange(NG).reshape(n + 1), d, 0)
            def add(pa, ba, pb, bb, gap):
                for ga, gb in zip(idx[pa], idx[pb]): out.append((3 * look[ba * NG + int(ga)] + d, 3 * look[bb * NG + int(gb)] + d, gap))
            for a in range(nb):
                top = below[a] & ~above[a]
                for b in range(nb):
                    if b != a: m = top & above[b] & ~below[b]; w = np.nonzero(m); add(w, a, w, b, clearance)
                free = top & ~any_a; steps = int(reach / self.h + 1e-9)
                for t in range(1, steps + 1):
                    if not free[:-t].any(): break
                    for b in range(nb):
                        hit = free[:-t] & above[b][t:] & ~any_b[t:]; w = np.nonzero(hit)
                        if len(w[0]): add(w, a, (w[0] + t, w[1], w[2]), b, t * self.h)
                    free[:-t] &= ~(any_b[t:] | any_a[t:])
        self.pairs = out; return out

    def _solve_core(self, exe, fixed, F, contact, tol, buckle=0, modal=None):
        """Hand the solve to the Rust core: a class per cell (0 is empty), one element matrix per class. Parts
        are laid side by side along x in one grid, so each keeps its own nodes; contact pairs tie them together."""
        core_check(exe); extras = (None, self.ubar, self.spring, modal[0] if modal else None); nm = int(modal[1]) if modal else 0
        start_held = 16 if contact is not None and len(contact[2]) else 0      # nothing else holds the part along the push-only axis: start in contact everywhere
        n0 = self.n; nb = self.nbody; t0 = time.time()
        k2 = int(min(5, max(2, math.ceil(math.log2(max(n0) / 4))))); cc = 2 ** k2; levels = k2 + 1 if nb > 1 else 0      # parts sit a whole coarsest cell apart,
        stride = (-(-int(n0[0]) // cc) + 1) * cc if nb > 1 else 0                                                        # so no multigrid level blends two parts
        n = np.array([(nb - 1) * stride + n0[0], n0[1], n0[2]]); nfull = 3 * int(np.prod(n + 1))
        g = self.used % self.NG; plane = (n0[1] + 1) * (n0[2] + 1); snode = g + self.node_body * stride * plane; dmap = (3 * snode[:, None] + np.arange(3)).ravel()
        cls = np.zeros(n, np.uint8); ei, ej, ek = self.eijk; cls[ei + self.ebody * stride, ej, ek] = self.ecls + 1
        ke, dm = self.Kc, self.Dc; pairs = self.pairs or []
        pr_ = np.zeros(len(pairs), dtype=[("a", "<u8"), ("b", "<u8"), ("g", "<f8")])
        if pairs: pa = np.array(pairs); pr_["a"] = dmap[pa[:, 0].astype(int)]; pr_["b"] = dmap[pa[:, 1].astype(int)]; pr_["g"] = pa[:, 2]
        pen = float(os.environ.get("LAYERWISE_PENALTY", 2.0)) * float(max(K.diagonal().max() for K in self.Kc))
        # the sideways tie of a touching pair is a small share of the softest part's stiffness, not of the penalty: a steel screw would otherwise
        # tie a plastic part sideways 80 times harder than another plastic part does (issue 92)
        kd = self.Kc.reshape(len(self.Kc), -1).max(1); soft = min(float(kd[self.ecls[self.ebody == b]].max()) for b in range(nb)) if nb > 1 else float(kd.max())
        tangent = getattr(self, "tangent", 1e-3); tangent = tangent if tangent >= 1.0 else tangent * soft / float(kd.max())
        fx = np.zeros(nfull, np.uint8); fx[dmap[np.asarray(fixed, int)]] = 1; Ff = np.zeros(nfull); Ff[dmap] = F
        cand = dmap[contact[0]].astype("<u8") if contact is not None else np.zeros(0, "<u8"); csgn = np.broadcast_to(np.asarray(contact[1], float), cand.shape).astype("<f8") if contact is not None else np.zeros(0, "<f8"); sgn = 0.0
        with tempfile.TemporaryDirectory() as d:
            pin, pout = os.path.join(d, "problem.bin"), os.path.join(d, "solution.bin")
            with open(pin, "wb") as f:
                f.write(FORMAT.encode() + np.array([n[0], n[1], n[2], len(ke), len(cand), 1500, 0, sum(1 << i for i, a in enumerate(extras) if a is not None) | start_held, len(pairs), (1 if buckle else 0) | nm << 8, buckle, levels], "<u4").tobytes() + np.array([tol, sgn, self.h, pen, tangent], "<f8").tobytes())
                f.write(cls.tobytes()); f.write(ke.astype("<f8").tobytes()); f.write(dm.astype("<f8").tobytes()); f.write(fx.tobytes()); f.write(Ff.astype("<f8").tobytes()); f.write(cand.tobytes()); f.write(csgn.tobytes()); f.write(pr_.tobytes())
                for a in extras:
                    if a is not None: v = np.zeros(nfull); v[dmap] = a; f.write(v.tobytes())
            run = subprocess.run([exe, pin, pout], capture_output=True, text=True)
            if run.returncode != 0: raise RuntimeError("layerwise-core failed: " + run.stderr[-500:])
            raw = np.fromfile(pout, np.uint8)
        info = json.loads(run.stdout); u = raw[:8 * nfull].view("<f8")[dmap].copy(); R = raw[8 * nfull:16 * nfull].view("<f8")[dmap].copy(); act = raw[16 * nfull:17 * nfull][dmap].astype(bool); o = 17 * nfull
        if buckle: self.mode = raw[o:o + 8 * nfull].view("<f8")[dmap].copy(); o += 8 * nfull; self.buckling_factors = [f for f in info["buckling"]]; self._bk = u
        self.closed = raw[o:o + len(pairs)].astype(bool); o += len(pairs)
        self.C = np.zeros(len(u))                                             # contact force on each dof, from the closed pairs (the second node of a pair gets the opposite)
        if pairs:
            pf = raw[o:o + 24 * len(pairs)].view("<f8").reshape(-1, 3); o += 24 * len(pairs); na = 3 * (pa[:, 0].astype(int) // 3); nb_ = 3 * (pa[:, 1].astype(int) // 3)
            for d in range(3): np.add.at(self.C, na + d, pf[:, d]); np.subtract.at(self.C, nb_ + d, pf[:, d])
            self.pair_normal = np.abs(pf[np.arange(len(pf)), pa[:, 0].astype(int) % 3])
        if nm: self.hz = info["modal_hz"]; self.shapes = raw[o:o + 8 * nfull * nm].view("<f8").reshape(nm, nfull)[:, dmap].copy()
        for q in info["passes"]: self.log(f"    core pass {q['pass']}: {q['held']} held, release {q['release']}, add {q['add']}, cg {q['cg']} its, {q['setup_s'] + q['solve_s']:.1f}s")
        self.core_info = info; held = act.copy(); held[np.asarray(fixed, int)] = True
        self.u, self.act, self.R, self.held = u, act, R - self.C, held; self.Ku = R; self.log(f"    core: {info['cg_total']} cg its on {info['threads']} threads, {time.time() - t0:.1f}s")
        return u

    def _rigid_modes(self):
        """The six rigid-body motions, as the near-nullspace for the multigrid preconditioner (about 15x fewer CG steps)."""
        if getattr(self, "_rbm", None) is None:
            x, y, z = self.X.T; B = np.zeros((3 * self.nn, 6))
            for d in range(3): B[d::3, d] = 1
            B[0::3, 3] = -y; B[1::3, 3] = x; B[1::3, 4] = -z; B[2::3, 4] = y; B[0::3, 5] = z; B[2::3, 5] = -x; self._rbm = B
        return self._rbm

    def solve(self, fixed, F, contact=None, tol=1e-7, buckle=0, ubar=None, spring=None, modal=None):
        """fixed: dof ids held still. contact: (candidate dof ids, sign, start ids): the support can only push the part
        in direction sign (one number, or one per candidate dof for several planes) (active set: release where the support would pull, add where the part penetrates).
        ubar: per dof, where each fixed dof is held (default 0). spring: per dof, a stiffness to ground in N/mm.
        modal: (mass per dof in tonnes, how many): also the natural frequencies, see `modal`. Afterwards R = K u - F
        is the force every support and spring puts on the part."""
        exe = core_path(); self._last = (fixed, F, contact, tol); self.ubar, self.spring, self.shapes = ubar, spring, None
        if exe: return self._solve_core(exe, fixed, F, contact, tol, buckle, modal)
        if self.pairs: raise RuntimeError("contact between parts needs the Rust core: cd core && cargo build --release")
        import pyamg
        nd = 3 * self.nn; act = np.zeros(nd, bool); t0 = time.time(); u = np.zeros(nd); K = self._Ks(); F0 = F; ub = np.zeros(nd)
        if ubar is not None: ub[fixed] = ubar[fixed]; F = F - self.K @ ub                     # solve for the rest, then put ub back
        if contact is not None: cd, sg, start = contact; act[start] = True; sgn = np.zeros(nd); sgn[cd] = sg          # per dof: several planes, each pushing its own way
        seen = set(); self.unsettled = False
        for it in range(40):
            held = act.copy(); held[fixed] = True; free = np.nonzero(~held)[0]
            Kff = K[free][:, free].tocsr(); ml = pyamg.smoothed_aggregation_solver(Kff, B=self._rigid_modes()[free], max_coarse=500, coarse_solver="splu")
            res = []; uf = ml.solve(F[free], x0=u[free], tol=tol, accel="cg", maxiter=1500, residuals=res)
            u = np.zeros(nd); u[free] = uf
            if contact is None: break
            R = self.K @ u - F
            release = act & (R * sgn < 0); add = np.zeros(nd, bool); add[cd] = (u[cd] * sgn[cd] < -1e-7); add &= ~act
            self.log(f"    contact it {it}: {act.sum()} held, release {release.sum()}, add {add.sum()}, cg {len(res)} its, {time.time() - t0:.0f}s")
            if release.sum() + add.sum() <= max(1, 0.02 * act.sum()): break
            act = (act & ~release) | add; key = act[cd].tobytes()
            if key in seen or it == 39: self.unsettled = True; break                 # the same bearing set again: going round in circles
            seen.add(key)
        u = u + ub; self.u = u; self.act = act; self.R = self.K @ u - F0; self.held = held
        if modal: self.modal(*modal)
        return u

    def _Ks(self): return self.K if self.spring is None else self.K + sp.diags(self.spring)

    def dof_mass(self, added=()):
        """Lumped mass per dof in tonnes (the unit that goes with N and mm): each cell's plastic shared between its eight
        nodes, plus `added`, (kg, node mask) pairs, each shared between its nodes."""
        q = self.parts; cm = np.array([p["mat"]["rho"] or math.nan for p in q])[self.ebody] * self.h ** 3 * self.fill[self.eijk]
        m = np.bincount(self.en.ravel(), np.repeat(cm * self.mass / sum(self.part_mass) / 8, 8), self.nn) * 1e-6
        for kg, mask in added: m[mask] += kg * 1e-3 / mask.sum()
        return np.repeat(m, 3)

    def modal(self, mass, k=3):
        """The k lowest natural frequencies (Hz) and their shapes (k x dofs), with the supports, springs and contact
        patch of the last solve held: K x = (2 pi f)^2 M x, M the lumped mass per dof from `dof_mass`."""
        exe = core_path()
        if exe:
            if self.shapes is None or len(self.hz) != k: self._solve_core(exe, *self._last, modal=(mass, k))
            return self.hz, self.shapes
        free = np.nonzero(~self.held)[0]; Kf = self._Ks()[free][:, free].tocsc(); lu = sla.splu(Kf)
        w, v = sla.eigsh(sp.diags(mass[free]).tocsc(), k=k, M=Kf, Minv=sla.LinearOperator(Kf.shape, matvec=lu.solve), which="LA"); o = np.argsort(-w)
        self.hz = [float(1 / math.sqrt(x) / (2 * math.pi)) for x in w[o]]; self.shapes = np.zeros((k, 3 * self.nn)); self.shapes[:, free] = v[:, o].T
        return self.hz, self.shapes

    def indices(self, u, mats=None):
        """Stress at each element's centre, turned into the element's own print axes, and the two strength indices.
        mats: one material per part to take the strengths from (default: the parts' own).
        Between layers: sqrt((tension across the layers / Zt)^2 + (shear on the layer plane / S)^2).
        In the layer, no bead direction: the larger of principal tension / Xt and shear / Sp. The shear is sqrt(-s1 s2), that on
        the plane with no direct stress across it, as in a shear pin: there is none without tension one way and compression the
        other, so plain compression stays unchecked, as it is between layers (issue 125). With a bead: the larger of tension along
        the bead / Xt and sqrt((tension across the bead / Yt)^2 + (shear between beads / Sy)^2).
        An isotropic part: largest principal tension / its strength, reported as fi_in; 0 if it gave no strength."""
        B = B_at((0, 0, 0), self.h); eps = u[self.dofs] @ B.T; sig = np.einsum("eij,ej->ei", self.Dc[self.ecls], eps)
        sw = np.divide(sig, self.scale[:, None], out=sig.copy(), where=self.isshell[:, None] & (self.scale[:, None] > 0))      # a part-wall cell: its wall plastic takes the cell's strain at full stiffness
        T = sw[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3); R = np.stack([c["R"] for c in self.classes])[self.ecls]
        L = np.einsum("eji,ejk,ekl->eil", R, T, R); sa, sb, sab, sn = L[:, 0, 0], L[:, 1, 1], L[:, 0, 1], L[:, 2, 2]; tau = np.hypot(L[:, 0, 2], L[:, 1, 2])
        s1 = (sa + sb) / 2 + np.hypot((sa - sb) / 2, sab); s2 = (sa + sb) / 2 - np.hypot((sa - sb) / 2, sab)
        ms = mats or [q["mat"] for q in self.parts]; get = lambda k, alt=None: np.array([m.get(k, m[alt]) if alt else m[k] for m in ms])[self.ebody]
        shear = np.array([m.get("Sp") or m["Xt"] * _materials.VON_MISES for m in ms])[self.ebody]
        fi_in = np.where(self.aligned, np.maximum(np.maximum(sa, 0) / get("Xt"), np.hypot(np.maximum(sb, 0) / get("Yt", "Zt"), sab / get("Sy", "S"))), np.maximum(np.maximum(s1, 0) / get("Xt"), np.sqrt(np.maximum(s1, 0) * np.maximum(-s2, 0)) / shear))
        fi_il = np.hypot(np.maximum(sn, 0) / get("Zt"), tau / get("S")); iso = np.array([bool(m.get("isotropic")) for m in ms])[self.ebody]
        if iso.any(): fi_in[iso] = np.maximum(np.linalg.eigvalsh(T[iso])[:, -1], 0) / get("Xt")[iso]; fi_il[iso] = 0
        return dict(sig=sig, fi_in=np.where(self.isshell, fi_in, 0), fi_il=np.where(self.isshell, fi_il, 0), s1=s1, s2=s2, sn=sn, tau=tau)

    def buckling(self, u=None, k=4, sigma=None):
        """Linear (eigenvalue) buckling about the solved state: smallest factor f > 0 with (K + f Kg) x = 0, where Kg
        is the geometric stiffness from the stresses of the last solve, taken at each element's eight integration
        points. Supports as in that solve (contact patch and springs held). Buckling load = f x applied load. The lowest mode is
        found directly (largest eigenvalue of -Kg x = (1/f) K x), so no starting guess is needed; `sigma` is ignored.
        Hex8 elements are too stiff in bending when a member is only a few elements thick, so the factor is an upper
        bound: see the Euler column check in tests and validation/."""
        exe = core_path()
        if exe and u is None and os.environ.get("LAYERWISE_BUCKLING", "core") == "core":       # LOBPCG in the Rust core: no factorisation, so no memory wall
            if getattr(self, "_bk", None) is not self.u: self._solve_core(exe, *self._last, buckle=max(k, 1)); self._bk = self.u
            f = self.buckling_factors[0]; return (float("inf") if f is None else f), self.mode
        u = self.u if u is None else u; h = self.h; ne = len(self.en); g = 1 / math.sqrt(3); ue = u[self.dofs]; kg = np.zeros((ne, 8, 8))
        for a in (-g, g):
            for b in (-g, g):
                for c in (-g, g):
                    sig = np.einsum("eij,ej->ei", self.Dc[self.ecls], ue @ B_at((a, b, c), h).T); dN = np.zeros((8, 3))
                    for i in range(8):
                        for d in range(3):
                            o = [1 + XI[i, m] * (a, b, c)[m] for m in range(3)]; o[d] = XI[i, d]; dN[i, d] = o[0] * o[1] * o[2] / 8
                    dN *= 2 / h; S = np.zeros((ne, 3, 3)); S[:, 0, 0], S[:, 1, 1], S[:, 2, 2] = sig[:, 0], sig[:, 1], sig[:, 2]
                    S[:, 0, 1] = S[:, 1, 0] = sig[:, 3]; S[:, 1, 2] = S[:, 2, 1] = sig[:, 4]; S[:, 0, 2] = S[:, 2, 0] = sig[:, 5]
                    kg += np.einsum("eij,ai,bj->eab", S, dN, dN) * (h / 2) ** 3     # ne x 8 x 8, same for each displacement component
        rows = np.concatenate([(3 * self.en[:, :, None] + d + 0 * self.en[:, None, :]).ravel() for d in range(3)])
        cols = np.concatenate([(3 * self.en[:, None, :] + d + 0 * self.en[:, :, None]).ravel() for d in range(3)])
        Kg = sp.csr_matrix((np.tile(kg.ravel(), 3), (rows, cols)), shape=self.K.shape)
        free = np.nonzero(~self.held)[0]; Kf = self._Ks()[free][:, free].tocsc(); Kgf = Kg[free][:, free].tocsc(); lu = sla.splu(Kf)
        w, v = sla.eigsh(-Kgf, k=k, M=Kf, Minv=sla.LinearOperator(Kf.shape, matvec=lu.solve), which="LA")
        top = int(np.argmax(w)); f = 1.0 / float(w[top]) if w[top] > 1e-12 else float("inf")
        mode = np.zeros(3 * self.nn)
        if np.isfinite(f): mode[free] = v[:, top]
        return f, mode
