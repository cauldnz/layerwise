"""Layer-aware voxel FEA for FDM-printed parts.

1. As-printed structure for a build axis, without a slicer: each layer gets its perimeter walls (in-layer distance to
   the outline <= wall count x line width) and top/bottom skins (air within N layers above or below). The rest is
   sparse infill: reduced stiffness, no strength credit. Mass falls out of this.
2. Transversely isotropic stiffness about the build axis.
3. Two strength checks per shell element: in-layer (largest in-layer principal tension / Xt) and between layers
   (sqrt((tension across the layers / Zt)^2 + (shear on the layer plane / S)^2)).
4. Linear eigenvalue buckling about a solved load case.
Hex8 elements on a regular grid, multigrid-preconditioned CG, push-only supports by active set. The solve runs in the
Rust core (core/, all cores) when it has been built, and in pyamg otherwise: same answers, see validation/.
The material is a dict from materials.material(family, level), with a source for every number.
"""
import json, math, os, subprocess, tempfile, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.ndimage as ndi

OFF = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
XI = 2.0 * OFF - 1

from . import materials as _materials

REQUIRED = ("Ep", "Ez", "nu", "Gz_factor", "Xt", "Zt", "S", "rho")


def resolve_material(mat=None):
    """None -> PETG median; a family name -> its median; a dict is checked and passed through."""
    if mat is None: mat = "PETG"
    if isinstance(mat, str): mat = _materials.material(mat)
    missing = [k for k in REQUIRED if k not in mat]
    if missing: raise ValueError(f"material dict lacks {missing}; build it with materials.material()")
    return mat


def core_path():
    """The Rust solver binary, if built: $LAYERWISE_CORE, or core/target/release next to the package."""
    p = os.environ.get("LAYERWISE_CORE") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "core", "target", "release", "layerwise-core")
    return p if p != "off" and os.path.exists(p) else None


PRINT = dict(line=0.45, walls=5, top=6, bottom=4, layer=0.2, infill=0.15, infill_E=0.08)


def D_matrix(m, b):
    """6x6 stiffness (xx,yy,zz,xy,yz,zx), transversely isotropic about global axis b."""
    Ep, Ez, nu = m["Ep"], m["Ez"], m["nu"]; nuzp = nu * Ez / Ep
    Gp = Ep / (2 * (1 + nu)); Gz = m["Gz_factor"] * Ez / (2 * (1 + nu))
    S = np.zeros((6, 6)); E = [Ep, Ep, Ep]; E[b] = Ez
    for i in range(3):
        S[i, i] = 1 / E[i]
        for j in range(3):
            if i != j: S[i, j] = -(nuzp / Ez if b in (i, j) else nu / Ep)
    for s, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))): S[3 + s, 3 + s] = 1 / (Gz if b in (i, j) else Gp)
    return np.linalg.inv(S)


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
    def __init__(self, solid, lo, h, build, mat=None, pr=PRINT, sym_y=True, solid_print=False, log=print, shell=None, mass=None):
        t0 = time.time(); mat = resolve_material(mat); self.h, self.lo, self.b, self.mat, self.log = h, np.asarray(lo, float), build, mat, log
        labels = np.asarray(solid).astype(np.int32); solid = labels > 0; self.labels = labels; self.nbody = int(labels.max()) if labels.size else 1   # bool, or 1..n per part
        self.solid = solid; n = np.array(solid.shape); self.n = n; self.sym_y = sym_y; self.pairs = None
        if shell is not None: self.shell = shell & solid                    # from the slicer's G-code
        elif solid_print: self.shell = solid.copy()
        else:
            self.shell = np.zeros_like(solid)
            for b in range(1, self.nbody + 1): self.shell |= as_printed(labels == b, h, build, pr, 1 if sym_y else None)
        mult = 2 if sym_y else 1
        self.mass = mult * (float("nan") if mat["rho"] is None else mat["rho"]) * h ** 3 * (self.shell.sum() + pr["infill"] * (solid & ~self.shell).sum())
        if mass is not None: self.mass = mass
        ei, ej, ek = np.nonzero(solid); self.eijk = (ei, ej, ek); ne = len(ei)
        gid = lambda i, j, k: (i * (n[1] + 1) + j) * (n[2] + 1) + k; NG = int(np.prod(n + 1)); self.NG = NG; self.ebody = labels[ei, ej, ek] - 1
        en = np.stack([gid(ei + o[0], ej + o[1], ek + o[2]) for o in OFF], 1) + self.ebody[:, None] * NG       # each part keeps its own copy of a shared grid point
        used, inv = np.unique(en, return_inverse=True); self.en = inv.reshape(ne, 8); nn = len(used); self.nn = nn; self.node_body = used // NG; self.used = used; used = used % NG
        ii = used // ((n[1] + 1) * (n[2] + 1)); jj = (used // (n[2] + 1)) % (n[1] + 1); kk = used % (n[2] + 1)
        self.X = self.lo + h * np.stack([ii, jj, kk], 1)
        self.D = D_matrix(mat, build); self.K0 = Ke(self.D, h); self._K = None
        self.scale = np.where(self.shell[ei, ej, ek], 1.0, pr["infill_E"])
        dofs = (3 * self.en[:, :, None] + np.arange(3)).reshape(ne, 24); self.dofs = dofs
        self.surf = np.bincount(self.en.ravel(), minlength=nn) < 8
        self.ec = self.lo + h * (np.stack([ei, ej, ek], 1) + 0.5)
        log(f"  {ne} elements, {nn} nodes, shell {self.shell.sum() / solid.sum():.0%}, mass {self.mass:.1f} g, {time.time() - t0:.0f}s")

    @property
    def K(self):
        """Assembled stiffness matrix: built on first use (the pyamg path and buckling need it, the Rust core does not)."""
        if self._K is None:
            rows = np.repeat(self.dofs, 24, 1).ravel(); cols = np.tile(self.dofs, (1, 24)).ravel(); nd = 3 * self.nn
            self._K = sp.csr_matrix(((self.scale[:, None] * self.K0.ravel()[None]).ravel(), (rows, cols)), shape=(nd, nd))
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

    def _solve_core(self, exe, fixed, F, contact, tol, buckle=0):
        """Hand the solve to the Rust core: a class per cell (1 shell, 2 infill), one element matrix per class. Parts
        are laid side by side along x in one grid, so each keeps its own nodes; contact pairs tie them together."""
        n0 = self.n; nb = self.nbody; t0 = time.time()
        k2 = int(min(5, max(2, math.ceil(math.log2(max(n0) / 4))))); cc = 2 ** k2; levels = k2 + 1 if nb > 1 else 0      # parts sit a whole coarsest cell apart,
        stride = (-(-int(n0[0]) // cc) + 1) * cc if nb > 1 else 0                                                        # so no multigrid level blends two parts
        n = np.array([(nb - 1) * stride + n0[0], n0[1], n0[2]]); nfull = 3 * int(np.prod(n + 1))
        g = self.used % self.NG; plane = (n0[1] + 1) * (n0[2] + 1); snode = g + self.node_body * stride * plane; dmap = (3 * snode[:, None] + np.arange(3)).ravel()
        cls = np.zeros(n, np.uint8)
        for b in range(nb): part = self.labels == b + 1; c = part.astype(np.uint8); c[part & ~self.shell] = 2; cls[b * stride: b * stride + n0[0]] = c
        soft = self.scale[self.scale != 1.0]; sf = soft[0] if len(soft) else 1.0
        ke = np.stack([self.K0, sf * self.K0]); dm = np.stack([self.D, sf * self.D]); pairs = self.pairs or []
        pr_ = np.zeros(len(pairs), dtype=[("a", "<u8"), ("b", "<u8"), ("g", "<f8")])
        if pairs: pa = np.array(pairs); pr_["a"] = dmap[pa[:, 0].astype(int)]; pr_["b"] = dmap[pa[:, 1].astype(int)]; pr_["g"] = pa[:, 2]
        pen = float(os.environ.get("LAYERWISE_PENALTY", 2.0)) * float(self.K0.diagonal().max())
        fx = np.zeros(nfull, np.uint8); fx[dmap[np.asarray(fixed, int)]] = 1; Ff = np.zeros(nfull); Ff[dmap] = F
        cand = dmap[contact[0]].astype("<u8") if contact is not None else np.zeros(0, "<u8"); sgn = float(contact[1]) if contact is not None else 0.0
        with tempfile.TemporaryDirectory() as d:
            pin, pout = os.path.join(d, "problem.bin"), os.path.join(d, "solution.bin")
            with open(pin, "wb") as f:
                f.write(b"LWS2" + np.array([n[0], n[1], n[2], 2, len(cand), 1500, 0, 0, len(pairs), 1 if buckle else 0, buckle, levels], "<u4").tobytes() + np.array([tol, sgn, self.h, pen, getattr(self, "tangent", 1e-3)], "<f8").tobytes())
                f.write(cls.tobytes()); f.write(ke.astype("<f8").tobytes()); f.write(dm.astype("<f8").tobytes()); f.write(fx.tobytes()); f.write(Ff.astype("<f8").tobytes()); f.write(cand.tobytes()); f.write(pr_.tobytes())
            run = subprocess.run([exe, pin, pout], capture_output=True, text=True)
            if run.returncode != 0: raise RuntimeError("layerwise-core failed: " + run.stderr[-500:])
            raw = np.fromfile(pout, np.uint8)
        info = json.loads(run.stdout); u = raw[:8 * nfull].view("<f8")[dmap].copy(); R = raw[8 * nfull:16 * nfull].view("<f8")[dmap].copy(); act = raw[16 * nfull:17 * nfull][dmap].astype(bool); o = 17 * nfull
        if buckle: self.mode = raw[o:o + 8 * nfull].view("<f8")[dmap].copy(); o += 8 * nfull; self.buckling_factors = [f for f in info["buckling"]]; self._bk = u
        self.closed = raw[o:o + len(pairs)].astype(bool)
        for q in info["passes"]: self.log(f"    core pass {q['pass']}: {q['held']} held, release {q['release']}, add {q['add']}, cg {q['cg']} its, {q['setup_s'] + q['solve_s']:.1f}s")
        self.core_info = info; held = act.copy(); held[np.asarray(fixed, int)] = True
        self.u, self.act, self.R, self.held = u, act, R, held; self.log(f"    core: {info['cg_total']} cg its on {info['threads']} threads, {time.time() - t0:.1f}s")
        return u

    def _rigid_modes(self):
        """The six rigid-body motions, as the near-nullspace for the multigrid preconditioner (about 15x fewer CG steps)."""
        if getattr(self, "_rbm", None) is None:
            x, y, z = self.X.T; B = np.zeros((3 * self.nn, 6))
            for d in range(3): B[d::3, d] = 1
            B[0::3, 3] = -y; B[1::3, 3] = x; B[1::3, 4] = -z; B[2::3, 4] = y; B[0::3, 5] = z; B[2::3, 5] = -x; self._rbm = B
        return self._rbm

    def solve(self, fixed, F, contact=None, tol=1e-7, buckle=0):
        """fixed: dof ids held at 0. contact: (candidate dof ids, sign, start ids): the support can only push the part
        in direction sign (active set: release where the support would pull, add where the part penetrates)."""
        exe = core_path(); self._last = (fixed, F, contact, tol)
        if exe: return self._solve_core(exe, fixed, F, contact, tol, buckle)
        if self.pairs: raise RuntimeError("contact between parts needs the Rust core: cd core && cargo build --release")
        import pyamg
        nd = 3 * self.nn; act = np.zeros(nd, bool); t0 = time.time(); u = np.zeros(nd)
        if contact is not None: cd, sgn, start = contact; act[start] = True
        for it in range(40):
            held = act.copy(); held[fixed] = True; free = np.nonzero(~held)[0]
            Kff = self.K[free][:, free].tocsr(); ml = pyamg.smoothed_aggregation_solver(Kff, B=self._rigid_modes()[free], max_coarse=500, coarse_solver="splu")
            res = []; uf = ml.solve(F[free], x0=u[free], tol=tol, accel="cg", maxiter=1500, residuals=res)
            u = np.zeros(nd); u[free] = uf
            if contact is None: break
            R = self.K @ u - F
            release = act & (R * sgn < 0); add = np.zeros(nd, bool); add[cd] = (u[cd] * sgn < -1e-7); add &= ~act
            self.log(f"    contact it {it}: {act.sum()} held, release {release.sum()}, add {add.sum()}, cg {len(res)} its, {time.time() - t0:.0f}s")
            if release.sum() + add.sum() <= max(1, 0.02 * act.sum()): break
            act = (act & ~release) | add
        self.u = u; self.act = act; self.R = self.K @ u - F; self.held = held
        return u

    def indices(self, u):
        m = self.mat; B = B_at((0, 0, 0), self.h); eps = u[self.dofs] @ B.T; sig = (eps @ self.D.T) * self.scale[:, None]
        b = self.b; p, q = [a for a in range(3) if a != b]
        sh = {(0, 1): 3, (1, 2): 4, (0, 2): 5}
        sn = sig[:, b]; tau = np.hypot(sig[:, sh[tuple(sorted((b, p)))]], sig[:, sh[tuple(sorted((b, q)))]])
        spp, sqq, spq = sig[:, p], sig[:, q], sig[:, sh[(p, q)]]
        s1 = (spp + sqq) / 2 + np.hypot((spp - sqq) / 2, spq); s2 = (spp + sqq) / 2 - np.hypot((spp - sqq) / 2, spq)
        fi_in = np.maximum(s1, 0) / m["Xt"]; fi_il = np.hypot(np.maximum(sn, 0) / m["Zt"], tau / m["S"])
        isshell = self.scale == 1.0
        return dict(sig=sig, fi_in=np.where(isshell, fi_in, 0), fi_il=np.where(isshell, fi_il, 0), s1=s1, s2=s2, sn=sn, tau=tau)

    def buckling(self, u=None, k=4, sigma=None):
        """Linear (eigenvalue) buckling about the solved state: smallest factor f > 0 with (K + f Kg) x = 0, where Kg
        is the geometric stiffness from the stresses of the last solve, taken at each element's eight integration
        points. Supports as in that solve (contact patch held). Buckling load = f x applied load. The lowest mode is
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
                    sig = ((ue @ B_at((a, b, c), h).T) @ self.D.T) * self.scale[:, None]; dN = np.zeros((8, 3))
                    for i in range(8):
                        for d in range(3):
                            o = [1 + XI[i, m] * (a, b, c)[m] for m in range(3)]; o[d] = XI[i, d]; dN[i, d] = o[0] * o[1] * o[2] / 8
                    dN *= 2 / h; S = np.zeros((ne, 3, 3)); S[:, 0, 0], S[:, 1, 1], S[:, 2, 2] = sig[:, 0], sig[:, 1], sig[:, 2]
                    S[:, 0, 1] = S[:, 1, 0] = sig[:, 3]; S[:, 1, 2] = S[:, 2, 1] = sig[:, 4]; S[:, 0, 2] = S[:, 2, 0] = sig[:, 5]
                    kg += np.einsum("eij,ai,bj->eab", S, dN, dN) * (h / 2) ** 3     # ne x 8 x 8, same for each displacement component
        rows = np.concatenate([(3 * self.en[:, :, None] + d + 0 * self.en[:, None, :]).ravel() for d in range(3)])
        cols = np.concatenate([(3 * self.en[:, None, :] + d + 0 * self.en[:, :, None]).ravel() for d in range(3)])
        Kg = sp.csr_matrix((np.tile(kg.ravel(), 3), (rows, cols)), shape=self.K.shape)
        free = np.nonzero(~self.held)[0]; Kf = self.K[free][:, free].tocsc(); Kgf = Kg[free][:, free].tocsc(); lu = sla.splu(Kf)
        w, v = sla.eigsh(-Kgf, k=k, M=Kf, Minv=sla.LinearOperator(Kf.shape, matvec=lu.solve), which="LA")
        top = int(np.argmax(w)); f = 1.0 / float(w[top]) if w[top] > 1e-12 else float("inf")
        mode = np.zeros(3 * self.nn)
        if np.isfinite(f): mode[free] = v[:, top]
        return f, mode
