"""Run a load case described in JSON on a mesh, as printed. See SKILL.md for the schema.

A case names the mesh, how it sits on the printer (build_axis, in mesh coordinates), the slicer settings, the supports
(fixed regions, at most one push-only plane such as a wall) and the loads. Regions are picked with selectors in mesh
coordinates: plane, box, cylinder, or all-of a list. The result is a prediction, not a rating."""
import json, os, time, numpy as np
from scipy.spatial import cKDTree
from . import fea, materials
from .voxelise import voxelise, load

AX = {"x": 0, "y": 1, "z": 2}

def select(M, sel):
    X = M.X; h = M.h; m = np.ones(M.nn, bool)
    if "all" in sel:
        for s in sel["all"]: m &= select(M, s)
        return m
    if "plane" in sel:
        p = sel["plane"]; a = AX[p["axis"]]; at = p.get("at", "max"); v = X[:, a].max() if at == "max" else X[:, a].min() if at == "min" else float(at)
        m &= np.abs(X[:, a] - v) <= p.get("tol", 0.51 * h)
    if "box" in sel:
        lo, hi = np.array(sel["box"]["min"], float), np.array(sel["box"]["max"], float); m &= np.all((X >= lo - 1e-9) & (X <= hi + 1e-9), 1)
    if "cylinder" in sel:
        c = sel["cylinder"]; a = AX[c["axis"]]; o = [i for i in range(3) if i != a]; ctr = np.array(c["center"], float)
        m &= np.hypot(X[:, o[0]] - ctr[o[0]], X[:, o[1]] - ctr[o[1]]) <= c["radius"]
        if "from" in c: m &= X[:, a] >= c["from"] - 1e-9
        if "to" in c: m &= X[:, a] <= c["to"] + 1e-9
    if sel.get("surface"): m &= M.surf
    return m

def first_failure(r, ok, mat, P, pct=99.8):
    fin = np.maximum(r["s1"], 0)[ok] / mat["Xt"]; fil = np.hypot(np.maximum(r["sn"], 0)[ok] / mat["Zt"], r["tau"][ok] / mat["S"])
    a = np.percentile(fin[fin > 0], pct) if (fin > 0).any() else 0.0; b = np.percentile(fil[fil > 0], pct) if (fil > 0).any() else 0.0
    worst = max(float(fin.max()), float(fil.max()), 1e-12)
    return dict(first_failure_N=round(P / max(a, b, 1e-12), 1), governs="between layers" if b >= a else "in-layer", worst_element_N=round(P / worst, 1))

def run(case, base=".", log=print):
    t0 = time.time(); h = float(case.get("h", 1.0)); mesh, info = load(os.path.join(base, case["mesh"]), case.get("object", 0), case.get("recentre", False))
    solid, lo = voxelise(mesh, h); ne = int(solid.sum()); info["volume_cm3"] = round(float(mesh.volume) / 1000, 2); info["grid_volume_cm3"] = round(ne * h ** 3 / 1000, 2)
    log(f"{ne} elements at h = {h} mm; expect roughly {max(5, round(ne / 850 / 5) * 5)} s per orientation" + ("; consider a larger h" if ne > 150000 else ""))
    family = case.get("material", "PETG"); mat = materials.material(family) if isinstance(family, str) else family
    cp = case.get("print", {})
    if cp == "from_3mf": cp = {k: v for k, v in info.get("print", {}).items() if not k.startswith("_")}; log(f"print settings read from the 3MF: {cp}")
    pr = dict(fea.PRINT); pr.update(cp); pr.setdefault("infill_E", 0.08)
    if "infill_E" not in cp: pr["infill_E"] = round(min(1.0, 0.5 * pr["infill"] + 1.6 * pr["infill"] ** 2), 3) if pr["infill"] < 0.99 else 1.0
    builds = ["x", "y", "z"] if case.get("build_axis") == "all" else [case.get("build_axis", "z")]; out = []
    builds = ["z" if b == "as_sliced" else b for b in builds]
    for b in builds:
        M = fea.Model(solid, lo, h, AX[b], mat=mat, pr=pr, sym_y=False, log=log); nd = 3 * M.nn
        fixed = []; contact = None; marks = np.zeros(M.nn, bool); groups = []
        for s in case["supports"]:
            m = select(M, s["where"]); marks |= m
            if not m.any(): raise ValueError(f"support selects no nodes: {s}")
            if s["type"] == "fixed": fixed += [3 * np.nonzero(m)[0] + AX[d] for d in s.get("dofs", "xyz")]; groups.append((s.get("name", f"fixed {len(groups) + 1}"), [3 * np.nonzero(m)[0] + AX[d] for d in s.get("dofs", "xyz")], s.get("dofs", "xyz")))
            elif s["type"] == "push_only":
                p = s["where"]["plane"]; a = AX[p["axis"]]; sgn = {"-": -1.0, "+": 1.0}[s["pushes"][0]] if "pushes" in s else (-1.0 if p.get("at", "max") == "max" else 1.0)
                cd = 3 * np.nonzero(m)[0] + a; contact = (cd, sgn, cd[:0]); groups.append((s.get("name", "push_only"), [cd], p["axis"]))
        F = np.zeros(nd); total = np.zeros(3); lm = np.zeros(M.nn, bool)
        for L in case["loads"]:
            m = select(M, L["where"]); lm |= m
            if not m.any(): raise ValueError(f"load selects no nodes: {L}")
            f = np.array(L["force"], float); total += f
            for d in range(3): F[3 * np.nonzero(m)[0] + d] += f[d] / m.sum()
        P = float(np.linalg.norm(total)); u = M.solve(np.concatenate(fixed) if fixed else np.array([], int), F, contact=contact); r = M.indices(u)
        ex = float(case.get("exclude_radius", 2.5)); near = cKDTree(M.X[marks | lm]).query(M.ec, distance_upper_bound=ex)[0] < np.inf
        ok = (M.scale == 1.0) & ~near; dirn = total / max(P, 1e-12)
        res = dict(build_axis=b, grid_mm=h, elements=int(len(M.en)), mass_g=round(float(M.mass), 2), applied_load_N=round(P, 2),
                   deflection_mm_at_applied_load=round(float(np.abs(u.reshape(-1, 3)[lm] @ dirn).mean()), 4), material=mat.get("family", "custom"), strength={})
        res["reactions_N"] = {}                                              # force each support puts on the part, at the applied load
        seen = np.zeros(nd, bool)
        for name, dl, axes in groups:                                        # a dof held by two supports counts for the first
            v = [0.0, 0.0, 0.0]
            for d, ax in zip(dl, axes): d = d[~seen[d]]; v[AX[ax]] = round(float(M.R[d].sum()), 1); seen[d] = True
            res["reactions_N"][name] = v
        res["reactions_N"]["balance_check"] = [round(float(M.R[k::3][M.held[k::3]].sum() + total[k]), 2) for k in range(3)]
        for level in ("p25", "median", "p75", "tds"):
            try: ml = materials.material(mat["family"], level=level) if "family" in mat else mat
            except Exception: ml = mat
            res["strength"][level] = first_failure(r, ok, ml, P)
        if all(v["governs"] == "in-layer" for v in res["strength"].values()): res["strength"]["note"] = "in-layer strength governs, so the spread in layer adhesion does not move the answer"
        fmax = np.maximum(np.maximum(r["s1"], 0) / mat["Xt"], np.hypot(np.maximum(r["sn"], 0) / mat["Zt"], r["tau"] / mat["S"]))[ok]
        res["elements_past_failure_at_quoted_load"] = int((fmax * res["strength"]["median"]["first_failure_N"] / P > 1.0).sum()); res["elements_checked"] = int(ok.sum())
        med = res["strength"]["median"]; res["sustained_load_N"] = round(med["first_failure_N"] * mat.get("sustained_factor", 1 / 3), 1)
        res["strength_to_weight_N_per_g"] = round(med["first_failure_N"] / max(res["mass_g"], 1e-9), 1)
        if case.get("buckling"):
            try: f, _ = M.buckling(sigma=float(case.get("buckling_guess", 5.0))); res["buckling_N"] = round(f * P, 1)
            except MemoryError: res["buckling_N"] = "not run: out of memory, use a coarser h"
        res["seconds"] = round(time.time() - t0, 1); res["mesh"] = {k: v for k, v in info.items() if k != "print"}; res["print"] = {k: v for k, v in pr.items()}
        res["_fields"] = dict(ec=M.ec, fi_in=r["fi_in"], fi_il=r["fi_il"], ok=ok, marks=M.X[marks], loads=M.X[lm]); out.append(res)
    return out
