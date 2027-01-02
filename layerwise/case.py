"""Run a load case described in JSON on a mesh, as printed. The schema is docs/case-file.md.

A case names the mesh, how it sits on the printer (build_axis, in mesh coordinates), the slicer settings, the supports
(fixed regions, springs, push-only planes such as a wall) and the loads (forces, or regions moved a set distance). Regions are picked with selectors in mesh
coordinates: plane, box, cylinder, or all-of a list. A slicer makes the print for each build axis (slicer.py) unless
"slice": false or none is found. The result is a prediction, not a rating."""
import copy, difflib, json, os, time, numpy as np, scipy.sparse as sp
import scipy.ndimage as ndi
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from . import fea, materials, slicer, library, sensitivity, overhang, sections, modifiers as MOD, gcode as G
from .voxelise import voxelise, load

AX = {"x": 0, "y": 1, "z": 2}

SEL = {"part", "all", "plane", "box", "cylinder", "surface", "facing", "outermost"}
KEYS = {"case": {"mesh", "object", "recentre", "parts", "h", "build_axis", "material", "print", "supports", "loads", "load_case", "buckling", "contact", "modal", "slice", "gcode", "bead",
                 "exclude_radius", "exclude_bearing_only", "block_mm", "bridge_mm", "view", "keep", "modifiers", "service_temp_C", "name", "notes"},
        "print": {"line", "walls", "top", "bottom", "layer", "infill", "infill_E"}, "part": {"name", "mesh", "object", "build_axis", "material", "print", "fixture"},
        "support": {"name", "type", "where", "dofs", "pushes", "k", "exclude"}, "load": {"name", "force", "displacement", "where"}, "contact": {"clearance", "reach", "friction"},
        "modal": {"masses", "modes"}, "modifier": MOD.KEYS, "modifier print": MOD.PRINT, "mass": {"kg", "where"}, "selector": SEL, "plane": {"axis", "at", "tol"}, "box": {"min", "max"}, "cylinder": {"axis", "center", "radius", "from", "to"}}

def check_keys(case):
    """Stop on a key the run would ignore, so a misspelt setting cannot quietly change the question being asked."""
    def chk(d, kind, where):
        if not isinstance(d, dict): return
        for k in d:
            if k not in KEYS[kind]:
                near = difflib.get_close_matches(k, sorted(KEYS[kind]), 1); raise ValueError(f"unknown key {k!r} in {where}" + (f": did you mean {near[0]!r}?" if near else "") + f" Known keys: {sorted(KEYS[kind])}." +
                                                                                              (" To send results to another folder use `layerwise run case.json --out DIR`." if k in ("out", "output") else ""))
    def sel(s, where):
        chk(s, "selector", where)
        for k in ("plane", "box", "cylinder"): chk(s.get(k), k, f"{where}, {k}")
        for q in s.get("all", []): sel(q, where)
    chk(case, "case", "the case"); chk(case.get("print"), "print", "print"); chk(case.get("contact"), "contact", "contact"); chk(case.get("modal"), "modal", "modal")
    for i, q in enumerate(case.get("parts", [])): chk(q, "part", f"part {i + 1}"); chk(q.get("print"), "print", f"part {i + 1}, print")
    for kind in ("support", "load"):
        for i, q in enumerate(case.get(kind + "s", [])): chk(q, kind, f"{kind} {i + 1}"); sel(q.get("where", {}), f"{kind} {i + 1}, where")
    for i, q in enumerate(case.get("keep", [])): sel(q, f"keep {i + 1}")
    for i, q in enumerate((case.get("modal") or {}).get("masses", [])): chk(q, "mass", f"modal mass {i + 1}"); sel(q.get("where", {}), f"modal mass {i + 1}, where")
    for i, q in enumerate(case.get("modifiers", [])):
        chk(q, "modifier", f"modifier {i + 1}"); chk(q.get("print"), "modifier print", f"modifier {i + 1}, print")
        for k in ("box", "cylinder"): chk(q.get(k), k, f"modifier {i + 1}, {k}")

def tidy(case, base="."):
    """Normalise axes and selectors and check case fields before solving."""
    case = copy.deepcopy(case); W = library.word; names = [q.get("name", f"part {i + 1}") for i, q in enumerate(case.get("parts", []))] or ["part"]
    if isinstance(case.get("keep"), dict): case["keep"] = [case["keep"]]
    check_keys(case)
    def three(v, where, takes, free=False):
        if not (isinstance(v, (list, tuple)) and len(v) == 3 and all(isinstance(x, (int, float)) and not isinstance(x, bool) or free and x is None for x in v)): raise ValueError(f"{where}: got {json.dumps(v)}, takes {takes}")
    def sel(s, where):
        if not isinstance(s, dict): raise ValueError(f"{where}: got {json.dumps(s)}, takes a selector such as {{\"plane\": {{\"axis\": \"x\", \"at\": \"max\"}}}}")
        if "part" in s and s["part"] not in names: raise ValueError(f"{where}: no part called {s['part']!r}. The parts are: {', '.join(map(repr, names))}")
        for k in ("facing", "outermost"):
            if k in s: s[k] = W(s[k], "direction", f"{where}, {k}")
        for k in ("plane", "cylinder"):
            if isinstance(s.get(k), dict) and "axis" in s[k]: s[k]["axis"] = W(s[k]["axis"], "axis", f"{where}, {k}, axis")
        for q in s.get("all", []): sel(q, where)
    if "build_axis" in case: case["build_axis"] = W(case["build_axis"], ("x", "y", "z", "all", "as_sliced"), "build_axis")
    if "view" in case: case["view"] = W(case["view"], ("x", "y", "z", "all"), "view")
    if "h" in case and not (isinstance(case["h"], (int, float)) and not isinstance(case["h"], bool) and case["h"] > 0): raise ValueError(f"h: got {json.dumps(case['h'])}, takes a grid size in mm above zero")
    if "service_temp_C" in case and (not isinstance(case["service_temp_C"], (int, float)) or isinstance(case["service_temp_C"], bool)): raise ValueError(f"service_temp_C: got {json.dumps(case['service_temp_C'])}, takes a temperature in degrees C")
    for i, q in enumerate(case.get("parts", [])):
        if "build_axis" in q: q["build_axis"] = W(q["build_axis"], "axis", f"part {i + 1}, build_axis")
    for q in [case] + case.get("parts", []):
        if "mesh" in q and not os.path.isfile(os.path.join(base, q["mesh"])): raise ValueError(f"mesh not found: {os.path.join(base, q['mesh'])} (paths are relative to the case file)")
    for i, q in enumerate(case.get("supports", [])):
        if "pushes" in q: q["pushes"] = W(q["pushes"], "direction", f"support {i + 1}, pushes")
        sel(q.get("where", {}), f"support {i + 1}, where")
    for i, q in enumerate(case.get("loads", [])):
        if "force" in q: three(q["force"], f"load {i + 1}, force", "three numbers [x, y, z] in newtons")
        if "displacement" in q: three(q["displacement"], f"load {i + 1}, displacement", "three values [x, y, z] in mm, null for a direction left free", True)
        sel(q.get("where", {}), f"load {i + 1}, where")
    for i, q in enumerate(case.get("keep", [])): sel(q, f"keep {i + 1}")
    for i, q in enumerate((case.get("modal") or {}).get("masses", [])): sel(q.get("where", {}), f"modal mass {i + 1}, where")
    if isinstance(case.get("modifiers"), dict): case["modifiers"] = [case["modifiers"]]
    for i, q in enumerate(case.get("modifiers", [])):
        w = f"modifier {i + 1}"
        if ("box" in q) == ("cylinder" in q): raise ValueError(f"{w}: takes one shape, a box or a cylinder")
        if "part" in q and q["part"] not in names: raise ValueError(f"{w}: no part called {q['part']!r}. The parts are: {', '.join(map(repr, names))}")
        if "box" in q: three(q["box"].get("min"), f"{w}, box, min", "three numbers in mm"); three(q["box"].get("max"), f"{w}, box, max", "three numbers in mm")
        else:
            c = q["cylinder"]; c["axis"] = W(c.get("axis", "z"), "axis", f"{w}, cylinder, axis"); three(c.get("center"), f"{w}, cylinder, center", "three numbers in mm")
            if not (isinstance(c.get("radius"), (int, float)) and c["radius"] > 0): raise ValueError(f"{w}, cylinder, radius: got {json.dumps(c.get('radius'))}, takes a radius in mm above zero")
        p = q.get("print") or {}
        if not p: raise ValueError(f'{w}: needs a "print" with the settings it changes: walls, infill, top, bottom or pattern')
        for k in ("walls", "top", "bottom"):
            if k in p and not (isinstance(p[k], int) and not isinstance(p[k], bool) and p[k] >= 0): raise ValueError(f"{w}, print, {k}: got {json.dumps(p[k])}, takes a whole number")
        if "infill" in p and not (isinstance(p["infill"], (int, float)) and 0 <= p["infill"] <= 1): raise ValueError(f"{w}, print, infill: got {json.dumps(p['infill'])}, takes a fraction from 0 to 1 (0.15 is 15%)")
        if "pattern" in p and not (isinstance(p["pattern"], str) and p["pattern"]): raise ValueError(f'{w}, print, pattern: got {json.dumps(p["pattern"])}, takes the slicer\'s own name for one, such as "cubic", "gyroid" or "zig-zag"')
    return case

def restrained(M, fixed, spring, contact, F, names):
    """Before solving: every connected piece that carries load needs something that can hold it along the load. Returns
    True when a push-only support is the only thing holding its piece along its axis (it then starts in contact)."""
    nd = 3 * M.nn; hold = np.zeros(nd, bool); push = np.zeros(nd, bool)
    if fixed: hold[np.concatenate(fixed)] = True
    hold |= spring > 0
    if contact is not None: push[contact[0]] = True
    a = np.repeat(M.en[:, 0], 7); b = M.en[:, 1:].ravel(); pa = np.array([(int(q[0]) // 3, int(q[1]) // 3) for q in (M.pairs or [])], int).reshape(-1, 2)
    g = sp.coo_matrix((np.ones(len(a) + len(pa)), (np.concatenate([a, pa[:, 0]]), np.concatenate([b, pa[:, 1]]))), shape=(M.nn, M.nn))
    k, lab = connected_components(g, directed=False); used = np.zeros(M.nn, bool); used[M.en.ravel()] = True; scale = max(float(np.abs(F).sum()), 1e-12); lean = False
    for c in np.unique(lab[used]):
        w = lab == c; net = np.array([F[d::3][w].sum() for d in range(3)]); h3 = np.array([hold[d::3][w].any() for d in range(3)]); p3 = np.array([push[d::3][w].any() for d in range(3)])
        if not (np.abs(net) > 1e-9 * scale).any(): continue
        at = M.X[w].mean(0).round(1).tolist(); part = names[int(M.node_body[np.argmax(w)])] if len(names) > 1 else "the part"
        if not h3.any() and not p3.any():
            raise ValueError(f"the load lands on a piece of {part} that no support holds and that touches nothing held: {int(w.sum())} nodes around {at} mm"
                             + (f" ({k} separate pieces in the grid)" if k > 1 else "") + ". Check the mesh is one body, or move the support or load.")
        for d in range(3):
            if abs(net[d]) > 1e-9 * scale and not h3[d]:
                if p3[d]: lean = True
                else: raise ValueError(f"nothing holds {part} along {'xyz'[d]}, and the load has a component that way. Add a support that holds {'xyz'[d]} (a fixed support whose dofs include it, or a spring).")
    return lean

def facing(M, d):
    """Surface nodes on faces that look along d ("+z", "-x", ...): the cell next door that way is empty or another part."""
    a = AX[d[-1]]; up = d[0] != "-"; lab = np.asarray(M.solid).astype(int); nxt = np.zeros_like(lab); src = [slice(None)] * 3; dst = [slice(None)] * 3
    src[a] = slice(1, None) if up else slice(None, -1); dst[a] = slice(None, -1) if up else slice(1, None); nxt[tuple(dst)] = lab[tuple(src)]
    en = M.en[((lab > 0) & (nxt != lab))[M.eijk]]; xa = M.X[en][:, :, a]; on = xa == (xa.max(1) if up else xa.min(1))[:, None]
    m = np.zeros(M.nn, bool); m[en[on]] = True; return m

def outermost(M, m, d):
    """Of the nodes in m, the one furthest along d in each line of nodes running that way: the top surface, not what lies under it."""
    a = AX[d[-1]]; o = [i for i in range(3) if i != a]; idx = np.nonzero(m)[0]
    if not len(idx): return m
    key = np.round(M.X[idx][:, o] / M.h).astype(np.int64); _, inv = np.unique(key, axis=0, return_inverse=True); v = M.X[idx, a] * (1 if d[0] != "-" else -1)
    best = np.full(inv.max() + 1, -np.inf); np.maximum.at(best, inv.ravel(), v); out = np.zeros(M.nn, bool); out[idx[v >= best[inv.ravel()] - 1e-9]] = True; return out

def select(M, sel):
    X = M.X; h = M.h; m = np.ones(M.nn, bool)
    if "part" in sel: m &= M.node_body == M.part_names.index(sel["part"])
    if "facing" in sel: m &= facing(M, sel["facing"])
    if "all" in sel:
        for s in sel["all"]: m &= select(M, s)
        return outermost(M, m, sel["outermost"]) if "outermost" in sel else m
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
    return outermost(M, m, sel["outermost"]) if "outermost" in sel else m

def first_failure(r, ok, P, pct=99.8):
    fin, fil = r["fi_in"][ok], r["fi_il"][ok]
    a = np.percentile(fin[fin > 0], pct) if (fin > 0).any() else 0.0; b = np.percentile(fil[fil > 0], pct) if (fil > 0).any() else 0.0
    worst = max(float(fin.max()), float(fil.max()), 1e-12)
    return dict(first_failure_N=round(P / max(a, b, 1e-12), 1), governs="between layers" if b >= a else "in-layer", worst_element_N=round(P / worst, 1))

def spots(M, r, ok, P, h, pct=99.8):
    """Two things first_failure cannot say (issue 74). Where the headline comes from: the clusters of elements at or above
    its percentile level. And how strong the weakest small place is: the failure index averaged over a ball two cells in
    radius (1.5 mm at most), which a notch only a few cells across can move though the percentile cannot see it. That
    local figure is steadier than the single worst element, and it is for comparing versions at one grid size: refining
    the grid changes the physical averaging radius. Returns (index of the weakest spot's element, its load, the local field, clusters)."""
    ei, ej, ek = M.eijk; n = M.solid.shape; R = min(2 * h, 1.5); k = int(np.ceil(R / h)); g = np.mgrid[-k:k + 1, -k:k + 1, -k:k + 1]; K = ((g ** 2).sum(0) * h * h <= R * R + 1e-9).astype(float)
    W = np.zeros(n); W[ei, ej, ek] = ok; den = np.maximum(ndi.convolve(W, K, mode="constant"), 1.0); loc = np.zeros(len(ei)); raw = np.maximum(r["fi_in"], r["fi_il"])
    for key in ("fi_in", "fi_il"):
        A = np.zeros(n); A[ei, ej, ek] = np.where(ok, r[key], 0.0); loc = np.maximum(loc, (ndi.convolve(A, K, mode="constant") / den)[ei, ej, ek])
    loc = np.where(ok, loc, 0.0); e = int(np.argmax(loc)); level = P / max(first_failure(r, ok, P, pct)["first_failure_N"], 1e-12)
    top = np.zeros(n, bool); top[ei, ej, ek] = ok & (raw >= level); lab, m = ndi.label(top, structure=np.ones((3, 3, 3))); size = np.bincount(lab.ravel())[1:]; cl = []
    for i in np.argsort(-size)[:3]:
        w = lab[ei, ej, ek] == i + 1; cl.append(dict(at_mm=[round(float(v), 1) for v in M.ec[w].mean(0)], share=round(float(size[i] / max(size.sum(), 1)), 2)))
    return e, round(P / max(float(loc[e]), 1e-12), 1), loc, cl

TURN = 20.0        # degrees a linear model is good to: there it is up to 13% off on failure load for the shapes in validation/large_deflection_check.py, about what moving the grid does to a hook

def turned(M, u, skip=(), k=2):
    """How far the part turns, in degrees: the largest rotation (half the curl of the displacement) at any element of a printed
    part, averaged over a ball two cells in radius so one distorted cell does not set it. Rotation is what a linear solve leaves
    out: the lever arm and the direction of each force relative to the plastic stay as drawn. Sag over the part's size misses a
    hook that swings sideways and depends on how much of the part is lever (issue 122)."""
    G = np.einsum("eia,ib->eab", u.reshape(-1, 3)[M.en], (2 * np.array(fea.OFF) - 1.0) / (4 * M.h)); w = np.stack([G[:, 2, 1] - G[:, 1, 2], G[:, 0, 2] - G[:, 2, 0], G[:, 1, 0] - G[:, 0, 1]], 1) / 2
    g = np.mgrid[-k:k + 1, -k:k + 1, -k:k + 1]; K = ((g ** 2).sum(0) <= k * k).astype(float); top = 0.0
    for i in np.setdiff1d(np.unique(M.ebody), list(skip)):                   # each part on its own: two that touch turn separately
        q = M.ebody == i; at = tuple(a[q] for a in M.eijk); A = np.zeros(M.solid.shape); A[at] = 1; n = ndi.convolve(A, K, mode="constant")[at]; v = []
        for d in range(3): A[at] = w[q, d]; v.append(ndi.convolve(A, K, mode="constant")[at] / n)
        top = max(top, float(np.linalg.norm(v, axis=0).max()))
    return float(np.degrees(top))

def large(now, fail):
    """The warning for a part that turns `now` degrees at the applied load and `fail` at the first-failure load, or None.
    Which of the two is past the limit decides which number is in doubt."""
    if max(now, fail) <= TURN: return None
    rough = "the failure load is" if now <= TURN else "the sag is" if fail <= TURN else "sag and failure load are"
    return f"bends {now:.3g} degrees at the applied load, {fail:.3g} by failure. A linear model is good to about {TURN:g}, so {rough} rough."

def print_settings(cp, base=None):
    """The case's (or a part's) slicer settings over the defaults; infill stiffness from its density unless given."""
    pr = dict(base or fea.PRINT); pr.update(cp)
    if "infill_E" not in cp: pr["infill_E"] = round(min(1.0, 0.5 * pr["infill"] + 1.6 * pr["infill"] ** 2), 3) if pr["infill"] < 0.99 else 1.0
    return pr

def zone_labels(labels, cells):
    """The grid's cells numbered by the modifier that gives them infill of their own, 0 where none does. cells: mod_cells()."""
    z = np.zeros(labels.shape, int)
    for j, (m, over, labs) in enumerate(cells):
        if "infill" in over or "pattern" in over: z[m & np.isin(labels, labs)] = j + 1
    return z

def as_sliced(mesh, path, h, b="z", on_bed=True, shift=0.0, cells=None):
    """The grid, shell and plastic volume from G-code of the mesh printed with mesh axis b up, turned back to mesh axes so
    selectors and results stay in mesh coordinates. cells(shape, lo): the modifiers as grid cells. on_bed: the slicer dropped the part onto the bed (our own slicing)."""
    g = G.read(path, h, shift); _, shell, fill = G.as_sliced(g); bead, share = G.bead_bins(g, shell); m = mesh.copy(); m.vertices = slicer.to_bed(m.vertices, b); lo = m.bounds[0]
    lo = np.array([lo[0] - 0.04 - shift * h, lo[1] - 0.04 - shift * h, g["lo"][2] + (lo[2] if on_bed else 0.0)])                # path centres sit half a line inside the outline
    solid, ws = wall_share(g, m, lo, h); back = lambda a: slicer.from_bed(a, b); solid, shell, ws, lo = back(solid), back(shell), back(ws), back(lo)
    zones = zone_labels(solid.astype(int), cells(solid.shape, lo)) if cells else np.zeros(solid.shape, int); own = back(g["infill"]) / h ** 3
    fill, full = G.local_fill(ws, own, solid, h, zones); core = solid & ~shell & ~full; core = core & (zones == 0) if (core & (zones == 0)).any() else core
    f = G.infill_fill(dict(h=h, wall=back(g["wall"]), skin=back(g["skin"]), infill=back(g["infill"])), core if core.any() else solid & ~shell)
    return dict(solid=solid, shell=shell, bead=back(bead), lo=lo, infill=round(f, 3), aligned_share_of_shell=share, fill=fill, local=G.fill_range(fill, ws, solid),
                dense=np.clip(ws, 0, G.MAX_SHARE), plastic_mm3=float(g["wall"].sum() + g["skin"].sum() + g["infill"].sum()), gcode=dict(g["info"], file=path))

def wall_share(g, m, lo, h, q=4):
    """(solid, share): the mesh m (bed axes) voxelised on the G-code grid at lo, and per cell the wall and skin plastic as a
    share of the cell. Plastic in cells outside the part is moved into the next part cell, and each part cell's plastic is
    over the share of it the part fills: the grid fills a part cell whole, so the plastic in it stands for that whole
    cell, as the unsliced model's walls do. Done this way a cell border moving past a face no longer drops a row of wall
    (issue 93)."""
    n = np.asarray(g["n"]); solid = voxelise(m, h, lo, n)[0]; fine = voxelise(m, h / q, lo, n * q)[0]
    inside = fine.reshape(n[0], q, n[1], q, n[2], q).mean((1, 3, 5))
    return solid, G.onto(g["wall"] + g["skin"], solid) / (h ** 3 * np.maximum(inside, 0.25))

def slice_parts(meshes, parts, skip, labels, lo, h, cache, extra, log, names, mods=None, cells=None):
    """An assembly, sliced: each printed part goes through the slicer on its own, lying on its own bed with its own build
    axis and print settings, and what the slicer made is read back onto the assembly's grid at the part's place.
    Parts in `skip` (fixtures, solids that are not printed) are left alone. Returns the shell grid, the wall share grid
    (1 in skipped parts), the infill density grid, per part None or dict(infill, mass_g, gcode), and the seconds the slicer took."""
    zones = zone_labels(labels, cells or []); fill = np.ones(labels.shape)
    shell = np.zeros(labels.shape, bool); dense = np.zeros(labels.shape); out = [None] * len(meshes); ts = 0.0
    for i, (mesh, q) in enumerate(zip(meshes, parts)):
        idx = np.argwhere(labels == i + 1)
        if i in skip or not len(idx): shell[tuple(idx.T)] = True; dense[tuple(idx.T)] = 1.0; continue
        b = "xyz"[q["build"]]; rho = q["mat"]["rho"] or materials.STAND_IN_RHO; t = time.time(); path = slicer.gcode(mesh, b, q["pr"], 1000 * rho, q["mat"].get("family", "PLA"), cache, extra, log=lambda x: log(f"  {names[i]}: {x}"), modifiers=(mods or [None] * len(meshes))[i]); ts += time.time() - t
        g = G.read(path, h); _, sh, _ = G.as_sliced(g); m = mesh.copy(); m.vertices = slicer.to_bed(m.vertices, b); mlo = m.bounds[0]
        glo = np.array([mlo[0] - 0.04, mlo[1] - 0.04, g["lo"][2] + mlo[2]])                            # the G-code grid's corner, in the part's own bed-up coordinates (as for one part)
        k = np.clip(np.floor((slicer.to_bed(lo + (idx + 0.5) * h, b) - glo) / h).astype(int), 0, np.asarray(g["n"]) - 1); k = tuple(k.T)
        # the wall share on the assembly's own grid: the G-code grid is the part's own and need not line up with it, and
        # reading each cell from the one G-code cell its centre falls in skipped or doubled rows of wall (issue 93). So the
        # plastic is interpolated to the cell centres, then moved and scaled as wall_share does, on this grid.
        from scipy.ndimage import map_coordinates
        at = (slicer.to_bed(lo + (np.argwhere(np.ones(labels.shape, bool)) + 0.5) * h, b) - glo) / h - 0.5
        here = lambda a: map_coordinates(a.astype(float), at.T, order=1, mode="grid-constant", cval=0.0).reshape(labels.shape); p = here(g["wall"] + g["skin"]); sparse = here(g["infill"])
        own = labels == i + 1; qn = 4; fine = voxelise(mesh, h / qn, lo, np.asarray(labels.shape) * qn)[0]
        inside = fine.reshape(labels.shape[0], qn, labels.shape[1], qn, labels.shape[2], qn).mean((1, 3, 5))
        ws = G.onto(p, own) / (h ** 3 * np.maximum(inside, 0.25)); dense[own] = np.clip(ws[own], 0, G.MAX_SHARE)
        shell[tuple(idx.T)] = sh[k]; fl, full = G.local_fill(ws, sparse / h ** 3, own, h, zones); fill[own] = fl[own]
        plain = np.zeros(sh.shape, bool); plain[k] = ~sh[k] & ~full[own] & (zones[own] == 0)
        if not plain.any(): plain[k] = ~sh[k]                                                         # every cell is in a zone: average them all
        f = G.infill_fill(g, plain); out[i] = dict(infill=round(f, 3), local=G.fill_range(fl, ws, own), mass_g=float(g["wall"].sum() + g["skin"].sum() + g["infill"].sum()) * rho, gcode=dict(g["info"], file=path))
        log(f"  {names[i]}, built along {b}, G-code: {g['info']['layers']} layers, measured infill fill {f:.2f}" + (f", {out[i]['mass_g']:.2f} g" if q["mat"]["rho"] else ""))
    return shell, dense, fill, out, ts

def placement(M, m, extra):
    """Where a support or load landed, in words an agent can check without the picture: how many nodes, their centre and
    extent, the area they stand for, and which faces of the part's bounding box they lie on."""
    X = M.X[m]; lo, hi = M.X[M.surf].min(0), M.X[M.surf].max(0); tol = 0.51 * M.h
    faces = [f"{'xyz'[a]} {side}" for a in range(3) for side, v in (("min", lo[a]), ("max", hi[a])) if (np.abs(X[:, a] - v) <= tol).any()]
    return dict(extra, nodes=int(m.sum()), area_mm2=round(float((m & M.surf).sum() * M.h ** 2), 1), centre_mm=[round(float(v), 2) for v in X.mean(0)],
                box_mm=[[round(float(v), 2) for v in X.min(0)], [round(float(v), 2) for v in X.max(0)]], on_faces=faces, _at=X)

def run(case, base=".", log=print, cache=None, dry_run=False, on_setup=None, shift=0.0):
    """dry_run: stop once the supports and loads are placed on the first build orientation, and return their placement
    (no slicing, no solve). on_setup(setup) is called at that point in every run, before the solve. shift: move the grid
    origin this fraction of a cell, to measure how much of a result is where the grid happens to fall."""
    if "load_cases" in case: raise ValueError('"load_cases" runs through the command line: layerwise run case.json (it runs each one and puts the results together)')
    case = tidy(library.expand(tidy(case, base), base), base); h = float(case.get("h", 1.0)); names = ["part"]
    if "parts" in case:                                                      # several meshes, in the positions they are assembled in
        loaded = [load(os.path.join(base, q["mesh"]), q.get("object"), False) for q in case["parts"]]; names = [q.get("name", f"part {i + 1}") for i, q in enumerate(case["parts"])]
        lo = np.min([m.bounds[0] for m, _ in loaded], 0) - shift * h; n = np.maximum(1, np.ceil((np.max([m.bounds[1] for m, _ in loaded], 0) - lo) / h - 1e-9).astype(int))
        solid = np.zeros(n, np.int32); info = dict(loaded[0][1]); vol = 0.0
        for i, (m, _) in enumerate(loaded): solid[voxelise(m, h, lo, n)[0] & (solid == 0)] = i + 1; vol += float(m.volume)
        info["volume_cm3"] = round(vol / 1000, 2)
    else:
        mesh, info = load(os.path.join(base, case["mesh"]), case.get("object"), case.get("recentre", False)); solid, lo = voxelise(mesh, h, mesh.bounds[0] - shift * h if shift else None); info["volume_cm3"] = round(float(mesh.volume) / 1000, 2)
    ne = int((solid > 0).sum()); info["grid_volume_cm3"] = round(ne * h ** 3 / 1000, 2)
    rate = fea.solve_rate()
    again = any(s.get("type") == "push_only" for s in case.get("supports", [])) or "parts" in case or case.get("contact", {}).get("reach", 0) > 0; sec = ne / rate
    log(f"{ne} elements at h = {h} mm; about {sec:.0f} s per orientation for one solve" if sec >= 1.5 else f"{ne} elements at h = {h} mm; a second or two per orientation for one solve")
    if again: log("  a push-only support or contact between parts repeats the solve until the bearing patch settles: on the examples 3 to 20 times that, more above 50,000 elements. The first orientation's time is the guide for the rest.")
    if case.get("buckling") or ne > 150000: log("  " + "; ".join(x for x in ("buckling adds several times that" if case.get("buckling") else "", "consider a larger h" if ne > 150000 else "") if x))
    material = lambda m: fea.resolve_material(m, log); kind = lambda m: m.get("family", "isotropic" if m.get("isotropic") else "custom")
    mat = material(case.get("material", "PETG")); cp = case.get("print", {})
    if str(mat.get("source", "")).startswith("datasheet"): log(f"material {mat['family']}: {mat['warnings'][0]}")
    if cp == "from_3mf": cp = {k: v for k, v in info.get("print", {}).items() if not k.startswith("_")}; log(f"print settings read from the 3MF: {cp}")
    pr = print_settings(cp); own = case.get("parts", [])                     # a part may give its own build_axis, material and print settings
    builds = ["x", "y", "z"] if case.get("build_axis") == "all" else [case.get("build_axis", "z")]; out = []
    builds = ["z" if b == "as_sliced" else b for b in builds]; est = (solid, lo, pr); want = case.get("slice", True)   # sliced by default when a slicer is there
    mods = case.get("modifiers", []); pmesh = [m for m, _ in loaded] if "parts" in case else [mesh]
    idle_part = [q.get("fixture", bool(fea.resolve_material(q.get("material", mat)).get("isotropic"))) for q in own] or [False]; thin = []        # the thinnest section of each printed part, and how many cells it gets (issue 121)
    for m, nm, skip in zip(pmesh, names, idle_part):
        s = None if skip or shift else sections.thinnest(m); said = sections.coarse(s, h, repr(nm) if own else "the part")
        if s: thin.append(dict(part=nm, mm=s["mm"], at_mm=s["at_mm"], cells=round(s["mm"] / h, 1)))
        if said: log("  WARNING: " + said)
    mod_parts = lambda q: [names.index(q["part"])] if "part" in q else list(range(len(pmesh)))          # which parts a modifier acts on
    mod_bounds = lambda q: (np.min([pmesh[i].bounds[0] for i in mod_parts(q)], 0), np.max([pmesh[i].bounds[1] for i in mod_parts(q)], 0))
    def mod_cells(shape, at):                                                # each modifier as cells of the grid whose centres lie in it
        P = at + (np.indices(shape).reshape(3, -1).T + 0.5) * h
        return [(MOD.inside(q, mod_bounds(q), P).reshape(shape), q["print"], [i + 1 for i in mod_parts(q)]) for q in mods]
    if mods and "gcode" in case: log("modifiers: the G-code given already holds whatever modifiers it was sliced with, so the case's modifiers are only drawn, not applied")
    if dry_run: want = None; builds = builds[:1]
    if "gcode" in case and not dry_run: builds = ["z"]
    elif want and (not fea.core_path() or not slicer.find()):
        log("not slicing (" + ("needs the Rust core" if not fea.core_path() else "no slicer found, set LAYERWISE_SLICER") + "): using the wall and infill estimate" + ("" if "slice" in case else '. Slicing is the default; "slice": false turns it off and this line with it')); want = None
    for b in builds:
        solid, lo, pr = est; sliced = None; tb = time.time(); ts = 0.0
        if "gcode" in case and not dry_run: sliced = as_sliced(mesh, os.path.join(base, case["gcode"]), h, "z", False, shift)   # the mesh must sit as it was sliced (z up)
        elif want and not own: path = slicer.gcode(mesh, b, pr, 1000 * (mat["rho"] or materials.STAND_IN_RHO), mat.get("family", "PLA"), cache, want if isinstance(want, dict) else None, log=lambda x: log(f"build {b}: {x}"), modifiers=[(MOD.mesh(q, mod_bounds(q)), q["print"]) for q in mods]); ts = time.time() - tb; sliced = as_sliced(mesh, path, h, b, True, shift, mod_cells)
        if sliced:
            solid, lo, f = sliced["solid"], sliced["lo"], sliced["infill"]; asked = float(pr["infill"]); pr = dict(pr, infill=f, infill_E=round(min(1.0, 0.5 * f + 1.6 * f ** 2), 3))
            log(f"build {b}, G-code: {sliced['gcode']['layers']} layers, infill fill {f:.2f} measured ({asked:.2f} asked)" + (f", {sliced['local']['lowest']:.2f} to {sliced['local']['highest']:.2f} from place to place" if sliced["local"] else "") + f", {sliced['plastic_mm3'] / 1000:.2f} cm3 of plastic")
            if "gcode" not in case and abs(f - asked) > 0.1: log(f"  WARNING: the G-code's infill is {f:.2f} full where the case asked for {asked:.2f}; the model uses the measured figure")
        parts = [dict(build=AX[q.get("build_axis", b)], mat=material(q.get("material", mat)), pr=print_settings(q["print"], pr) if "print" in q else pr) for q in own] or None
        psl = None
        if want and own:                                                     # an assembly: each printed part sliced on its own
            idle = [i for i, q in enumerate(own) if q.get("fixture", bool(parts[i]["mat"].get("isotropic"))) or parts[i]["mat"].get("isotropic")]
            pmods = [[(MOD.mesh(q, mod_bounds(q)), q["print"]) for q in mods if i in mod_parts(q)] for i in range(len(loaded))]
            pshell, pdense, pfill, psl, ts = slice_parts([m for m, _ in loaded], parts, idle, solid, lo, h, cache, want if isinstance(want, dict) else None, log, names, pmods, mod_cells(solid.shape, lo))
            for q, s in zip(parts, psl):
                if s: q["pr"] = dict(q["pr"], infill=s["infill"], infill_E=round(min(1.0, 0.5 * s["infill"] + 1.6 * s["infill"] ** 2), 3))
        M = fea.Model(solid, lo, h, AX[b], mat=mat, pr=pr, sym_y=False, log=log, shell=pshell if psl else sliced["shell"] if sliced else None, mass=sliced["plastic_mm3"] * (mat["rho"] or materials.STAND_IN_RHO) if sliced else None,
                      parts=parts, bead=sliced["bead"] if sliced and case.get("bead") else None,
                      dense=pdense if psl else sliced["dense"] if sliced else None, modifiers=mod_cells(solid.shape, lo) if mods and not (sliced or psl) else None, fill=pfill if psl else sliced["fill"] if sliced else None); nd = 3 * M.nn; M.part_names = names; ct = case.get("contact", {})
        if psl: M.part_mass = [s["mass_g"] if s else g for s, g in zip(psl, M.part_mass)]; M.mass = sum(M.part_mass)   # the sliced parts weigh what the slicer laid down
        M.tangent = 1.0 if ct.get("friction") == "stick" else 1e-3
        if M.nbody > 1 or ct.get("reach", 0) > 0: log(f"  {len(M.find_pairs(float(ct.get('clearance', 0.0)), float(ct.get('reach', 0.0))))} contact pairs")
        if 0 < float(ct.get("reach", 0)) < h: log(f"  WARNING: contact reach {float(ct['reach']):g} mm is under one {h:g} mm grid cell. Gaps are counted in whole cells, so only faces already touching are paired and a real gap will never close. Use a reach of at least {h:g}.")
        fixed = []; contact = None; planes = []; bearing_marks = []; marks = np.zeros(M.nn, bool); pmarks = np.zeros(M.nn, bool); bearing_only = bool(case.get("exclude_bearing_only", True)); groups = []; spring = np.zeros(nd); ubar = np.zeros(nd); moved = []; shown = []
        for s in case["supports"]:
            m = select(M, s["where"]); marks |= m & (s["type"] != "push_only" or not bearing_only) & bool(s.get("exclude", True))
            if not m.any(): raise ValueError(f"support selects no nodes: {s}")
            if s["type"] == "fixed": shown.append(placement(M, m, dict(name=s.get("name", f"fixed {len(groups) + 1}"), kind="fixed", holds=s.get("dofs", "xyz")))); fixed += [3 * np.nonzero(m)[0] + AX[d] for d in s.get("dofs", "xyz")]; groups.append((s.get("name", f"fixed {len(groups) + 1}"), [3 * np.nonzero(m)[0] + AX[d] for d in s.get("dofs", "xyz")], s.get("dofs", "xyz")))
            elif s["type"] == "push_only":
                p = s["where"].get("plane") or next((q["plane"] for q in s["where"].get("all", []) if "plane" in q), None)   # the plane may sit in an all-list beside a part
                if p is None: raise ValueError(f"push-only support {s.get('name', '')!r} needs a plane in its where, on its own or in its all-list, to know which way it pushes")
                a = AX[p["axis"]]; sgn = {"-": -1.0, "+": 1.0}[s["pushes"][0]] if "pushes" in s else (-1.0 if p.get("at", "max") == "max" else 1.0)
                cd = 3 * np.nonzero(m)[0] + a; planes.append((cd, np.full(len(cd), sgn))); groups.append((s.get("name", "push_only" if len(planes) == 1 else f"push_only {len(planes)}"), [cd], p["axis"]))
                if s.get("exclude", True): bearing_marks.append(cd)
                cd, first = np.unique(np.concatenate([q[0] for q in planes]), return_index=True); contact = (cd, np.concatenate([q[1] for q in planes])[first], cd[:0])    # any number of planes, each pushing its own way
                shown.append(placement(M, m, dict(name=groups[-1][0], kind="push_only", pushes=("+" if sgn > 0 else "-") + p["axis"])))
            elif s["type"] == "spring":                                      # k: N/mm to ground per axis, shared equally between the nodes
                ax = [d for d in range(3) if s["k"][d]]; dl = [3 * np.nonzero(m)[0] + d for d in ax]; groups.append((s.get("name", f"spring {len(groups) + 1}"), dl, "".join("xyz"[d] for d in ax)))
                for d, q in zip(ax, dl): spring[q] += s["k"][d] / m.sum()
                shown.append(placement(M, m, dict(name=groups[-1][0], kind="spring", k_N_per_mm=[float(v) for v in s["k"]])))
            else: raise ValueError(f"support type {s['type']!r}: use fixed, push_only or spring")
        F = np.zeros(nd); total = np.zeros(3); lm = np.zeros(M.nn, bool)
        for L in case["loads"]:
            m = select(M, L["where"]); lm |= m
            if not m.any(): raise ValueError(f"load selects no nodes: {L}")
            if "displacement" in L:                                          # the region is moved this far; null leaves a direction free
                ax = [d for d in range(3) if L["displacement"][d] is not None]; dl = [3 * np.nonzero(m)[0] + d for d in ax]; fixed += dl
                for d, q in zip(ax, dl): ubar[q] = L["displacement"][d]
                moved.append(L); groups.append((L.get("name", f"displacement {len(moved)}"), dl, "".join("xyz"[d] for d in ax)))
                shown.append(placement(M, m, dict(name=groups[-1][0], kind="displacement", displacement_mm=L["displacement"]))); continue
            f = np.array(L["force"], float); total += f; shown.append(placement(M, m, dict(name=L.get("name", f"load {sum(q['kind'] == 'force' for q in shown) + 1}"), kind="force", force_N=[float(v) for v in f])))
            for d in range(3): F[3 * np.nonzero(m)[0] + d] += f[d] / m.sum()
        keep = np.zeros(M.nn, bool)                                           # regions with a job the load case does not show: never offered for removal
        for i, sel in enumerate(case.get("keep", [])):
            m = select(M, sel); keep |= m
            if not m.any(): raise ValueError(f"keep region selects no nodes: {sel}")
            shown.append(placement(M, m, dict(name=f"keep {i + 1}", kind="keep")))
        res_mods = []
        for i, (cm, over, labs) in enumerate(mod_cells(solid.shape, lo)):
            cells = cm[M.eijk] & np.isin(M.ebody + 1, labs); nm = np.zeros(M.nn, bool); nm[M.en[cells].ravel()] = True; nmq = mods[i].get("name", f"modifier {i + 1}")
            if not cells.any(): raise ValueError(f"modifier {nmq!r} covers no cell of the part: check its shape against `layerwise inspect`")
            shown.append(placement(M, nm, dict(name=nmq, kind="modifier", print=over))); res_mods.append(dict(name=nmq, part=[names[j - 1] for j in labs], print=over, cells=int(cells.sum()),
                                                                                                     applied="by the slicer" if sliced or psl else "on the estimate"))
        setup = dict(build_axis=b, grid_mm=h, groups=shown, solid=M.X[M.surf], bounds=[M.X[M.surf].min(0), M.X[M.surf].max(0)], exclude_radius=float(case.get("exclude_radius", 2.5)))
        if on_setup and b == builds[0]: on_setup(setup)
        if dry_run: return [dict(build_axis=b, grid_mm=h, elements=int(len(M.en)), groups=[{k: v for k, v in q.items() if k != "_at"} for q in shown], _setup=setup)]
        md = case.get("modal")
        if md and any(not q["mat"]["rho"] for q in M.parts): raise ValueError("modal: natural frequencies need a density. Add \"rho\" (g/cm3) to the material")
        modal = (M.dof_mass([(q["kg"], select(M, q["where"])) for q in md.get("masses", [])]), int(md.get("modes", 3))) if md else None
        if restrained(M, fixed, spring, contact, F, names): contact = (contact[0], contact[1], contact[0]); log("  the push-only support is all that holds the part along its axis: starting in contact everywhere")
        tsolve = time.time(); u = M.solve(np.concatenate(fixed) if fixed else np.array([], int), F, contact=contact, buckle=4 if case.get("buckling") else 0, ubar=ubar if moved else None, spring=spring if spring.any() else None, modal=modal); tsolve = time.time() - tsolve
        last = (getattr(M, "core_info", None) or {}).get("passes", [{}])[-1].get("residual", 0.0)
        ps = (getattr(M, "core_info", None) or {}).get("passes", [{}]); moving = len(ps) > 1 and not ps[-1].get("settled", ps[-1]["release"] + ps[-1]["add"] <= max(1, ps[-1]["held"] // 50))   # the contact patch never stopped changing (the core says; an older core is judged by counts)
        off = max(abs(float(M.R[k::3][(M.held | (spring > 0))[k::3]].sum() + total[k])) for k in range(3)) if not moved else 0.0                         # supports must carry exactly the load
        if not np.isfinite(u).all() or not last <= 1e-3 or moving or getattr(M, "unsettled", False) or off > 0.02 * max(float(np.linalg.norm(total)), 1e-12):
            why = (f"the contact patch was still changing after {len(ps)} passes ({ps[-1]['release']} pairs letting go and {ps[-1]['add']} closing of {ps[-1]['held']} held)" if moving or getattr(M, "unsettled", False) else
                   f"residual {last:.1e}, {off:.3g} N of the load not carried by the supports")
            raise RuntimeError(f"build {b}: the solve did not settle ({why}), so there is no result. The part can still move freely somewhere: "
                               "a support that holds only some axes, a push-only support the load pulls away from, a part held on a single line"
                               + (", or parts that never come to rest on each other (check \"contact\": a gap wider than `reach` is never closed)" if "parts" in case or "contact" in case else "") + ". Check the supports.")
        r = M.indices(u); applied = total; took = [np.array([M.R[q].sum() if len(q) else 0.0 for q in (dl[ax.index(d)] if d in ax else [] for d in "xyz")]) for _, dl, ax in groups[-len(moved):]] if moved else []
        if moved and not total.any(): total = max(took, key=np.linalg.norm)   # driven by displacement alone: the load is the force the largest one takes
        P = float(np.linalg.norm(total))
        # What is left out of the strength check (issue 43). Beside a fixed patch or a load: everything within exclude_radius, since a rigid patch
        # makes the stress there unreal. Beside a push-only support: only the one layer of elements touching nodes that ended up bearing. Where the
        # part has lifted off (the back of a bracket above its screw) the plastic is checked: that is where a screwed bracket starts to go.
        if contact is not None and bearing_only:
            active = contact[0][M.act[contact[0]]]
            for dofs in bearing_marks: pmarks[dofs[np.isin(dofs, active)] // 3] = True
        ex = float(case.get("exclude_radius", 2.5)); near = cKDTree(M.X[marks | lm]).query(M.ec, distance_upper_bound=ex)[0] < np.inf
        if pmarks.any(): near |= cKDTree(M.X[pmarks]).query(M.ec, distance_upper_bound=h)[0] < np.inf
        fixt = [i for i, q in enumerate(own) if q.get("fixture", bool(M.parts[i]["mat"].get("isotropic")))]             # there to load or hold the printed parts, not being designed
        ok = M.isshell & ~near & np.isfinite([q["mat"]["Xt"] for q in M.parts])[M.ebody] & ~np.isin(M.ebody, fixt); dirn = total / max(P, 1e-12)
        printed_g = float(M.mass) - sum(float(M.part_mass[i]) for i in fixt)
        res = dict(build_axis=b, grid_mm=h, elements=int(len(M.en)), mass_g=round(printed_g, 2), mass_source="gcode" if sliced or psl else "grid", material_source=mat.get("source", "the case's own figures"), applied_load_N=round(P, 2),
                   sag_mm=round(float(np.abs(u.reshape(-1, 3)[lm] @ dirn).mean()), 4), material=kind(mat), strength={})
        lab = np.zeros(M.solid.shape, int); lab[M.eijk] = M.ebody + 1; bridge = float(case.get("bridge_mm", 10.0))                       # each printed part as it lies on its own bed
        if res_mods: res["modifiers"] = res_mods
        if "service_temp_C" in case:                                         # a warning only: every strength and stiffness in the run is a room-temperature figure
            res["service_temp_C"] = float(case["service_temp_C"]); hot = [materials.heat_warning(q["mat"], res["service_temp_C"], names[i] if own else "the part") for i, q in enumerate(M.parts) if i not in fixt and not q["mat"].get("isotropic")]
            if any(hot): res["heat_warning"] = " ".join(dict.fromkeys(filter(None, hot)))
        if thin: res["thinnest_section"] = min(thin, key=lambda q: q["cells"])
        res["overhang_area_mm2"] = round(sum(overhang.area(lab == i + 1, h, q["b"], bridge) for i, q in enumerate(M.parts) if i not in fixt), 1); res["needs_supports"] = bool(res["overhang_area_mm2"] >= overhang.NEEDS); res["needs_supports_from"] = "grid"
        if psl:                                                              # an assembly: the printed parts' supports and print times added up
            got = [(s["gcode"], q["mat"]["rho"] or materials.STAND_IN_RHO) for s, q in zip(psl, M.parts) if s]; times = [g.get("print_time_min") for g, _ in got]
            res["support_mass_g"] = round(sum(g.get("support_mm3", 0.0) * r for g, r in got), 2); res["print_time_min"] = round(sum(times), 1) if got and all(times) else None
            res["needs_supports"] = bool(res["support_mass_g"] >= max(0.02, 0.05 * res["mass_g"])); res["needs_supports_from"] = "slicer"; res["gcode"] = {"parts": {names[i]: s["gcode"] for i, s in enumerate(psl) if s}}; res["local_infill"] = {"parts": {names[i]: s["local"] for i, s in enumerate(psl) if s}}
        if sliced:                                                           # the slicer's own word on it: what it laid down as support, and how long the print takes
            gi = sliced["gcode"]; res["support_mass_g"] = round(gi.get("support_mm3", 0.0) * (mat["rho"] or materials.STAND_IN_RHO), 2); res["print_time_min"] = gi.get("print_time_min")
            if want: res["needs_supports"] = bool(res["support_mass_g"] >= max(0.02, 0.05 * res["mass_g"])); res["needs_supports_from"] = "slicer"   # our own slice asks for supports wherever the slicer wants them; someone else's G-code may have had them off
        if not sliced and not psl:                                           # print settings thinner than a cell: the wall and infill estimate cannot see them
            blind = [k for k, t in (("walls", pr["walls"] * pr["line"]), ("top", pr["top"] * pr["layer"]), ("bottom", pr["bottom"] * pr["layer"])) if t < h - 1e-9]
            if blind:
                res["unresolved_print_settings"] = blind
                if b == builds[0] and "walls" in blind: log(f"  WARNING: the walls ({pr['walls'] * pr['line']:.2f} mm) are thinner than one {h:g} mm cell, so the grid rounds them: one wall more or less will not show. Use \"slice\": true or a smaller h to see it.")
        if own: res["parts"] = {nm: dict(mass_g=round(g, 2) if q["mat"]["rho"] else None, material=kind(q["mat"]), **({} if q["mat"].get("isotropic") else {"build_axis": "xyz"[q["b"]]}), **({"fixture": True} if i in fixt else {})) for i, (nm, g, q) in enumerate(zip(names, M.part_mass, M.parts))}
        if fixt: res["fixtures"] = dict(parts=[names[i] for i in fixt], mass_g=round(sum(float(M.part_mass[i]) for i in fixt), 2) if all(M.parts[i]["mat"]["rho"] for i in fixt) else None, note="left out of mass, the strength check, hot spots, idle share and the add/remove regions")
        if M.aligned.any(): res["bead"] = dict(aligned_share_of_shell=sliced["aligned_share_of_shell"], note="cells with one clear bead direction are stiff and strong along it; across-bead figures are assumptions, see materials")
        res["reactions_N"] = {}                                              # force each support puts on the part, at the applied load
        seen = np.zeros(nd, bool)
        for name, dl, axes in groups:                                        # a dof held by two supports counts for the first
            v = [0.0, 0.0, 0.0]
            for d, ax in zip(dl, axes): d = d[~seen[d]]; v[AX[ax]] = round(float(M.R[d].sum()), 1); seen[d] = True
            res["reactions_N"][name] = v
        res["groups"] = [{k: v for k, v in q.items() if k != "_at"} for q in shown]
        res["reactions_N"]["balance_check"] = [round(float(M.R[k::3][(M.held | (spring > 0))[k::3]].sum() + applied[k]), 2) for k in range(3)]
        def at(m, level):                                                    # a custom dict has one level; a family with figures replaced keeps them at every level
            try: f = materials.material(m["family"], level=level) if "family" in m else m; return fea.override(f, m["overrides"]) if "family" in m and m.get("overrides") else f
            except Exception: return m
        for level in ("p25", "median", "p75", "tds"): res["strength"][level] = first_failure(M.indices(u, [at(q["mat"], level) for q in M.parts]), ok, P)
        if all(v["governs"] == "in-layer" for v in res["strength"].values()): res["strength"]["note"] = "in-layer strength governs, so the spread in layer adhesion does not move the answer"
        fmax = np.maximum(r["fi_in"], r["fi_il"])[ok]; x = res["strength"]["median"]["first_failure_N"] / max(P, 1e-12)
        if moved: res["displacement"] = [dict(displacement_mm=L["displacement"], force_N=[round(float(v), 2) for v in f], first_failure_mm=[None if v is None else round(v * x, 4) for v in L["displacement"]]) for L, f in zip(moved, took)]
        if modal:
            hz, shapes = M.hz, M.shapes.reshape(len(M.hz), -1, 3); ke = np.einsum("n,mnd->md", modal[0][::3], shapes ** 2); res["_modes"] = dict(nodes=M.X, frequencies_Hz=np.array(hz), shapes=shapes)
            res["modal"] = dict(frequencies_Hz=[round(float(f), 2) for f in hz], motion_share_xyz=[[round(float(v), 2) for v in k / k.sum()] for k in ke], mass_kg=round(float(modal[0][::3].sum() * 1e3), 4))
        # for the next design step: where it is working hardest, and how much plastic is doing almost nothing
        work = np.where(ok, np.maximum(r["fi_in"], r["fi_il"]), 0.0); res["hot_spots"] = []; left = work.copy(); top = float(work.max()) or 1.0
        ew, res["weakest_spot_N"], loc, res["first_failure_at"] = spots(M, r, ok, P, h); res["weakest_spot_at_mm"] = [round(float(v), 1) for v in M.ec[ew]]
        for _ in range(5):
            e = int(np.argmax(left))
            if left[e] < 0.5 * top: break
            around = np.linalg.norm(M.ec - M.ec[e], axis=1) < max(5.0, 4 * h)
            res["hot_spots"].append(dict(at_mm=[round(float(v), 1) for v in M.ec[e]], part=names[int(M.ebody[e])], kind="between layers" if r["fi_il"][e] >= r["fi_in"][e] else "in-layer", share_of_peak=round(float(left[e] / top), 2),
                                         spot_N=round(P / max(float(loc[around].max()), 1e-12), 1), sets_headline=any(np.linalg.norm(np.array(q["at_mm"]) - M.ec[e]) < max(5.0, 4 * h) for q in res["first_failure_at"])))
            left[around] = 0
        shell_ok = ok; idle = shell_ok & (work < 0.1 * np.percentile(work[shell_ok], 99.8)) if shell_ok.any() else shell_ok
        res["idle_share_of_shell"] = round(float(idle.sum() / max(shell_ok.sum(), 1)), 2)
        p8 = float(np.mean(work[shell_ok] ** 8) ** 0.125) if shell_ok.any() else 0.0; res["smooth_score_N"] = round(P / max(p8, 1e-12), 1)
        res["sensitivity"], blocks = sensitivity.regions(M, u, np.maximum(r["fi_in"], r["fi_il"]), near, lm | (M.held & (M.R != 0)).reshape(-1, 3).any(1), names, res["strength"]["median"]["first_failure_N"] / max(P, 1e-12), case.get("block_mm"), skip=fixt, keep=keep if keep.any() else None)
        if M.pairs: res["contact"] = dict(pairs=len(M.pairs), closed=int(M.closed.sum()), force_N=round(float(M.pair_normal[M.closed].sum()), 1))
        res["elements_past_failure_at_quoted_load"] = int((fmax * res["strength"]["median"]["first_failure_N"] / P > 1.0).sum()); res["elements_checked"] = int(ok.sum())
        med = res["strength"]["median"]; res["first_failure_N"] = med["first_failure_N"]; res["governs"] = med["governs"]
        if not med["first_failure_N"] < 1e9: raise RuntimeError(f"build {b}: first failure came out at {med['first_failure_N']:.3g} N, which means no stress reached the checked plastic. The load is probably on a piece with no path to a support.")
        turn = turned(M, u, fixt); res["rotation_deg"] = round(turn, 2); res["rotation_deg_at_failure"] = round(turn * x, 2)
        if big := large(res["rotation_deg"], res["rotation_deg_at_failure"]): res["large_deflection"] = big
        if any(gap > 0 for _, _, gap in (M.pairs or [])):
            res["scaling_warning"] = (
                "Contact includes a gap. Solve at the intended load. Closing a gap changes stiffness, "
                "so extrapolated failure loads and scaled reactions may be unreliable.")
        skipped = M.isshell & near & np.isfinite([q["mat"]["Xt"] for q in M.parts])[M.ebody] & ~np.isin(M.ebody, fixt)   # plastic left out of the check for being beside a support or load
        if skipped.any():
            wk = np.where(skipped, np.maximum(r["fi_in"], r["fi_il"]), 0.0); e = int(np.argmax(wk)); beside = min((q for q in shown if q["kind"] not in ("keep", "modifier")), key=lambda q: float(np.linalg.norm(q["_at"] - M.ec[e], axis=1).min()))
            res["excluded_peak"] = dict(utilisation=round(float(wk[e] * med["first_failure_N"] / max(P, 1e-12)), 2), at_mm=[round(float(v), 1) for v in M.ec[e]], beside=beside["name"], kind="between layers" if r["fi_il"][e] >= r["fi_in"][e] else "in-layer")
            if res["excluded_peak"]["utilisation"] > 1.2 and beside["kind"] == "push_only":      # beside a screw or a clamp the peak is the rigid support's own doing; beside a bearing surface it may be real
                res["excluded_peak"]["warning"] = (f"the highest stress in the part is inside the zone skipped beside '{beside['name']}', at {res['excluded_peak']['utilisation']:.1f} times the reported limit. "
                                                   "If that support or load bears on the part over an area in real life, the weak place may be there and the quoted load too high.")
        res["strength_to_weight_N_per_g"] = round(med["first_failure_N"] / max(res["mass_g"], 1e-9), 1)
        bare = list(dict.fromkeys(q["mat"].get("family", names[i] if own else "this material") for i, q in enumerate(M.parts) if i not in fixt and not q["mat"]["rho"]))
        if bare: res.update(mass_g=None, strength_to_weight_N_per_g=None, mass_note=f"not known: no density on file for {', '.join(bare)}. Add \"rho\" (g/cm3) to the material"); res["sensitivity"]["mass_note"] = f"block masses take {1000 * materials.STAND_IN_RHO:g} g/cm3 where there is no density: use them as shares of the part"
        if case.get("buckling"):
            try: f, _ = M.buckling(); res["buckling_N"] = round(f * P, 1)
            except MemoryError: res["buckling_N"] = "not run: out of memory, use a coarser h"
        res["slice_s"] = round(ts, 1); res["solve_s"] = round(tsolve, 1); res["total_s"] = round(time.time() - tb, 1); log(f"  build {b} took {res['total_s']:.0f} s" + (f" ({ts:.0f} s of it slicing)" if ts >= 1 else ""))
        res["mesh"] = {k: v for k, v in info.items() if k != "print"}; res["print"] = {k: v for k, v in pr.items()}
        if sliced: res["gcode"] = sliced["gcode"]; res["local_infill"] = sliced["local"]
        res["_fields"] = dict(ec=M.ec, fi_in=r["fi_in"], fi_il=r["fi_il"], ok=ok, marks=M.X[marks], loads=M.X[lm], blocks=blocks, setup=setup); out.append(res)
    return out
