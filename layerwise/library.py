"""Named load cases. A case's "load_case" block is expanded into ordinary supports and loads, placed from the mesh's
bounds and the screw holes `layerwise inspect` finds. `layerwise expand case.json` prints the expanded case.

Words used in the parameters: a face is "x max", "z min", ... (a side of the part's bounding box); a direction is
"-z", "+x", ...; an axis is "x", "y" or "z". Distances are in mm. `force` is the total load in newtons (default 100).
docs/load-cases.md says what each case stands for and why these twelve were chosen."""
import difflib, json, math, os, numpy as np, trimesh

AX = {"x": 0, "y": 1, "z": 2}

TAKES = {"direction": ("+x", "-x", "+y", "-y", "+z", "-z"), "axis": ("x", "y", "z"), "face": ("x min", "x max", "y min", "y max", "z min", "z max")}
# load case parameters that are one of those words, and the keys of the ones that are a dict
WORDS = {"down": "direction", "pull": "direction", "push": "direction", "across": "axis", "opens": "axis", "pivot": "axis", "pin": "axis", "axis": "axis", "span": "axis",
         "wall": "face", "base": "face", "mouth": "face", "floor": "face", "held": "face"}
NESTED = {"bar": ("axis", "center", "radius")}

def word(v, kind, where):
    """v as the code reads it: lower case, a bare axis given for a direction taken as plus. kind is a name in TAKES or the
    tuple of words allowed. Anything else stops the run, saying which field, what it got and what it takes."""
    allowed = TAKES.get(kind, kind) if isinstance(kind, str) else kind; s = " ".join(v.lower().split()) if isinstance(v, str) else v
    if kind == "direction" and s in TAKES["axis"]: s = "+" + s
    if not isinstance(s, str) or s not in allowed: raise ValueError(f"{where}: got {json.dumps(v)}, takes one of {', '.join(allowed)}")
    return s

def face(s): a, side = s.split(); return AX[a], side
def vec(d, f): v = [0.0, 0.0, 0.0]; v[AX[d[-1]]] = -f if d[0] == "-" else f; return v
def plane(a, side): return {"plane": {"axis": "xyz"[a], "at": side}}

class Part:
    """What expansion knows about the mesh: bounds, case grid size, and the round holes on its outer faces."""
    def __init__(self, case, base):
        from .voxelise import load, voxelise
        from .inspect import holes
        qs = case["parts"] if "parts" in case else [case]
        mesh = trimesh.util.concatenate([load(os.path.join(base, q["mesh"]), q.get("object"), q.get("recentre", False))[0] for q in qs])
        self.lo, self.hi = mesh.bounds; self.size = self.hi - self.lo; self.h = float(case.get("h", 1.0))
        self.g = float(np.clip(self.size.min() / 40, 0.3, 0.75)); self.solid, self.glo = voxelise(mesh, self.g); self.holes = holes(self.solid, self.glo, self.g)

    def box(self, **lim):
        """Box over the whole part, narrowed on the axes given: box(x=(10, 20))."""
        lo, hi = self.lo - 1.0, self.hi + 1.0
        for k, (a, b) in lim.items(): lo[AX[k]], hi[AX[k]] = min(a, b), max(a, b)
        return {"box": {"min": (np.floor(lo * 100 - 1e-6) / 100).tolist(), "max": (np.ceil(hi * 100 + 1e-6) / 100).tolist()}}   # rounded outwards, so a face that sits at -0.005 stays inside

    def band(self, a, side, d0, d1):
        """The slice of the part between d0 and d1 mm in from a face."""
        s = -1.0 if side == "max" else 1.0; o = self.hi[a] if side == "max" else self.lo[a]
        d0, d1 = min(d0, d1), max(d0, d1); d0 = -1.0 if d0 <= 0 else d0       # a band that starts at the face starts outside it, as box does on the other axes (issue 77)
        return self.box(**{"xyz"[a]: (o + s * d0, o + s * d1)})

    def longest(self, skip=()): return max((i for i in range(3) if i not in skip), key=lambda i: self.size[i])

    def hole(self, axis):
        hs = [q for q in self.holes if q["axis"] == axis]
        if not hs: raise ValueError(f"no round hole found along {axis} (holes found: {[q['face'] for q in self.holes]})")
        q = max(hs, key=lambda q: q["diameter_mm"]); c = [0.0 if v is None else v for v in q["center"]]
        return {"all": [{"cylinder": {"axis": axis, "center": c, "radius": round(q["diameter_mm"] / 2 + self.h, 2)}}, {"surface": True}]}, c

    def thickness(self, q):
        """Plate thickness around a hole, measured in from its face on a ring just outside it (12 mm at most)."""
        a = AX[q["axis"]]; o = [i for i in range(3) if i != a]; s = np.moveaxis(self.solid, a, 0); s = s if q["face"].endswith("min") else s[::-1]
        c = [(q["center"][k] - self.glo[k]) / self.g for k in o]; r = q["diameter_mm"] / 2 / self.g + 2; t = []
        for w in np.linspace(0, 2 * np.pi, 12, endpoint=False):
            i, j = int(c[0] + r * np.cos(w)), int(c[1] + r * np.sin(w))
            if 0 <= i < s.shape[1] and 0 <= j < s.shape[2] and s[0, i, j]: t.append(len(s) if s[:, i, j].all() else int(np.argmin(s[:, i, j])))
        return min(12.0, float(np.median(t)) * self.g) if t else 6.0

    def mounted(self, spec, lc, name="wall"):
        """A face held against a wall: each screw hole on it fixed under a washer, the wall pushing back but not pulling.
        "fixing": "face" bonds the whole face (tape, glue, or no holes modelled)."""
        a, side = face(spec); hs = [q for q in self.holes if q["face"] == spec]
        if lc.get("fixing") == "face": return [{"name": name, "type": "fixed", "where": plane(a, side)}]
        if not hs: raise ValueError(f'no screw holes found on face "{spec}" (holes are on: {sorted({q["face"] for q in self.holes}) or "no face"}). Name the face the screws go through, or add "fixing": "face" to bond the whole face')
        out = []
        for i, q in enumerate(hs):
            t = self.thickness(q); cyl = {"axis": q["axis"], "center": [0.0 if v is None else v for v in q["center"]], "radius": round(q["diameter_mm"] / 2 + 3.5, 1)}
            cyl["from" if side == "max" else "to"] = round(float(self.hi[a] - t if side == "max" else self.lo[a] + t), 2)
            out.append({"name": f"screw {i + 1}", "type": "fixed", "where": {"all": [{"cylinder": cyl}, {"surface": True}]}})
        return out + [{"name": name, "type": "push_only", "where": plane(a, side)}]

def surf(*sel): return {"all": [*sel, {"surface": True}]}
def against(d): return ("+" if d[0] == "-" else "-") + d[-1]
def sits_on(sel, down):
    """The faces in sel that a load pushing along `down` rests on: those facing against it, and of those the outermost, so an
    underside, a side face or a second member lower down is not caught."""
    return {"all": [sel, {"facing": against(down)}], "outermost": against(down)}

def shelf_bracket(P, lc, F):
    a, side = face(lc["wall"]); d = lc["down"]; top = plane(AX[d[-1]], "min" if d[0] != "-" else "max")
    where = {"all": [top, P.band(a, side, lc["at"] - 5, lc["at"] + 5)]} if "at" in lc else top
    return P.mounted(lc["wall"], lc), [{"force": vec(d, F), "where": where}]

def wall_hook(P, lc, F):
    a, side = face(lc["wall"]); at = lc.get("at", P.size[a] * 2 / 3); w = max(2.5, P.h)
    return P.mounted(lc["wall"], lc), [{"force": vec(lc["down"], F), "where": sits_on(P.band(a, side, at - w, at + w), lc["down"])}]

def cantilever_arm(P, lc, F):
    a, side = face(lc["wall"])
    return P.mounted(lc["wall"], lc), [{"force": vec(lc["down"], F), "where": sits_on(P.band(a, side, lc.get("from", P.size[a] / 4), lc.get("to", P.size[a])), lc["down"])}]

def pull_handle(P, lc, F):
    a, side = face(lc["base"]); b = P.longest(skip=(a,)); mid = (P.lo[b] + P.hi[b]) / 2; g = lc.get("grip", 0.2 * P.size[b]) / 2
    far = P.band(a, "min" if side == "max" else "max", 0, P.size[a] / 3)["box"]; grip = P.box(**{"xyz"[b]: (mid - g, mid + g)})["box"]
    box = {"box": {"min": np.maximum(far["min"], grip["min"]).tolist(), "max": np.minimum(far["max"], grip["max"]).tolist()}}
    return P.mounted(lc["base"], lc, "base"), [{"force": vec(lc.get("pull", ("+" if side == "min" else "-") + "xyz"[a]), F), "where": box}]

def tension_link(P, lc, F):
    a = AX[lc["axis"]] if "axis" in lc else P.longest(); bite = lc.get("bite", 0.1 * P.size[a])
    return [{"name": "held end", "type": "fixed", "where": surf(P.band(a, "min", 0, bite))}], [{"force": vec("+" + "xyz"[a], F), "where": surf(P.band(a, "max", 0, bite))}]

def clip(P, lc, F):
    a, side = face(lc["mouth"]); b = AX[lc["opens"]]; k = "xyz"[b]; s = lc.get("split", float(P.lo[b] + P.hi[b]) / 2); tip = P.band(a, side, 0, lc.get("depth", 0.15 * P.size[a]))
    return ([{"name": "held jaw", "type": "fixed", "where": surf(tip, P.box(**{k: (P.lo[b] - 1, s)}))}],
            [{"force": vec(("-" if lc.get("action", "open") == "close" else "+") + k, F), "where": surf(tip, P.box(**{k: (s, P.hi[b] + 1)}))}])

def foot(P, lc, F):
    a, side = face(lc["floor"])
    return [{"name": "floor", "type": "fixed", "where": plane(a, side)}], [{"force": vec(("-" if side == "min" else "+") + "xyz"[a], F), "where": plane(a, "max" if side == "min" else "min")}]

def lug(P, lc, F):
    return P.mounted(lc["base"], lc, "base"), [{"force": vec(lc["pull"], F), "where": P.hole(lc["pin"])[0]}]

def lever(P, lc, F):
    p = AX[lc["pivot"]]; a = P.longest(skip=(p,)); k = "xyz"[a]; n = lc.get("grip", 0.1 * P.size[a]); push = lc.get("push", "+" + "xyz"[3 - p - a])
    if "held" in lc: side = face(lc["held"])[1]; fix = surf(P.band(a, side, 0, lc.get("held_length", 0.25 * P.size[a]))); end = "max" if side == "min" else "min"
    else: fix, c = P.hole(lc["pivot"]); end = "max" if c[a] < (P.lo[a] + P.hi[a]) / 2 else "min"
    return [{"name": "hub", "type": "fixed", "where": fix}], [{"force": vec(push, F), "where": surf(P.band(a, end, 0, n))}]

def beam(P, lc, F):
    d = lc["down"]; a = AX[lc["span"]] if "span" in lc else P.longest(skip=(AX[d[-1]],)); seat = lc.get("seat", 0.1 * P.size[a]); at = lc.get("at", 0.5) * P.size[a]; w = max(2.5, P.h)
    return ([{"name": "end 1", "type": "fixed", "where": surf(P.band(a, "min", 0, seat))}, {"name": "end 2", "type": "fixed", "dofs": "".join(k for k in "xyz" if k != "xyz"[a]), "where": surf(P.band(a, "max", 0, seat))}],
            [{"force": vec(d, F), "where": surf(P.band(a, "min", at - w, at + w))}])

# name: (function, required parameters, optional parameters)
def j_hook(P, lc, F):
    """A hook hung on a round bar and pulled away from it. The bar bears on the inside of the bend over the arc facing
    the pull, held there as a screw would be (a curved seat cannot be a push-only plane). The pull goes on `grip`, a
    selector for where the cord or strap bears, or by default on the last `bite` mm of the part along the pull."""
    bar = lc["bar"]; d = lc["pull"]; a = AX[d[-1]]; s = -1.0 if d[0] == "-" else 1.0; ba = AX[bar["axis"]]; c = [0.0, 0.0, 0.0]; o = [i for i in range(3) if i != ba]
    for i, v in zip(o, bar["center"][-2:] if len(bar["center"]) == 2 else [bar["center"][i] for i in o]): c[i] = float(v)
    r = float(bar["radius"])
    # A bar thinner than the bend does not touch it where it was given: slide it against the pull until it does (issue 71).
    X = P.glo + (np.argwhere(P.solid) + 0.5) * P.g; w = [i for i in o if i != a][0]; u = X[:, w] - c[w]; ahead = -s * (X[:, a] - c[a]); hit = (np.abs(u) < r) & (ahead > 0)
    if not hit.any(): raise ValueError(f"j_hook: the bar does not touch the part. Pulled along {d}, it would bear on plastic on its {against(d)} side, and there is none within its width; the nearest plastic is {np.hypot(X[:, o[0]] - c[o[0]], X[:, o[1]] - c[o[1]]).min() - r:.1f} mm from its surface. Give the bar's own centre and radius.")
    t = float((ahead[hit] - np.sqrt(r * r - u[hit] ** 2)).min()) - P.g / 2
    if t > 0.8 * P.h: c[a] -= s * t
    near, far = c[a] - s * 0.85 * r, c[a] - s * (r + 2 * P.h)                    # the side of the bar away from the pull
    seat = {"all": [{"cylinder": {"axis": bar["axis"], "center": c, "radius": round(r + 0.8 * P.h, 2)}}, P.box(**{"xyz"[a]: (near, far)}), {"surface": True}]}
    grip = lc["grip"] if "grip" in lc else surf(P.band(a, "max" if s > 0 else "min", 0, float(lc.get("bite", max(3.0, 2 * P.h)))))
    return [{"name": "bar", "type": "fixed", "where": seat}], [{"name": "pull", "force": vec(d, F), "where": grip}]

def over_edge_hook(P, lc, F):
    """A hook that hangs over the edge of a panel (a shower screen, a door, a shelf): a slot sits over the edge and a
    cradle hangs to one side. The panel can only push: up on the closed end of the slot (`seat`, the coordinate along
    `down`) and outwards on each slot face (`panel`, the two coordinates along `across`). A patch on the seat stops
    it sliding along the edge. The load sits on the cradle between the two `cradle` coordinates along `across`;
    `"tug": 45` turns it that many degrees away from the panel, which is often the governing case."""
    d = lc["down"]; da = AX[d[-1]]; s = -1.0 if d[0] == "-" else 1.0; ax = AX[lc["across"]]; a0, a1 = sorted(float(v) for v in lc["panel"]); seat = float(lc["seat"]); third = "xyz"[3 - da - ax]
    slot = P.box(**{"xyz"[ax]: (a0 - 0.01, a1 + 0.01)})["box"]; deep = P.box(**{"xyz"[da]: (seat, P.hi[da] + 1.0 if s > 0 else P.lo[da] - 1.0)})["box"]
    edge = {"plane": {"axis": "xyz"[da], "at": seat}, "box": slot, "surface": True}
    sup = [{"name": "panel edge", "type": "push_only", "pushes": against(d), "where": edge},
           {"name": "panel face 1", "type": "push_only", "pushes": "-" + lc["across"], "where": {"plane": {"axis": lc["across"], "at": a0}, "box": deep, "surface": True}},
           {"name": "panel face 2", "type": "push_only", "pushes": "+" + lc["across"], "where": {"plane": {"axis": lc["across"], "at": a1}, "box": deep, "surface": True}},
           {"name": "along the edge", "type": "fixed", "dofs": third, "exclude": False, "where": edge}]   # only stops it sliding along the edge: no rigid patch to hide
    c0, c1 = sorted(float(v) for v in lc["cradle"]); t = math.radians(float(lc.get("tug", 0.0))); out = 1.0 if 0.5 * (c0 + c1) > 0.5 * (a0 + a1) else -1.0
    f = [0.0, 0.0, 0.0]; f[da] = s * F * math.cos(t); f[ax] = out * F * math.sin(t)
    return sup, [{"name": "load on the cradle", "force": [round(v, 6) for v in f], "where": sits_on(P.box(**{"xyz"[ax]: (c0, c1)}), d)}]

CASES = {"shelf_bracket": (shelf_bracket, ["wall", "down"], ["at", "fixing"]), "wall_hook": (wall_hook, ["wall", "down"], ["at", "fixing"]),
         "cantilever_arm": (cantilever_arm, ["wall", "down"], ["from", "to", "fixing"]), "pull_handle": (pull_handle, ["base"], ["grip", "pull", "fixing"]),
         "tension_link": (tension_link, [], ["axis", "bite"]), "clip": (clip, ["mouth", "opens"], ["action", "depth", "split"]),
         "foot": (foot, ["floor"], []), "lug": (lug, ["base", "pin", "pull"], ["fixing"]),
         "lever": (lever, ["pivot"], ["held", "held_length", "grip", "push"]), "beam": (beam, ["down"], ["span", "seat", "at"]),
         "j_hook": (j_hook, ["bar", "pull"], ["grip", "bite"]), "over_edge_hook": (over_edge_hook, ["down", "across", "panel", "seat", "cradle"], ["tug"])}

def expand(case, base="."):
    """The case with its load_case written out as supports and loads (put ahead of any the case already lists)."""
    if "load_case" not in case: return case
    lc = case["load_case"]; kind = lc.get("type")
    if kind not in CASES: raise ValueError(f"unknown load_case type {kind!r}; choose from {sorted(CASES)}")
    fn, need, opt = CASES[kind]; keys = set(lc) - {"type", "force"}
    if set(need) - keys or keys - set(need) - set(opt): raise ValueError(f"load_case {kind}: needs {need}, optional {opt + ['force']}; got {sorted(keys)}")
    lc = {k: word(v, WORDS[k], f"load_case {kind}, {k}") if k in WORDS else v for k, v in lc.items()}
    for k, known in NESTED.items():
        if isinstance(lc.get(k), dict):
            for q in lc[k]:
                if q not in known: near = difflib.get_close_matches(q, known, 1); raise ValueError(f"unknown key {q!r} in load_case {kind}, {k}" + (f": did you mean {near[0]!r}?" if near else "") + f" Known keys: {list(known)}.")
            if set(known) - set(lc[k]): raise ValueError(f"load_case {kind}, {k}: needs {list(known)}; got {sorted(lc[k])}")
            lc[k] = {q: word(v, WORDS[q], f"load_case {kind}, {k}, {q}") if q in WORDS else v for q, v in lc[k].items()}
    sup, loads = fn(Part(case, base), lc, float(lc.get("force", 100.0))); out = {k: v for k, v in case.items() if k != "load_case"}
    out["supports"] = sup + case.get("supports", []); out["loads"] = loads + case.get("loads", [])
    if kind == "foot": out.setdefault("buckling", True)
    return out
