"""Compare matching orientations. Prefer a measured shift at the same grid size,
then a measured spread. Without either, leave grid-dependent metrics unjudged."""
import hashlib
from pathlib import Path
import json
import numpy as np

# Metric, label, preferred direction and fallback tolerance. Grid metrics require measured noise.
METRICS = [("mass_g", "mass, g", -1, 0.25), ("first_failure_N", "first failure, N", 1, 0.10), ("weakest_spot_N", "weakest spot, N", 1, 0.10), ("smooth_score_N", "smooth score, N", 1, 0.10),
           ("sag_mm", "sag, mm", -1, 0.10), ("strength_to_weight_N_per_g", "strength/weight, N/g", 1, 0.20), ("buckling_N", "buckling, N", 1, 0.10),
           ("print_time_min", "print time, min", -1, 0.01), ("support_mass_g", "supports, g", -1, 0.01)]             # the last two come from the slicer, not the grid
DEFAULT = {k: d for k, _, _, d in METRICS}

def metrics(r):
    m = dict(mass_g=r["mass_g"], first_failure_N=r["strength"]["median"]["first_failure_N"], weakest_spot_N=r.get("weakest_spot_N"), smooth_score_N=r["smooth_score_N"],
             sag_mm=r.get("sag_mm", r.get("deflection_mm_at_applied_load")), strength_to_weight_N_per_g=r["strength_to_weight_N_per_g"], buckling_N=r.get("buckling_N"),
             print_time_min=r.get("print_time_min"), support_mass_g=r.get("support_mass_g"))
    return {k: v for k, v in m.items() if isinstance(v, (int, float)) and v == v}      # an older file can hold a nan mass

def spread(fine, coarse, *more):
    """How far each metric moves between runs of one case, as a share of its size: largest less smallest over their mean.
    Two runs at two grid sizes, or one run and the same grid moved to other places."""
    ms = [metrics(r) for r in (fine, coarse) + more]
    def one(k): v = [m[k] for m in ms]; return round((max(v) - min(v)) / max((abs(max(v)) + abs(min(v))) / 2, 1e-12), 3)
    return dict(h_mm=[fine["grid_mm"], coarse["grid_mm"]], **{k: one(k) for k in ms[0] if all(k in m for m in ms)})

def _inputs(path, case):
    """Fingerprint the case and source files, including parts and load-case overrides."""
    files = {Path(path): "case"}
    def collect(item):
        for key in ("mesh", "gcode"):
            if item.get(key):
                files[Path(path).parent / item[key]] = key
        for key in ("parts", "load_cases"):
            for child in item.get(key, []):
                collect(child)
    collect(case)
    digest = hashlib.sha256()
    for source in sorted(files):
        try:
            with source.open("rb") as stream:
                content = hashlib.sha256()
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    content.update(chunk)
                digest.update(content.digest())
        except FileNotFoundError as exc:
            raise ValueError(f"{files[source]} not found: {source} (paths are relative to the case file)") from exc
        except OSError as exc:
            raise ValueError(f"Cannot read comparison input {source}: {exc.strerror}") from exc
    return digest.hexdigest()


def results(path, log=print, shift=False):
    """Read saved results directly, or run a case when its inputs have changed."""
    path = Path(path).absolute()
    try:
        case = json.loads(path.read_text())
    except OSError as exc:
        raise ValueError(f"Cannot read {path}: {exc.strerror}") from exc
    if isinstance(case, list):
        return case
    from . import cli
    out = path.parent / "results" / path.stem
    result = out / "results.json"
    stamp = out / "inputs.sha256"
    digest = _inputs(path, case)
    def signature():
        # An explicit run into this directory can replace results without updating the stamp.
        return digest + ":" + hashlib.sha256(result.read_bytes()).hexdigest()

    if result.exists() and stamp.exists() and stamp.read_text() == signature():
        rows = json.loads(result.read_text())
        if not shift or all("grid_shift" in r or "grid_spread" in r for r in rows):
            return rows
    if log:
        log(f"running {path}" + (" with --grid-shift" if shift else ""))
    stamp.unlink(missing_ok=True)
    cli.call(["run", str(path), "--out", str(out), "--quiet", "--no-summary"]
             + (["--grid-shift"] if shift else []))
    stamp.write_text(signature())
    return json.loads(result.read_text())

def folder(path):
    """Where the results of a case or a results.json are kept."""
    path = Path(path).absolute()
    return path.parent if path.name == "results.json" or isinstance(json.loads(path.read_text()), list) else path.parent / "results" / path.stem

def views(a, b, A, B, out, text=""):
    """Write compare_build_<axis>.html into `out` for every orientation both runs share and both saved a 3D view of: A and B
    side by side with one camera (view3d.compare). With several load cases each side shows its governing one.
    Returns the paths written and, for each orientation left out, why."""
    from . import view3d
    da, db = folder(a), folder(b); B = {r["build_axis"]: r for r in B}; made, missed = [], []
    tables = {l.split()[1]: t for t in text.split("\n\n") for l in t.splitlines() if l.startswith("build ")}   # the setup lines stand above the "build" line
    for ra in A:
        ax = ra["build_axis"]; rb = B.get(ax)
        if rb is None: continue
        page = lambda d, r: d / r.get("governing_load_case", "") / f"view_build_{ax}.html"
        pa, pb = page(da, ra), page(db, rb); gone = [str(q) for q in (pa, pb) if not q.exists()]
        if gone: missed.append(f"build {ax}: no 3D view at {' or '.join(gone)}. Run that case again to get one."); continue
        name = lambda k, d, r: f"{k} = {d.name}" + (f", load case {r['governing_load_case']}" if "governing_load_case" in r else "")
        Path(out).mkdir(parents=True, exist_ok=True)
        made.append(view3d.compare(pa, pb, str(Path(out) / f"compare_build_{ax}.html"), f"{name('A', da, ra)} against {name('B', db, rb)}, build {ax}", tables.get(ax, "")))
    return made, missed

SLICED_MASS = 0.005                                                           # a slicer's own rounding of filament used

def _spot(a, b, h):
    """Has the hot spot moved? B's top spot against every spot of A that is as good as its top one (a symmetric part
    has twins, and which twin comes first is chance). Returns (same place, distance, A's matching spot)."""
    top = b[0]; cands = [q for q in a if q.get("share_of_peak", 1.0) >= 0.95 and q["kind"] == top["kind"]] or a[:1]
    d, q = min(((float(np.linalg.norm(np.subtract(q["at_mm"], top["at_mm"]))), q) for q in cands), key=lambda t: t[0])
    return d < max(5.0, 4 * h) and q["kind"] == top["kind"], d, q

HELD, LOADS = ("fixed", "push_only", "spring"), ("force", "displacement")      # the kinds of group that make up the setup; keep regions and modifiers are not part of it
CELLS, SHARE, SIZE = 2.0, 0.05, 2.0                                            # when a patch counts as moved or resized: see _groups

def _way(d, least):
    """A shift in words, without the axes that hardly move."""
    return ", ".join(f"{v:+.0f} mm in {a}" if abs(v) >= 10 else f"{v:+.1f} mm in {a}" for v, a in zip(d, "xyz") if abs(v) >= min(least, 0.5 * float(np.abs(d).max())))

def _seat(q, R=np.eye(3), t=0.0):
    """A support or load as it would read with its mesh turned by R (quarter turns only) and moved by t. None if an older
    file lacks what this needs."""
    try: box, at = np.sort(np.array(q["box_mm"], float) @ R.T, 0) + t, R @ np.array(q["centre_mm"], float) + t
    except (KeyError, TypeError, ValueError): return None
    to = [int(np.argmax(np.abs(R[:, i]))) for i in range(3)]; flip = [R[to[i], i] < 0 for i in range(3)]; ax = lambda c: "xyz"[to["xyz".index(c)]]; other = {"min": "max", "max": "min", "+": "-", "-": "+"}
    vec = q.get("force_N") or q.get("displacement_mm")
    if vec is None and q["kind"] in LOADS: return None
    free = {"xyz"[to[i]] for i, v in enumerate(vec or []) if v is None}; p = q.get("pushes"); k = q.get("k_N_per_mm")
    return dict(name=q.get("name", "?"), kind=q.get("kind"), box=box, at=at, area=q.get("area_mm2"), vec=None if vec is None else R @ np.array([v or 0.0 for v in vec]), free=free,
                faces={f"{ax(f[0])} {other[f[2:]] if flip['xyz'.index(f[0])] else f[2:]}" for f in q.get("on_faces", [])}, holds="".join(sorted(map(ax, q["holds"]))) if "holds" in q else None,
                pushes=p and (other[p[0]] if flip["xyz".index(p[1])] else p[0]) + ax(p[1]), k=None if k is None else np.abs(R) @ np.array(k, float))

def _slid(a, b):
    """How far patch b sits from a as a whole. Along an axis where one edge stays put, or the two go opposite ways, the patch
    grew with the part (a thicker plate round a screw, a wider wall face) and has not moved."""
    lo, hi = b["box"] - a["box"]; return np.where(lo * hi > 0, np.sign(lo) * np.minimum(np.abs(lo), np.abs(hi)), 0.0)

def _pair(A, B, near):
    """Which patch of B stands for which of A: by place, since names get swapped and changed. Name and kind only settle ties,
    except that two different kinds must be in the same place to be the same support."""
    way = lambda q: 0.0 if q["vec"] is None else q["vec"] / max(float(np.linalg.norm(q["vec"])), 1e-12)
    tie = lambda a, b: (a["name"] != b["name"]) + 2 * ((a["holds"], a["pushes"]) != (b["holds"], b["pushes"])) + 2 * float(np.linalg.norm(way(a) - way(b)))
    c = sorted((float(np.linalg.norm(a["at"] - b["at"])) + 1e-3 * near * tie(a, b) + (near if a["kind"] != b["kind"] else 0.0), i, j)
               for i, a in enumerate(A) for j, b in enumerate(B) if a["kind"] == b["kind"] or np.linalg.norm(_slid(a, b)) <= near)
    ia, jb, out = set(), set(), []
    for _, i, j in c:
        if i not in ia and j not in jb: ia.add(i); jb.add(j); out.append((A[i], B[j]))
    return out, [a for i, a in enumerate(A) if i not in ia], [b for j, b in enumerate(B) if j not in jb]

def _groups(ga, gb, R, t, h, gap, which="both"):
    """The supports and loads of one run held against the other's, with A turned by R and moved by t: (score, what does not
    match, what is worth a mention). Lower scores fit better, and are how the turn and the shift are chosen.

    How far is moved: more than CELLS grid cells, which moving the grid never does (over the 17 example case files, four grid
    places, two grid sizes, a load's centre wanders 1.1 cells at most), and more than SHARE of the way from support to load:
    5% on the lever is about 15% on the sag of an arm, the size of the grid's own noise. In between it is only mentioned.
    Resized: SIZE times the area with a side changed by more than CELLS and a half. Both, because a thin band can gain or lose
    a row of nodes, up to 3.3 times its area, with its sides one cell different."""
    warn, minor = [], []; score = 0.0
    call = lambda word, q: q["name"] if q["name"].startswith(word + " ") else f"{word} '{q['name']}'"
    get = lambda G, kinds, *m: [_seat(q, *m) for q in G if q.get("kind") in kinds]
    if not all("kind" in q for q in ga + gb): return None
    SA, SB, LA, LB = get(ga, HELD, R, t), get(gb, HELD), get(ga, LOADS, R, t), get(gb, LOADS)
    if None in SA + SB + LA + LB or not (SA and SB and LA and LB): return None
    reach = max(float(np.linalg.norm(q["at"] - s["at"])) for q in LA for s in SA); grid = CELLS * h; big = max(grid, SHARE * reach)
    def size(a, b, n):
        if not a["area"] or not b["area"]: return
        x = b["area"] / a["area"]; side = float(np.abs(np.ptp(b["box"], 0) - np.ptp(a["box"], 0)).max())
        if side > (CELLS + 0.5) * h and not 1 / SIZE < x < SIZE: warn.append(f"{n} covers {a['area']:g} mm2 in A and {b['area']:g} mm2 in B")
    pairs, gone, new = _pair(SA, SB, big)
    for q, w in [(q, "A") for q in gone] + [(q, "B") for q in new]: warn.append(f"{call('support', q)} ({q['kind']}) is only in {w}"); score += 1.01
    for a, b in pairs:
        n = call("support", a); d = _slid(a, b); far = float(np.linalg.norm(d))
        if far > grid: (warn if far > big else minor).append(f"{n} has moved {_way(d, grid)}"); score += 1.01 * (far > big)   # a tie goes to the frame where the supports agree: a longer arm then reads as a load further out
        if a["kind"] != b["kind"]: warn.append(f"{n} is {a['kind']} in A and {b['kind']} in B"); score += 1
        elif a["holds"] and b["holds"] and a["holds"] != b["holds"]: warn.append(f"{n} holds {a['holds']} in A and {b['holds']} in B")
        elif a["pushes"] and b["pushes"] and a["pushes"] != b["pushes"]: warn.append(f"{n} pushes {a['pushes']} in A and {b['pushes']} in B"); score += 1
        elif a["k"] is not None and b["k"] is not None and (np.abs(a["k"] - b["k"]) > 0.01 * np.abs(a["k"]).max()).any(): warn.append(f"{n} is a spring of {a['k'].tolist()} N/mm in A and {b['k'].tolist()} in B")
        if "push_only" not in (a["kind"], b["kind"]): size(a, b, n)            # a wall or a panel bears on whatever face the part has
    if which == "supports": return score, warn, minor
    pairs, gone, new = _pair(LA, LB, big); ca, cb = (np.mean([q["at"] for q in S], 0) for S in (SA, SB)); size_of = []
    for q, w in [(q, "A") for q in gone] + [(q, "B") for q in new]: warn.append(f"{call('load', q)} ({q['vec'].tolist()} {'N' if q['kind'] == 'force' else 'mm'}) is only in {w}"); score += 1
    for a, b in pairs:
        n = call("load", a); unit = "N" if a["kind"] == "force" else "mm"; la, lb = float(np.linalg.norm(a["vec"])), float(np.linalg.norm(b["vec"])); show = lambda v: [round(float(x), 2) + 0.0 for x in v]
        if a["kind"] != b["kind"]: warn.append(f"{n} is a {a['kind']} in A and a {b['kind']} in B"); score += 1; continue
        if a["free"] != b["free"]: warn.append(f"{n} leaves {''.join(sorted(a['free'])) or 'no direction'} free in A and {''.join(sorted(b['free'])) or 'none'} in B")
        if la > 0 and lb > 0 and np.linalg.norm(a["vec"] / la - b["vec"] / lb) > 0.0175: warn.append(f"{n} acts another way: {show(a['vec'])} {unit} in A, {show(b['vec'])} {unit} in B"); score += 1   # one degree
        size_of.append((n, la, lb, unit)); u = a["vec"] / la if la > 0 else np.zeros(3); d = b["at"] - a["at"]; along = float(d @ u); across = float(np.linalg.norm(d - along * u))
        arm = [float(np.linalg.norm((p - c) - ((p - c) @ u) * u)) for p, c in ((a["at"], ca), (b["at"], cb))]; w = "xyz"[int(np.argmax(np.abs(u)))]; face = [sorted(f for f in q["faces"] if f[0] == w) for q in (a, b)]
        ahead = [float((p - c) @ u) for p, c in ((a["at"], ca), (b["at"], cb))]
        if across > grid:                                                    # off the line it acts on: another lever
            (warn if across > big else minor).append(f"{n} has moved {_way(d, grid)}" + (f", so its lever about the supports is {arm[1]:.0f} mm against {arm[0]:.0f} mm" if abs(arm[1] - arm[0]) > grid else "") + " (expected if the arm was made longer or shorter)"); score += across > big
        elif min(abs(ahead[0]), abs(ahead[1])) > grid and ahead[0] * ahead[1] < 0: warn.append(f"{n} has moved {_way(d, grid)}, across to the other side of the supports"); score += 1
        elif abs(along) > grid and face[0] != face[1]: warn.append(f"{n} has moved {_way(d, grid)} and is on another face ({' and '.join(face[0]) or 'no outer face'} in A, {' and '.join(face[1]) or 'no outer face'} in B)"); score += 1
        elif abs(along) > big: minor.append(f"{n} sits {_way(d, grid)}, along the line it acts on, so its lever is the same")   # a thicker shelf lifts its load
        size(a, b, n)
    r = [lb / la for _, la, lb, _ in size_of if la > 0]; said = ", ".join(f"{n}: {la:g} to {lb:g} {u}" for n, la, lb, u in size_of)
    if any((la > 0) != (lb > 0) for _, la, lb, _ in size_of) or r and max(r) > 1.01 * min(r): warn.append(f"the loads are shared out another way: {said}")
    elif r and abs(r[0] - 1) > 0.01:
        if gap: warn.append(f"{said}, and the contact has a gap to close, so neither run can be scaled to the other: solve both at one load")
        else: minor.append(f"{said} (sag below is scaled to A's load)")
    return score, warn, minor

def _turns():
    """The quarter and half turns about one axis: (words, matrix)."""
    for a in range(3):
        for n, (c, s) in enumerate([(0, 1), (-1, 0), (0, -1)]):
            i, j = (a + 1) % 3, (a + 2) % 3; R = np.zeros((3, 3)); R[a, a] = 1; R[i, i] = R[j, j] = c; R[j, i] = s; R[i, j] = -s; yield f"turned {(90, 180, -90)[n]} degrees about {'xyz'[a]}", R

def _patches(a, b, which):
    """Supports and loads of two runs, wherever B's mesh happens to sit: (what does not match, what is worth a mention), or
    None when a file does not say where they are. Patches are saved in mesh coordinates, so a design exported from another
    origin, or turned, moves all of them at once and is still the same setup. The mesh bounds say whether that happened."""
    ga, gb = a.get("groups"), b.get("groups"); h = max(a["grid_mm"], b["grid_mm"]); gap = a.get("scaling_warning") or b.get("scaling_warning"); I = np.eye(3); none = np.zeros(3); ax = a["build_axis"]
    try: Ba, Bb = (np.array(r["mesh"]["bounds"], float).reshape(2, 3) for r in (a, b))
    except (KeyError, TypeError, ValueError): Ba = Bb = None
    first = _groups(ga, gb, I, none, h, gap, which) if ga and gb else None
    if first is None: return None
    if not first[1] or Ba is None: return first[1:]
    def fit(R):
        """The shift that explains most: none, the mesh's own, or that of one support or load if the mesh moved about as far."""
        ends = Bb - np.sort(Ba @ R.T, 0); lo, hi = ends.min(0) - CELLS * h, ends.max(0) + CELLS * h
        ts = [none, *ends] + [t for p in ga for q in gb if p["kind"] == q["kind"] and p["kind"] in HELD + LOADS for t in [_seat(q)["at"] - _seat(p, R)["at"]] if (t >= lo).all() and (t <= hi).all()]
        got = [(_groups(ga, gb, R, t, h, gap, which), t) for t in ts]; k = min(range(len(ts)), key=lambda i: (round(got[i][0][0], 2), len(got[i][0][1]), i)); return got[k]
    size = lambda R: float(np.abs(np.abs(R) @ (Ba[1] - Ba[0]) - (Bb[1] - Bb[0])).sum()); place = lambda R: float(np.abs(np.sort(Ba @ R.T, 0) - Bb).sum())
    best, t = (first, none) if place(I) < 0.01 else fit(I); turn, R, maybe = "", I, ""      # the same bounds: the mesh has not moved, so a patch that has is a changed setup
    for words, Q in _turns():
        g, s = fit(Q)
        if size(Q) < 0.5 * size(I) or size(Q) <= size(I) + 1e-6 and place(Q) < 0.1 * place(I):    # the bounds show this turn
            if len(g[1]) < len(best[1]) or not turn and size(Q) < 0.1 * size(I): best, t, turn, R = g, s, words, Q
        elif not g[1] and not maybe and len(best[1]) > 1: maybe = words                          # they cannot show it, but it would explain everything
    warn, minor = list(best[1]), list(best[2]); up = R[:, "xyz".index(ax)] if ax in ("x", "y", "z") else None
    if turn: minor.insert(0, f"B's mesh is {turn}, and its supports and loads with it")
    elif np.linalg.norm(t) > CELLS * h: minor.insert(0, f"B's mesh sits {_way(t, CELLS * h)}, and its supports and loads with it")
    if maybe and warn and not turn: warn.append(f"all of this fits if B's mesh was {maybe}, which its bounds cannot show")
    if up is not None and up["xyz".index(ax)] == 0: warn.insert(0, f"B's mesh is {turn}, so build {ax} stands the part another way up: A's build {ax} is B's build {'xyz'[int(np.argmax(np.abs(up)))]}")
    return warn, minor

def setup(a, b):
    """What differs between two runs of one orientation besides the shape, as lines to go above their table (issue 123):
    what changed, which is often the point, then a warning for a difference in how the part is held or loaded, since the
    verdicts then answer two questions. Whatever an older file does not record is left out."""
    new, warn = [], []; pick = lambda v: ", ".join(map(str, v)); measured = any("gcode" in r and "parts" not in r for r in (a, b)); pa, pb = a.get("print") or {}, b.get("print") or {}
    for k in ("walls", "line", "top", "bottom", "layer", "infill"):
        if k in pa and k in pb and abs(pa[k] - pb[k]) > (0.03 if k == "infill" and measured else 1e-6): new.append(f"{k} {pa[k]:g} to {pb[k]:g}" + (" as measured in the G-code" if k == "infill" and measured else ""))   # a sliced run records the fill it found, which follows the shape a little
    if pa.get("infill") == pb.get("infill") and pa.get("infill_E") != pb.get("infill_E") and "infill_E" in pa and "infill_E" in pb: new.append(f"infill_E {pa['infill_E']:g} to {pb['infill_E']:g}")
    if a.get("material") != b.get("material") and a.get("material") and b.get("material"): new.append(f"material {a['material']} to {b['material']}")
    if a.get("mass_source") != b.get("mass_source") and a.get("mass_source") and b.get("mass_source"): new.append(" and ".join(f"{n} is {'sliced' if r['mass_source'] == 'gcode' else 'on the wall and infill estimate'}" for n, r in (("A", a), ("B", b))))
    qa, qb = a.get("parts") or {}, b.get("parts") or {}
    if qa and qb:
        if set(qb) - set(qa): new.append("part added: " + pick(k for k in qb if k not in qa))
        if set(qa) - set(qb): new.append("part removed: " + pick(k for k in qa if k not in qb))
        for k in qa:
            for f, w in (("material", "material"), ("build_axis", "built along"), ("fixture", "fixture")):
                if k in qb and qa[k].get(f) != qb[k].get(f): new.append(f"{k}: {w} {qa[k].get(f, 'no')} to {qb[k].get(f, 'no')}")
    elif qa or qb: new.append(" and ".join(f"{n} is {f'{len(q)} parts ({pick(q)})' if q else 'one part'}" for n, q in (("A", qa), ("B", qb))))
    ma, mb = ({q.get("name", "?"): (q.get("print"), q.get("part")) for q in r.get("modifiers") or []} for r in (a, b))
    new += [f"modifier {'added' if k in mb else 'removed'}: {k}" for k in [*ma, *mb] if (k in ma) != (k in mb)] + [f"modifier {k}: {ma[k][0]} to {mb[k][0]}" for k in ma if k in mb and ma[k] != mb[k]]
    la, lb = a.get("load_cases") or {}, b.get("load_cases") or {}; va, vb = a.get("governing_load_case"), b.get("governing_load_case"); which = "both"
    if la and lb:                                                            # several load cases: the table is the governing one's
        for k in [*la, *(k for k in lb if k not in la)]:
            if (k in la) != (k in lb): warn.append(f"load case '{k}' is only in {'A' if k in la else 'B'}")
            elif k != va or va != vb:
                x, y = la[k].get("applied_load_N"), lb[k].get("applied_load_N")
                if x and y and abs(y / x - 1) > 0.01: new.append(f"load case '{k}' {x:g} to {y:g} N")
        if va != vb: warn.append(f"load case '{va}' governs A and '{vb}' governs B, so each column is for its own load: compare each case's load_factor instead"); which = "supports"
    elif la or lb: new.append(" and ".join(f"{n} has {f'{len(q)} load cases ({v} governs)' if q else 'one load case'}" for n, q, v in (("A", la, va), ("B", lb, vb))))
    got = _patches(a, b, which); warn += got[0] if got else []; new += got[1] if got else []
    return ([] if got else ["note: supports and loads not checked, since one of the files does not say where they sit."]) + (["What changed from A to B: " + "; ".join(new) + "."] if new else []) + (["WARNING: A and B are not held and loaded the same way, so the verdicts below may be about that and not the design:"] + ["  - " + q for q in warn] if warn else [])

def compare(A, B):
    """A, B: lists of per-orientation results. Returns the text."""
    out = []; B = {r["build_axis"]: r for r in B}
    for a in A:
        b = B.get(a["build_axis"])
        if b is None: continue
        ma, mb = metrics(a), metrics(b)
        same_h = a["grid_mm"] == b["grid_mm"]
        gap = a.get("scaling_warning") or b.get("scaling_warning")
        if not gap:
            mb["sag_mm"] *= a["applied_load_N"] / max(b["applied_load_N"], 1e-12)
        shift = {k: max(a.get("grid_shift", {}).get(k, 0), b.get("grid_shift", {}).get(k, 0)) for k in {**a.get("grid_shift", {}), **b.get("grid_shift", {})} if k != "h_mm"} if same_h else {}
        ga, gb = a.get("grid_spread", {}), b.get("grid_spread", {}); sliced = [r.get("mass_source", "gcode" if "gcode" in r else "grid") == "gcode" for r in (a, b)]
        va, vb = a.get("mesh", {}).get("volume_cm3"), b.get("mesh", {}).get("volume_cm3"); notes = []
        rows = [("build " + a["build_axis"], "A", "B", "change", "noise", "verdict")]; better = {"A": [], "B": [], "same": []}; lighter = None; unjudged = []
        for k, label, sign, dflt in METRICS:
            if k not in ma or k not in mb: continue
            noise = shift[k] if k in shift else max(ga.get(k, 0), gb.get(k, 0)) if k in ga or k in gb else dflt; ch = (mb[k] - ma[k]) / max(abs(ma[k]), 1e-12); verdict = None
            if gap and k in ("first_failure_N", "weakest_spot_N", "smooth_score_N", "strength_to_weight_N_per_g", "buckling_N"):
                verdict, who = "not judged: extrapolation across a gap", "same"
            if gap and k == "sag_mm" and a["applied_load_N"] != b["applied_load_N"]:
                verdict, who = "not judged: use the same load for gap contact", "same"
            if k == "mass_g":
                if all(sliced): noise = SLICED_MASS
                elif any(sliced): verdict = "not judged: one mass is from G-code, the other from the grid"; who = "same"
                elif same_h and va and vb and abs(vb - va) > 5e-4 * va and (vb - va) * ch > 0:          # same grid: the sign is reliable, and the CAD volume confirms it
                    who = "B" if ch < 0 else "A"; verdict = f"{who} lighter (CAD volume {(vb - va) / va:+.1%}; the sign is reliable, the size is not)"
            if k == "strength_to_weight_N_per_g" and all(sliced): noise = max(shift.get("first_failure_N", 0), ga.get("first_failure_N", 0), gb.get("first_failure_N", 0)) or DEFAULT["first_failure_N"]
            measured = k in shift or k in ga or k in gb or k in ("print_time_min", "support_mass_g") or (k == "mass_g" and all(sliced))
            if verdict is None and not measured: who = "same"; verdict = "not judged: noise not measured"; unjudged.append(label.split(",")[0])   # a default floor has said "better" on a change inside this part's real noise (issue 73)
            if verdict is None: who = "same" if abs(ch) <= noise else "B" if ch * sign > 0 else "A"; verdict = "within grid noise" if who == "same" else who + " better"
            if k == "mass_g" and who != "same": lighter = who
            if not verdict.startswith("not judged"):
                better[who].append(label.split(",")[0])
            rows.append((label, f"{ma[k]:g}", f"{mb[k]:g}", f"{ch:+.1%}", "—" if verdict.startswith("not judged") else f"{noise:.1%}" if noise < 0.01 else f"{noise:.0%}", verdict))
        out += setup(a, b)
        if "mass_g" not in ma or "mass_g" not in mb: out.append("note: mass not compared, since " + " and ".join(n for n, q in (("A", ma), ("B", mb)) if "mass_g" not in q) + " has no density. Add \"rho\" (g/cm3) to the material and run it again.")
        w = [max(len(r[i]) for r in rows) for i in range(6)]; out += ["  ".join(c.ljust(w[i]) for i, c in enumerate(r)).rstrip() for r in rows]
        ha, hb = a.get("hot_spots"), b.get("hot_spots")
        if ha and hb:
            same, d, q = _spot(ha, hb, a["grid_mm"]); out.append(f"hot spot: A {q['at_mm']} {q['kind']}, B {hb[0]['at_mm']} {hb[0]['kind']}: " + ("same place" if same else f"moved {d:.0f} mm"))
        if not same_h: out.append(f"WARNING: grids differ ({a['grid_mm']} and {b['grid_mm']} mm), so these differences are not design differences. Rerun at one h.")
        blind = sorted(set(a.get("unresolved_print_settings", [])) | set(b.get("unresolved_print_settings", [])))
        if blind and any(a.get("print", {}).get(k) != b.get("print", {}).get(k) for k in blind): out.append(f"WARNING: the runs differ in {', '.join(blind)}, which are thinner than one grid cell here, so the grid cannot show that change. Use \"slice\": true.")
        if a.get("needs_supports") != b.get("needs_supports") and "needs_supports" in a and "needs_supports" in b: out.append(f"note: {'A' if a['needs_supports'] else 'B'} needs supports in this orientation and the other does not.")
        sa, sb = a.get("material_source"), b.get("material_source")
        if sa != sb: out.append(f"WARNING: the two runs used different material figures ({sa} and {sb}).")
        src = "noise: measured grid_shift (same grid size, grid moved by quarter cells)" if shift else "noise: measured grid_spread" if ga or gb else "noise: not measured"
        if unjudged: out.append(f"Not judged ({', '.join(unjudged)}): neither run measured its grid noise, so a difference cannot be told from where the grid happened to fall. Run A again with --grid-shift, or give compare the two case files.")
        if gap:
            out.append("WARNING: " + gap)
        out += [f"note: {n} {r['large_deflection']}" for n, r in (("A", a), ("B", b)) if "large_deflection" in r]   # said, not withheld: a frame shaped like the strut bracket is 7% out at 40 degrees, and its brace is worth 45% (issue 122)
        incomplete = any("not judged" in row[-1] for row in rows)
        say = "; ".join(f"{who} is better on {', '.join(better[who])}" for who in ("A", "B") if better[who])
        if not say:
            say = "Inconclusive: some metrics could not be judged" if incomplete else "No clear improvement"
        elif incomplete:
            say += ". Other metrics are inconclusive"
        strong = [k for k in ("first failure", "smooth score") if k in better["A" if lighter == "B" else "B"]] if lighter else []
        if lighter and not strong and "first failure" in better["same"]: say += f". {lighter} is lighter with strength within noise: {lighter} is better per gram"
        out.append(f"{say}{'; ' + ', '.join(better['same']) + ' within grid noise' if better['same'] else ''} ({src}).\n")
    return "\n".join(out) if out else "no build orientation in common"
