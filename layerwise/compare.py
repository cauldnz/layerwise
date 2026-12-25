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
    return {k: v for k, v in m.items() if isinstance(v, (int, float))}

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
    tables = {t.split()[1]: t for t in text.split("\n\n") if t.startswith("build ")}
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
        out += [f"note: {n} {r['large_deflection']}" for n, r in (("A", a), ("B", b)) if "large_deflection" in r]   # said, not withheld: a frame shaped like the strut bracket is 7% out at 40 degrees, and its brace is worth 38% (issue 122)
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
