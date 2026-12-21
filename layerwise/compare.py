"""Compare two designs under the same load case, build orientation by build orientation, and say which differences
are larger than grid noise. Two designs on one grid size share most of their grid error, so the noise used is, in order:
`grid_shift` from either results file (the same case rerun at the same h with the grid moved a quarter of a cell,
`layerwise run --grid-shift`) when both runs share h; else `grid_spread` (the case at two grid sizes, `--grid-spread`);
else DEFAULT. Mass is special. From G-code it is exact. From the grid its size is noisy but the CAD volume is exact,
so on one grid size a mass change is judged by the sign of the volume change."""
import json, os, numpy as np

# metric, label, +1 if higher is better, default noise. The defaults are the example L-bracket's largest spread over its three build orientations
# between 1.0 and 1.25 mm grids, rounded up (validation/README.md); buckling was not measured and is assumed.
METRICS = [("mass_g", "mass, g", -1, 0.25), ("first_failure_N", "first failure, N", 1, 0.10), ("weakest_spot_N", "weakest spot, N", 1, 0.10), ("smooth_score_N", "smooth score, N", 1, 0.10),
           ("sag_mm", "sag, mm", -1, 0.10), ("strength_to_weight_N_per_g", "strength/weight, N/g", 1, 0.20), ("buckling_N", "buckling, N", 1, 0.10),
           ("print_time_min", "print time, min", -1, 0.01), ("support_mass_g", "supports, g", -1, 0.01)]             # the last two come from the slicer, not the grid
DEFAULT = {k: d for k, _, _, d in METRICS}

def metrics(r):
    m = dict(mass_g=r["mass_g"], first_failure_N=r["strength"]["median"]["first_failure_N"], weakest_spot_N=r.get("weakest_spot_N"), smooth_score_N=r["smooth_score_N"],
             sag_mm=r.get("sag_mm", r.get("deflection_mm_at_applied_load")), strength_to_weight_N_per_g=r["strength_to_weight_N_per_g"], buckling_N=r.get("buckling_N"),
             print_time_min=r.get("print_time_min"), support_mass_g=r.get("support_mass_g"))
    return {k: v for k, v in m.items() if isinstance(v, (int, float))}

def spread(fine, coarse):
    """Relative difference per metric between two runs of one case at two grid sizes."""
    a, b = metrics(fine), metrics(coarse)
    return dict(h_mm=[fine["grid_mm"], coarse["grid_mm"]], **{k: round(abs(a[k] - b[k]) / max((abs(a[k]) + abs(b[k])) / 2, 1e-12), 3) for k in a if k in b})

def results(path, log=print, shift=False):
    """A results.json, or a case file: that is run (into results/<case name>/) unless its results are newer than it.
    shift: run it with --grid-shift, so the comparison has measured noise to judge by (compare asks this of A)."""
    d = json.load(open(path))
    if isinstance(d, list): return d
    from . import cli
    out = os.path.join(os.path.dirname(os.path.abspath(path)), "results", os.path.splitext(os.path.basename(path))[0]); rj = os.path.join(out, "results.json")
    stale = not os.path.exists(rj) or os.path.getmtime(rj) < os.path.getmtime(path)
    if stale or (shift and not any("grid_shift" in r or "grid_spread" in r for r in json.load(open(rj)))): log(f"running {path}" + (" (twice: the second run measures grid noise)" if shift else "")); cli.call(["run", path, "--out", out, "--quiet", "--no-summary"] + (["--grid-shift"] if shift else []))   # call, not main: an error in the case must stop the comparison
    return json.load(open(rj))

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
        ma, mb = metrics(a), metrics(b); mb["sag_mm"] *= a["applied_load_N"] / max(b["applied_load_N"], 1e-12); same_h = a["grid_mm"] == b["grid_mm"]
        shift = {k: max(a.get("grid_shift", {}).get(k, 0), b.get("grid_shift", {}).get(k, 0)) for k in {**a.get("grid_shift", {}), **b.get("grid_shift", {})} if k != "h_mm"} if same_h else {}
        ga, gb = a.get("grid_spread", {}), b.get("grid_spread", {}); sliced = [r.get("mass_source", "gcode" if "gcode" in r else "grid") == "gcode" for r in (a, b)]
        va, vb = a.get("mesh", {}).get("volume_cm3"), b.get("mesh", {}).get("volume_cm3"); notes = []
        rows = [("build " + a["build_axis"], "A", "B", "change", "noise", "verdict")]; better = {"A": [], "B": [], "same": []}; lighter = None; unjudged = []
        for k, label, sign, dflt in METRICS:
            if k not in ma or k not in mb: continue
            noise = shift[k] if k in shift else max(ga.get(k, 0), gb.get(k, 0)) if k in ga or k in gb else dflt; ch = (mb[k] - ma[k]) / max(abs(ma[k]), 1e-12); verdict = None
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
            better[who].append(label.split(",")[0]); rows.append((label, f"{ma[k]:g}", f"{mb[k]:g}", f"{ch:+.1%}", f"{noise:.1%}" if noise < 0.01 else f"{noise:.0%}", verdict))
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
        src = "noise: measured grid_shift (same grid size, grid moved a quarter cell)" if shift else "noise: measured grid_spread" if ga or gb else "noise: not measured"
        if unjudged: out.append(f"Not judged ({', '.join(unjudged)}): neither run measured its grid noise, so a difference cannot be told from where the grid happened to fall. Run A again with --grid-shift, or give compare the two case files.")
        better["same"] = [k for k in better["same"] if k not in unjudged]
        say = "; ".join(f"{w_} is better on {', '.join(v)}" for w_, v in (("A", better["A"]), ("B", better["B"])) if v) or "Neither design is better on anything"
        strong = [k for k in ("first failure", "smooth score") if k in better["A" if lighter == "B" else "B"]] if lighter else []
        if lighter and not strong and "first failure" in better["same"]: say += f". {lighter} is lighter with strength within noise: {lighter} is better per gram"
        out.append(f"{say}{'; ' + ', '.join(better['same']) + ' within grid noise' if better['same'] else ''} ({src}).\n")
    return "\n".join(out) if out else "no build orientation in common"
