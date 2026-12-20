"""Compare two designs under the same load case, build orientation by build orientation, and say which differences
are larger than grid noise. Noise per metric is the `grid_spread` recorded in either results file (the same case run
at two grid sizes, `layerwise run --grid-spread`), else DEFAULT."""
import json, os, numpy as np

# metric, label, +1 if higher is better, default noise. The defaults are the example L-bracket's largest spread over its three build orientations
# between 1.0 and 1.25 mm grids, rounded up (validation/README.md); buckling was not measured and is assumed.
METRICS = [("mass_g", "mass, g", -1, 0.25), ("first_failure_N", "first failure, N", 1, 0.10), ("smooth_score_N", "smooth score, N", 1, 0.05),
           ("sag_mm", "sag, mm", -1, 0.10), ("strength_to_weight_N_per_g", "strength/weight, N/g", 1, 0.20), ("buckling_N", "buckling, N", 1, 0.10)]
DEFAULT = {k: d for k, _, _, d in METRICS}

def metrics(r):
    m = dict(mass_g=r["mass_g"], first_failure_N=r["strength"]["median"]["first_failure_N"], smooth_score_N=r["smooth_score_N"],
             sag_mm=r.get("sag_mm", r.get("deflection_mm_at_applied_load")), strength_to_weight_N_per_g=r["strength_to_weight_N_per_g"], buckling_N=r.get("buckling_N"))
    return {k: v for k, v in m.items() if isinstance(v, (int, float))}

def spread(fine, coarse):
    """Relative difference per metric between two runs of one case at two grid sizes."""
    a, b = metrics(fine), metrics(coarse)
    return dict(h_mm=[fine["grid_mm"], coarse["grid_mm"]], **{k: round(abs(a[k] - b[k]) / max((abs(a[k]) + abs(b[k])) / 2, 1e-12), 3) for k in a if k in b})

def results(path, log=print):
    """A results.json, or a case file: that is run (into results/<case name>/) unless its results are newer than it."""
    d = json.load(open(path))
    if isinstance(d, list): return d
    from . import cli
    out = os.path.join(os.path.dirname(os.path.abspath(path)), "results", os.path.splitext(os.path.basename(path))[0]); rj = os.path.join(out, "results.json")
    if not os.path.exists(rj) or os.path.getmtime(rj) < os.path.getmtime(path): log(f"running {path}"); cli.main(["run", path, "--out", out, "--quiet", "--no-summary"])
    return json.load(open(rj))

def compare(A, B):
    """A, B: lists of per-orientation results. Returns the text."""
    out = []; B = {r["build_axis"]: r for r in B}
    for a in A:
        b = B.get(a["build_axis"])
        if b is None: continue
        ma, mb = metrics(a), metrics(b); mb["sag_mm"] *= a["applied_load_N"] / max(b["applied_load_N"], 1e-12); ga, gb = a.get("grid_spread", {}), b.get("grid_spread", {})
        rows = [("build " + a["build_axis"], "A", "B", "change", "noise", "verdict")]; better = {"A": [], "B": [], "same": []}
        for k, label, sign, dflt in METRICS:
            if k not in ma or k not in mb: continue
            noise = max(ga.get(k, 0), gb.get(k, 0)) if k in ga or k in gb else dflt; ch = (mb[k] - ma[k]) / max(abs(ma[k]), 1e-12)
            who = "same" if abs(ch) <= noise else "B" if ch * sign > 0 else "A"; better[who].append(label.split(",")[0])
            rows.append((label, f"{ma[k]:g}", f"{mb[k]:g}", f"{ch:+.1%}", f"{noise:.0%}", "within grid noise" if who == "same" else who + " better"))
        w = [max(len(r[i]) for r in rows) for i in range(6)]; out += ["  ".join(c.ljust(w[i]) for i, c in enumerate(r)).rstrip() for r in rows]
        ha, hb = a.get("hot_spots"), b.get("hot_spots")
        if ha and hb:
            d = float(np.linalg.norm(np.subtract(ha[0]["at_mm"], hb[0]["at_mm"]))); same = d < max(5.0, 4 * a["grid_mm"]) and ha[0]["kind"] == hb[0]["kind"]
            out.append(f"hot spot: A {ha[0]['at_mm']} {ha[0]['kind']}, B {hb[0]['at_mm']} {hb[0]['kind']}: " + ("same place" if same else f"moved {d:.0f} mm"))
        if a["grid_mm"] != b["grid_mm"]: out.append(f"WARNING: grids differ ({a['grid_mm']} and {b['grid_mm']} mm), so these differences are not design differences. Rerun at one h.")
        src = "noise: measured grid_spread" if ga or gb else "noise: defaults, no grid_spread in either file"
        say = "; ".join(f"{w_} is better on {', '.join(v)}" for w_, v in (("A", better["A"]), ("B", better["B"])) if v) or "Neither design is better on anything"
        out.append(f"{say}{'; ' + ', '.join(better['same']) + ' within grid noise' if better['same'] else ''} ({src}).\n")
    return "\n".join(out) if out else "no build orientation in common"
