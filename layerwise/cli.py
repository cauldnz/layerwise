"""layerwise inspect MESH [--recentre] [--object N] [--out DIR]   |   layerwise run case.json [--out DIR] [--dry-run] [--grid-spread] [--grid-shift]   |   layerwise compare A B [--out DIR]   |   layerwise expand case.json   |   layerwise materials [list | import WORKBOOK.xlsx | show FAMILY]
A mistake in a case or a mesh is answered with one or two lines on stderr and exit code 1; --debug on any command shows the traceback."""
import sys, os, json, argparse

def each_case(case, base, absolute=False):
    """(name, case) for every entry of `load_cases`: the entry over the top level, its load_case written out as supports
    and loads. absolute: mesh and G-code paths made absolute, for a case file that is saved somewhere else."""
    from . import case as C, library
    for i, lc in enumerate(case["load_cases"]):
        nm = str(lc.get("name", f"case {i + 1}")); sub = {k: v for k, v in case.items() if k != "load_cases"}; sub.update({k: v for k, v in lc.items() if k != "name"})
        sub = C.tidy(library.expand(C.tidy(sub, base), base), base)
        for q in ([sub] + sub.get("parts", [])) if absolute else []:
            if "mesh" in q: q["mesh"] = os.path.abspath(os.path.join(base, q["mesh"]))
        if absolute and "gcode" in sub: sub["gcode"] = os.path.abspath(os.path.join(base, sub["gcode"]))
        yield nm, sub

def weak(r):
    """Said only when one small place is well below the headline: the headline is a percentile and cannot see a place that small."""
    w, ff = r.get("weakest_spot_N"), r["strength"]["median"]["first_failure_N"]
    if not w or w >= 0.8 * ff: return ""
    return f"; weakest spot {w} N at {r['weakest_spot_at_mm']}" + (" (BELOW the applied load)" if w < r["applied_load_N"] else "")

SHIFTS = (0.25, 0.5, 0.75)        # where --grid-shift puts the grid again, in cells: one rerun a quarter cell away read low (issue 88)

def headline(r):
    """What every summary line starts with: the orientation, whether it was sliced, whether it needs supports."""
    sup = (format(r["support_mass_g"], "g") + " g of them" if r.get("needs_supports_from") == "slicer" else format(r["overhang_area_mm2"], "g") + " mm2 of overhang") if r.get("needs_supports") else ""
    return f"build {r['build_axis']}{' (sliced)' if 'gcode' in r else ''}{f' (NEEDS SUPPORTS: {sup})' if sup else ''}: {'mass not known (give "rho")' if r['mass_g'] is None else str(r['mass_g']) + ' g'}"

def tail(r):
    """Append optional results, warnings and grid sensitivity to the summary."""
    from . import compare as X
    pc = lambda v: f"{v:.1%}" if v < 0.01 else f"{v:.0%}"; moved = lambda g: ", ".join(f"{label.split(',')[0]} {pc(g[k])}" for k, label, _, _ in X.METRICS if k in g)
    out = [(f", prints in {r['print_time_min']:.0f} min" if r.get("print_time_min") else "") + (f", buckling {r['buckling_N']} N" if "buckling_N" in r else "") + (f", natural frequencies {r['modal']['frequencies_Hz']} Hz" if "modal" in r else "")]
    if "scaling_warning" in r: out.append("  WARNING: " + r["scaling_warning"])
    if "heat_warning" in r: out.append("  WARNING: " + r["heat_warning"])
    if "large_deflection" in r: out.append("  WARNING: " + r["large_deflection"])
    if "warning" in r.get("excluded_peak", {}): out.append("  WARNING: " + r["excluded_peak"]["warning"])
    if "grid_shift" in r: out.append(f"  grid shift, build {r['build_axis']}: " + moved(r["grid_shift"]))
    if "grid_spread" in r: out.append(f"  grid spread (h {r['grid_spread']['h_mm'][0]:g} and {r['grid_spread']['h_mm'][1]:g} mm), build {r['build_axis']}: " + moved(r["grid_spread"]))
    return "\n".join(out)

def run_cases(a, case, base, out):
    """Several load cases on one part (`"load_cases": [...]`): each is run as its own case into out/<name>/, then the
    results are put together per build orientation. The load factor of a case is its first-failure load over the load it
    was given; the case with the lowest governs, and the headline numbers are its. The add and remove advice is the
    envelope: add where any case wants it, remove only where every case can spare it."""
    subs = []
    for nm, sub in each_case(case, base, absolute=True):                     # the file each run reads holds the supports and loads as expanded
        d = os.path.join(out, nm.replace("/", "_").replace(" ", "_")); os.makedirs(d, exist_ok=True); f = os.path.join(d, "case.json"); json.dump(sub, open(f, "w"), indent=1); subs.append((nm, d, f))
    for nm, d, f in subs:
        if not a.quiet: print(f"--- load case: {nm}")
        call(["run", f, "--out", d, "--no-summary", "--heading", f"{os.path.basename(base)}/{os.path.basename(a.case)}, load case {nm}"] + (["--quiet"] if a.quiet else []) + (["--dry-run"] if a.dry_run else []) + (["--grid-shift"] if a.grid_shift else []) + (["--grid-spread", str(a.grid_spread)] if a.grid_spread else []))
    if a.dry_run: print("Nothing was solved. Look at setup.png in each of: " + ", ".join(d for _, d, _ in subs)); return 0
    res = {nm: {r["build_axis"]: r for r in json.load(open(os.path.join(d, "results.json")))} for nm, d, _ in subs}; out_list = []
    for b in next(iter(res.values())):
        rows = {nm: res[nm][b] for nm in res if b in res[nm]}; fac = {nm: r["first_failure_N"] / max(r["applied_load_N"], 1e-12) for nm, r in rows.items()}; gov = min(fac, key=fac.get)
        top = dict(rows[gov]); top["governing_load_case"] = gov
        warnings = [f"{nm}: {r['scaling_warning']}" for nm, r in rows.items() if "scaling_warning" in r]
        if warnings: top["scaling_warning"] = " ".join(warnings)
        hot = list(dict.fromkeys(r["heat_warning"] for r in rows.values() if "heat_warning" in r))                           # from any case, not only the governing one
        if hot: top["heat_warning"] = " ".join(hot)
        bent = [nm for nm, r in rows.items() if "large_deflection" in r]     # one line for the orientation: the case that bends most at its applied load, how many others do
        if bent: w = max(bent, key=lambda nm: rows[nm]["rotation_deg"]); top["large_deflection"] = f"load case {w} {rows[w]['large_deflection']}" + (f" Also: {', '.join(nm for nm in bent if nm != w)}." if len(bent) > 1 else "")
        for k in ("slice_s", "solve_s", "total_s"): top[k] = round(sum(r[k] for r in rows.values()), 1)                      # the time is every case's, not the governing one's
        top["load_cases"] = {nm: dict(applied_load_N=r["applied_load_N"], first_failure_N=r["first_failure_N"], load_factor=round(fac[nm], 3), governs=r["governs"], sag_mm=r["sag_mm"], rotation_deg=r["rotation_deg"], hot_spot=(r["hot_spots"] or [{}])[0].get("at_mm"),
                                      folder=os.path.relpath(d, out)) for (nm, r), (_, d, _) in zip(rows.items(), subs)}
        blocks = {nm: {json.dumps([q["part"], q["box_mm"]]): q for q in json.load(open(os.path.join(d, f"sensitivity_build_{b}.json")))} for nm, d, _ in subs if nm in rows}
        env = []
        for key in next(iter(blocks.values())):
            qs = {nm: bl[key] for nm, bl in blocks.items() if key in bl}; q0 = next(iter(qs.values())); worst = max(qs, key=lambda nm: qs[nm]["score"])
            env.append(dict(box_mm=q0["box_mm"], part=q0["part"], mass_g=q0["mass_g"], score=max(q["score"] for q in qs.values()), peak_utilisation=max(q["peak_utilisation"] for q in qs.values()),
                            energy_per_mass=max(q["energy_per_mass"] for q in qs.values()), busiest_in=worst, spare=all(q["energy_per_mass"] < 0.25 and q["peak_utilisation"] < 0.25 and not q["holds_support_or_load"] and not q.get("kept") for q in qs.values())))
        big = sorted(q["mass_g"] for q in env); floor = 0.25 * big[len(big) // 2] if big else 0
        top["sensitivity"] = dict(block_mm=top["sensitivity"]["block_mm"], over="every load case: add where any case wants it, remove only where all can spare it",
                                  add=[dict(q, verdict=f"add here: busiest in '{q['busiest_in']}', peak {q['peak_utilisation']:.2f} of that case's failure limit") for q in sorted(env, key=lambda q: -q["score"]) if q["score"] >= 0.75 and q["mass_g"] >= floor][:3],
                                  remove=[dict(q, verdict=f"remove here: {q['mass_g']:.2f} g doing little in every load case") for q in sorted(env, key=lambda q: -q["mass_g"]) if q["spare"] and q["mass_g"] >= floor][:3])
        out_list.append(top)
    json.dump(out_list, open(os.path.join(out, "results.json"), "w"), indent=1)
    for r in [] if a.no_summary else out_list:                               # the single-case line, for the case that governs, then every other case's factor
        s = r["strength"]; g = r["governing_load_case"]; L = r["load_cases"]; rest = "".join(f"; {nm} x{q['load_factor']:.2f}" for nm, q in L.items() if nm != g); end = tail(r).split("\n")
        print(f"{headline(r)}, governs {g}: first failure {s['median']['first_failure_N']} N ({s['p25']['first_failure_N']}-{s['p75']['first_failure_N']}) at {L[g]['applied_load_N']:g} N applied (x{L[g]['load_factor']:.2f}), {s['median']['governs']}" + "\n".join([end[0] + rest] + end[1:]))
    if not a.no_summary: print("PREDICTION from simulation, not a load rating. Results:", os.path.join(out, "results.json"), "and one folder per load case")
    return 0

def main(argv=None):
    try: return call(argv)
    except (ValueError, RuntimeError) as e:                                  # a mistake in the case or the mesh: the message is the answer, the traceback is noise
        if "--debug" in (sys.argv[1:] if argv is None else argv): raise
        print(f"layerwise: {e}", file=sys.stderr); return 1

def call(argv=None):
    """main without the catch, for callers that deal with the error themselves."""
    dbg = argparse.ArgumentParser(add_help=False); dbg.add_argument("--debug", action="store_true", help="show the Python traceback when a run stops on an error")
    ap = argparse.ArgumentParser(prog="layerwise"); sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", parents=[dbg]); r.add_argument("case"); r.add_argument("--out", default=None); r.add_argument("--quiet", action="store_true", help="suppress progress and setup messages"); r.add_argument("--no-summary", action="store_true"); r.add_argument("--heading", default=None, help=argparse.SUPPRESS)   # set by run_cases: the case file that was run and the load case, not the copy in the load case's folder
    r.add_argument("--no-slice", action="store_true", help="use the wall and infill estimate instead of slicing (sliced is the default when a slicer is found)")
    r.add_argument("--dry-run", action="store_true", help="place the supports and loads, write setup.png and say where each landed, then stop: no slicing, no solve")
    r.add_argument("--grid-spread", nargs="?", type=float, const=1.25, default=None, metavar="RATIO", help="also run at h x RATIO (default 1.25) and record how far each metric moved")
    r.add_argument("--grid-shift", action="store_true", help="also run at the same h with the grid moved a quarter, a half and three quarters of a cell, and record how far each metric spread: its sensitivity to grid placement")
    c = sub.add_parser("compare", parents=[dbg]); c.add_argument("a", help="baseline case or results.json (run the baseline with --grid-shift to judge strength)"); c.add_argument("b", help="revised case or results.json"); c.add_argument("--out", help="folder for compare_build_<axis>.html, the two runs side by side in 3D (default: B's results folder)")
    e = sub.add_parser("expand", parents=[dbg]); e.add_argument("case")
    i = sub.add_parser("inspect", parents=[dbg]); i.add_argument("mesh"); i.add_argument("--object", default=None); i.add_argument("--recentre", action="store_true"); i.add_argument("--out", default=".", help="folder for the picture (default: here, never beside the mesh)")
    m = sub.add_parser("materials", parents=[dbg]); m.add_argument("action", choices=["list", "import", "show"]); m.add_argument("arg", nargs="?")
    a = ap.parse_args(argv)
    if a.cmd == "inspect":
        from .inspect import inspect
        os.makedirs(a.out, exist_ok=True); png = os.path.join(a.out, os.path.splitext(os.path.basename(a.mesh))[0] + "_views.png"); info = inspect(a.mesh, a.object, a.recentre, png)
        print(json.dumps(info, indent=1)); print("views:", png); return 0
    if a.cmd == "materials":
        from . import materials
        if a.action == "list": meas, sheet = materials.available(); print("\n".join([f"{f}  (measured layer figures)" for f in meas] + [f"{f}  (datasheet figures)" for f in sheet]))
        elif a.action == "show": print(materials.describe(materials.material(a.arg or "PETG")))
        else:
            from . import mytechfun_import; mytechfun_import.main(a.arg); print("materials table written to", mytechfun_import.OUT)
        return 0
    if a.cmd == "expand":                                                    # a load_case written out as the supports and loads it stands for
        from . import case as C, library
        case = json.load(open(a.case)); base = os.path.dirname(os.path.abspath(a.case))
        if "load_cases" in case:                                             # every entry as it will run; top-level supports and loads appear in the entries that use them
            top = {k: v for k, v in case.items() if k not in ("load_cases", "supports", "loads", "load_case")}
            top["load_cases"] = [dict(name=nm, **{k: v for k, v in sub.items() if k in ("supports", "loads") or top.get(k) != v}) for nm, sub in each_case(case, base)]
        else: top = C.tidy(library.expand(C.tidy(case, base), base), base)
        rows = lambda v, pad: "[\n" + ",\n".join(pad + " " + json.dumps(x) for x in v) + "\n" + pad + "]"
        show = lambda d, pad: "{\n" + ",\n".join(f"{pad} {json.dumps(k)}: " + (rows(v, pad + " ") if k in ("supports", "loads", "parts") else "[\n" + ",\n".join(pad + "  " + show(x, pad + "  ") for x in v) + "\n" + pad + " ]" if k == "load_cases" else json.dumps(v)) for k, v in d.items()) + "\n" + pad + "}"
        print(show(top, "")); return 0
    if a.cmd == "compare":
        from . import compare as X
        A, B = X.results(a.a, shift=True), X.results(a.b); text = X.compare(A, B); print(f"A = {a.a}\nB = {a.b}"); print(text)
        made, missed = X.views(a.a, a.b, A, B, a.out or X.folder(a.b), text)
        for q in made: print("Side by side in 3D, one camera:", q)
        for q in missed: print("No side-by-side view,", q)
        return 0
    from . import case as C, plot, view3d, compare as X
    base = os.path.dirname(os.path.abspath(a.case)); case = json.load(open(a.case))
    if a.no_slice: case["slice"] = False                                     # the estimate, as an unsliced case file would ask; load cases inherit it
    out = a.out or os.path.join(base, "results"); os.makedirs(out, exist_ok=True)
    if "load_cases" in case: return run_cases(a, case, base, out)
    log = (lambda *x: None) if a.quiet else print
    name = a.heading or os.path.basename(base) + "/" + os.path.basename(a.case); png = os.path.join(out, "setup.png")
    def on_setup(S): plot.setup(S, png, f"{name}: supports and loads as placed, before solving ({S['grid_mm']} mm grid)")   # written before the solve, so a run that is stopped still leaves it
    if a.dry_run:
        r = C.run(case, base, log=log, dry_run=True, on_setup=on_setup)[0]; print(plot.table(r.pop("_setup")))
        json.dump(r, open(os.path.join(out, "setup.json"), "w"), indent=1); print(f"Nothing was solved. Look at {png} before running."); return 0
    res = C.run(case, base, log=log, on_setup=on_setup)
    for r in res:
        scale = r["strength"]["median"]["first_failure_N"] / max(r["applied_load_N"], 1e-9)
        head = f"{name}, {r['applied_load_N']:g} N applied"
        if "scaling_warning" in r:
            head += " (gap contact: extrapolation uncertain)"
        view = case.get("view")
        if view == "all": [plot.maps(r, os.path.join(out, f"map_build_{r['build_axis']}_along_{v}.png"), view=v, scale=scale, title=head) for v in "xyz"]
        plot.maps(r, os.path.join(out, f"map_build_{r['build_axis']}.png"), view=None if view == "all" else view, scale=scale, title=head)
        view3d.write(r, os.path.join(out, f"view_build_{r['build_axis']}.html"), scale=scale, title=head)                      # the same result in 3D: turn it, zoom, cut it open
        if "_modes" in r: import numpy as np; np.savez(os.path.join(out, f"modes_build_{r['build_axis']}.npz"), **r.pop("_modes"))
        json.dump(r.pop("_fields")["blocks"], open(os.path.join(out, f"sensitivity_build_{r['build_axis']}.json"), "w"), indent=1); r["sensitivity"]["file"] = f"sensitivity_build_{r['build_axis']}.json"
    def again(why, key, *runs):                                              # more solves of every orientation: said before they start, and their time goes on the orientation's total
        log(f"running again {why}: about {'as long again' if len(runs) == 1 else f'{len(runs)} times as long again'}")
        for r, *rs in zip(res, *[C.run(log=lambda *x: None, **kw) for kw in runs]):
            r[key] = X.spread(r, *rs); r["total_s"] = round(r["total_s"] + sum(q["total_s"] for q in rs), 1); log(f"  build {r['build_axis']} took {r['total_s']:.0f} s with {'both' if len(runs) == 1 else f'all {len(runs) + 1}'} solves")
    if a.grid_spread: again(f"on a grid {a.grid_spread:g} times coarser (--grid-spread)", "grid_spread", dict(case=dict(case, h=float(case.get("h", 1.0)) * a.grid_spread), base=base))   # how far each metric moves is the noise floor for compare
    if a.grid_shift:                                                         # the same grid size in three other places: what two designs compared at one h actually share
        if "parts" in case and any("gcode" in r or r.get("mass_source") == "gcode" for r in res): print("--grid-shift skipped: a sliced assembly cannot move its grid yet. Use --grid-spread.")
        else:
            again("with the grid moved a quarter, a half and three quarters of a cell (--grid-shift)", "grid_shift", *[dict(case=case, base=base, shift=s) for s in SHIFTS])
            for r in res: r["grid_shift"].pop("h_mm")
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1)
    for r in res:
        s = r["strength"]
        if not a.no_summary: print(f"{headline(r)}, first failure {s['median']['first_failure_N']} N ({s['p25']['first_failure_N']}-{s['p75']['first_failure_N']}), {s['median']['governs']}, " + ("" if r['strength_to_weight_N_per_g'] is None else f"{r['strength_to_weight_N_per_g']} N/g, ") + f"sag {r['sag_mm']} mm at {r['applied_load_N']} N" + weak(r) + tail(r))
        elif "warning" in r.get("excluded_peak", {}): log("  WARNING: " + r["excluded_peak"]["warning"])   # one of several load cases: said here, and again under the summary if this case governs
    if not a.no_summary: print("PREDICTION from simulation, not a load rating. Results:", os.path.join(out, "results.json"))
    return 0

if __name__ == "__main__": sys.exit(main())
