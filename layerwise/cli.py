"""layerwise inspect MESH [--recentre] [--object N] [--out DIR]   |   layerwise run case.json [--out DIR] [--dry-run] [--grid-spread] [--grid-shift]   |   layerwise compare A B   |   layerwise expand case.json   |   layerwise materials [list | import WORKBOOK.xlsx | show FAMILY]"""
import sys, os, json, argparse

def main(argv=None):
    ap = argparse.ArgumentParser(prog="layerwise"); sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("case"); r.add_argument("--out", default=None); r.add_argument("--quiet", action="store_true"); r.add_argument("--no-summary", action="store_true")
    r.add_argument("--dry-run", action="store_true", help="place the supports and loads, write setup.png and say where each landed, then stop: no slicing, no solve")
    r.add_argument("--grid-spread", nargs="?", type=float, const=1.25, default=None, metavar="RATIO", help="also run at h x RATIO (default 1.25) and record how far each metric moved")
    r.add_argument("--grid-shift", action="store_true", help="also run at the same h with the grid moved a quarter of a cell, and record how far each metric moved: the noise floor for comparing two designs on one grid size")
    c = sub.add_parser("compare"); c.add_argument("a"); c.add_argument("b")
    e = sub.add_parser("expand"); e.add_argument("case")
    i = sub.add_parser("inspect"); i.add_argument("mesh"); i.add_argument("--object", default=None); i.add_argument("--recentre", action="store_true"); i.add_argument("--out", default=".", help="folder for the picture (default: here, never beside the mesh)")
    m = sub.add_parser("materials"); m.add_argument("action", choices=["list", "import", "show"]); m.add_argument("arg", nargs="?")
    a = ap.parse_args(argv)
    if a.cmd == "inspect":
        from .inspect import inspect
        os.makedirs(a.out, exist_ok=True); png = os.path.join(a.out, os.path.splitext(os.path.basename(a.mesh))[0] + "_views.png"); info = inspect(a.mesh, a.object, a.recentre, png)
        print(json.dumps(info, indent=1)); print("views:", png); return 0
    if a.cmd == "materials":
        from . import materials
        if a.action == "list": print("\n".join(sorted(materials._table())))
        elif a.action == "show": print(materials.describe(materials.material(a.arg or "PETG")))
        else:
            from . import mytechfun_import; mytechfun_import.main(a.arg); print("materials table written to", mytechfun_import.OUT)
        return 0
    if a.cmd == "expand":                                                    # a load_case written out as the supports and loads it stands for
        from . import library
        ex = library.expand(json.load(open(a.case)), os.path.dirname(os.path.abspath(a.case)))
        print("{\n" + ",\n".join(f' {json.dumps(k)}: ' + ("[\n  " + ",\n  ".join(json.dumps(x) for x in v) + "\n ]" if k in ("supports", "loads", "parts") else json.dumps(v)) for k, v in ex.items()) + "\n}"); return 0
    if a.cmd == "compare":
        from . import compare as X
        print(f"A = {a.a}\nB = {a.b}"); print(X.compare(X.results(a.a), X.results(a.b))); return 0
    from . import case as C, plot, compare as X
    base = os.path.dirname(os.path.abspath(a.case)); case = json.load(open(a.case)); out = a.out or os.path.join(base, "results"); os.makedirs(out, exist_ok=True)
    cache = os.environ.get("LAYERWISE_CACHE") or os.path.join(out, "cache")   # sliced G-code is kept with the results it belongs to
    name = os.path.basename(base) + "/" + os.path.basename(a.case); png = os.path.join(out, "setup.png")
    def on_setup(S): plot.setup(S, png, f"{name}: supports and loads as placed, before solving ({S['grid_mm']} mm grid)")   # written before the solve, so a run that is stopped still leaves it
    if a.dry_run:
        r = C.run(case, base, log=(lambda *x: None) if a.quiet else print, cache=cache, dry_run=True, on_setup=on_setup)[0]; print(plot.table(r.pop("_setup")))
        json.dump(r, open(os.path.join(out, "setup.json"), "w"), indent=1); print(f"Nothing was solved. Look at {png} before running."); return 0
    res = C.run(case, base, log=(lambda *x: None) if a.quiet else print, cache=cache, on_setup=on_setup)
    for r in res:
        scale = r["strength"]["median"]["first_failure_N"] / max(r["applied_load_N"], 1e-9)
        head = f"{name}, {r['applied_load_N']:g} N applied"; view = case.get("view")
        if view == "all": [plot.maps(r, os.path.join(out, f"map_build_{r['build_axis']}_along_{v}.png"), view=v, scale=scale, title=head) for v in "xyz"]
        plot.maps(r, os.path.join(out, f"map_build_{r['build_axis']}.png"), view=None if view == "all" else view, scale=scale, title=head)
        if "_modes" in r: import numpy as np; np.savez(os.path.join(out, f"modes_build_{r['build_axis']}.npz"), **r.pop("_modes"))
        json.dump(r.pop("_fields")["blocks"], open(os.path.join(out, f"sensitivity_build_{r['build_axis']}.json"), "w"), indent=1); r["sensitivity"]["file"] = f"sensitivity_build_{r['build_axis']}.json"
    if a.grid_spread:                                                        # the same case on a second grid: how far each metric moves is the noise floor for compare
        for r, r2 in zip(res, C.run(dict(case, h=float(case.get("h", 1.0)) * a.grid_spread), base, log=lambda *x: None, cache=cache)): r["grid_spread"] = X.spread(r, r2)
    if a.grid_shift:                                                         # the same grid size, moved a quarter of a cell: what two designs compared at one h actually share
        if any("gcode" in r for r in res): print("--grid-shift skipped: a sliced run takes its grid from the G-code. Sliced mass is exact; use --grid-spread for the rest.")
        else:
            for r, r2 in zip(res, C.run(case, base, log=lambda *x: None, cache=cache, shift=0.25)): r["grid_shift"] = {k: v for k, v in X.spread(r, r2).items() if k != "h_mm"}
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1)
    for r in [] if a.no_summary else res:
        s = r["strength"]; print(f"build {r['build_axis']}{' (sliced)' if 'gcode' in r else ''}{' (NEEDS SUPPORTS: ' + (format(r['support_mass_g'], 'g') + ' g of them' if r.get('needs_supports_from') == 'slicer' else format(r['overhang_area_mm2'], 'g') + ' mm2 of overhang') + ')' if r.get('needs_supports') else ''}: {r['mass_g']} g, first failure {s['median']['first_failure_N']} N ({s['p25']['first_failure_N']}-{s['p75']['first_failure_N']}), {s['median']['governs']}, "
                                 f"{r['strength_to_weight_N_per_g']} N/g, sag {r['sag_mm']} mm at {r['applied_load_N']} N" + (f", prints in {r['print_time_min']:.0f} min" if r.get("print_time_min") else "") + (f", buckling {r['buckling_N']} N" if "buckling_N" in r else "") + (f", natural frequencies {r['modal']['frequencies_Hz']} Hz" if "modal" in r else ""))
        if "warning" in r.get("excluded_peak", {}): print("  WARNING: " + r["excluded_peak"]["warning"])
    if not a.no_summary: print("PREDICTION from simulation, not a load rating. Results:", os.path.join(out, "results.json"))
    return 0

if __name__ == "__main__": sys.exit(main())
