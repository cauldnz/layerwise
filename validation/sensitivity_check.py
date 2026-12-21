"""Is the sensitivity map's advice right? For the two example brackets: make a change the map recommends and the same
change where it advises against, as new STLs (trimesh), rerun at the same grid, and print what moved.

python validation/sensitivity_check.py        (about 2 minutes with the Rust core; meshes go to validation/results/)

Each change is a box added to or cut from one mesh. `where` names the map's list the box must overlap ("add" or
"remove"), or None for plastic the map lists in neither; the script stops if the map does not say that."""
import json, os, sys, numpy as np, trimesh
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
from layerwise import case as C, compare as X

def box(lo, hi): m = trimesh.creation.box(np.subtract(hi, lo)); m.apply_translation(np.add(lo, hi) / 2); return m
def overlaps(q, lo, hi): return bool(np.all(np.array(q["box_mm"][0]) < hi) and np.all(np.array(q["box_mm"][1]) > lo))

CHECKS = [
    ("l_bracket", "case.json", "l_bracket.stl", "y", [
        ("thicken the shelf by 4 mm next to the corner", "add", "add", [40, 0, 50], [54, 30, 54], True),
        ("the same 4 mm under the shelf tip", "add", "remove", [0, 0, 50], [14, 30, 54], False),
        ("thin the shelf tip from 6 to 3 mm", "cut", "remove", [0, 0, 54], [10, 30, 57], True),
        ("the same cut next to the corner", "cut", "add", [40, 0, 54], [50, 30, 57], False)]),
    ("strut_bracket", "case.json", "bracket.stl", "y", [
        ("lower stop block 6 mm deeper", "add", "add", [48, 10, 6], [54, 20, 12], True),
        ("the same block on the wall leg above the strut", "add", None, [48, 10, 34], [54, 20, 40], False),
        ("halve the upper stop block", "cut", "remove", [12, 10, 48], [18, 20, 51], True),
        ("halve the lower stop block", "cut", "add", [48, 10, 12], [54, 20, 15], False)])]

def main():
    out = os.path.join(here, "results"); os.makedirs(out, exist_ok=True); quiet = lambda *a: None
    for ex, cf, stl, build, changes in CHECKS:
        d = os.path.join(here, "..", "examples", ex); case = json.load(open(os.path.join(d, cf))); case["build_axis"] = build
        case.setdefault("slice", False)                                    # the figures below were made on the estimate
        def run(mesh=None):                                                  # the case with one mesh swapped for a changed copy
            c = json.loads(json.dumps(case))
            for q in c.get("parts", [c]): q["mesh"] = os.path.abspath(mesh if mesh and q["mesh"] == stl else os.path.join(d, q["mesh"]))
            return C.run(c, d, log=quiet)[0]
        part = next((q.get("name") for q in case.get("parts", []) if q["mesh"] == stl), "part"); base = run(); s = base["sensitivity"]; mb = X.metrics(base); orig = trimesh.load(os.path.join(d, stl), force="mesh")
        print(f"\n{ex}, build {build}, h {base['grid_mm']} mm: " + ", ".join(f"{k} {v:g}" for k, v in mb.items()))
        for k in ("add", "remove"):
            for q in s[k]: print(f"  map, {k}: {q['part']} {q['box_mm']}: {q['verdict']}")
        print("| Change | Map says | Mass | Stiffness | First failure | Smooth score | Stiffness per gram | Smooth score per gram |\n|---|---|---|---|---|---|---|---|")
        for name, op, where, lo, hi, advised in changes:
            hit = {k: any(overlaps(q, lo, hi) and q["part"] == part for q in s[k]) for k in ("add", "remove")}
            assert hit[where] if where else not (hit["add"] or hit["remove"]), f"the map does not call {lo}-{hi} '{where}'"
            m = (trimesh.boolean.union if op == "add" else trimesh.boolean.difference)([orig, box(lo, hi)]); p = os.path.join(out, f"{ex}_{name.replace(' ', '_')}.stl"); m.export(p)
            r = X.metrics(run(p)); ch = lambda k: r[k] / mb[k] - 1; dm = ch("mass_g"); k_ = mb["sag_mm"] / r["sag_mm"] - 1
            per = lambda v: f"{(1 + v) / (1 + dm) - 1:+.1%}"
            print(f"| {name} | {'do it' if advised else 'do not'} ({op} in {where or 'neither'}) | {dm:+.1%} | {k_:+.1%} | {ch('first_failure_N'):+.1%} | {ch('smooth_score_N'):+.1%} | {per(k_)} | {per(ch('smooth_score_N'))} |")

if __name__ == "__main__": main()
