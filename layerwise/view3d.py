"""A 3D view of a result you can turn, zoom and cut through: one HTML file, nothing to install, opens offline.

`write` puts every solved element in the page as a small cube coloured by how hard it is working at the first-failure
load (1 = first failure), with the supports, loads, the add and remove boxes, every hot spot (numbered as on the map)
and the weakest small place marked. The page draws the outside of the part, and the cut slider slices it open along x, y or z so the inside shows too.
Drag to turn, pinch or scroll to zoom, two fingers or right-drag to move."""
import base64, gzip, json, os
import numpy as np
from . import plot

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "view3d.html")
COMPARE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "compare3d.html")

def payload(res, scale=1.0, title=""):
    f = res["_fields"]; ec = np.asarray(f["ec"], float); h = float(res["grid_mm"]); S = f.get("setup") or {}; groups = S.get("groups", [])
    lo = ec.min(0) - h / 2; ijk = np.round((ec - ec.min(0)) / h).astype(np.uint16); dims = (ijk.max(0) + 1).astype(int)
    q8 = lambda v: np.clip(np.nan_to_num(np.asarray(v, float)) * scale * 200.0, 0, 255).astype(np.uint8)      # 200 = first failure; the page's colour table uses the same step
    raw = b"".join([np.ascontiguousarray(ijk[:, a]).tobytes() for a in range(3)] + [q8(f["fi_in"]).tobytes(), q8(f["fi_il"]).tobytes(), np.asarray(f["ok"]).astype(np.uint8).tobytes()])
    react = res.get("reactions_N", {}); gs = []
    for q, c in zip(groups, plot.colours(groups)):
        if q["kind"] == "modifier": continue
        X = np.asarray(q["_at"], float); v, label = plot._vector(q); n = float(np.linalg.norm(v)) if v is not None else 0.0
        r = float(np.linalg.norm(react[q["name"]])) * scale if q["name"] in react and q["kind"] != "force" else None
        gs.append(dict(text=plot._describe(q, r), colour=c, kind=q["kind"], pts=np.round(X[::max(1, len(X) // 400)], 2).tolist(), at=np.round(X.mean(0), 2).tolist(),
                       vec=(np.asarray(v, float) / n).round(4).tolist() if n > 0 else None, label=label))
    loads = [np.asarray(q["force_N"], float) for q in groups if q["kind"] == "force"]; up = 3                       # on screen, up is against the largest load; z if there is none
    if loads: v = max(loads, key=np.linalg.norm); a = int(np.argmax(np.abs(v))); up = int(-np.sign(v[a]) * (a + 1))
    s = res.get("strength", {}).get("median", {}); bounds = S.get("bounds") or [ec.min(0), ec.max(0)]
    head = (f"Predicted first failure {s['first_failure_N']:g} N, {res.get('governs', '')}; " if s else "") + f"{'mass not known' if res.get('mass_g') is None else str(res['mass_g']) + ' g'}; build {res['build_axis']}; {h:g} mm grid. A prediction, not a load rating."
    return dict(title=title or "layerwise", head=head, h=h, lo=lo.round(4).tolist(), dims=dims.tolist(), n=int(len(ec)), b64=base64.b64encode(gzip.compress(raw, 6)).decode(), groups=gs, build=res["build_axis"], up=up,
                view="xyz".index(plot.thinnest(bounds)), hot=[dict(at=q["at_mm"], n=n + 1, text=plot.spot_text(q)) for n, q in enumerate(res.get("hot_spots", []))],
                weak=dict(at=res["weakest_spot_at_mm"], text=plot.weak_text(res)) if res.get("weakest_spot_at_mm") else None,
                boxes=[dict(kind=k, box=q["box_mm"]) for k in ("add", "remove") for q in res.get("sensitivity", {}).get(k, [])])

def write(res, path, scale=1.0, title=""):
    """Write the page for one result (as returned by case.run, with its _fields still on it)."""
    html = open(TEMPLATE, encoding="utf-8").read().replace("/*DATA*/null", json.dumps(payload(res, scale, title)).replace("</", "<\\/"))
    open(path, "w", encoding="utf-8").write(html); return path

def compare(a, b, path, title="", text=""):
    """Two saved view pages side by side in one page, with one camera: turn, zoom, recolour or cut either and the other follows.
    a, b: paths of the view_build_<axis>.html a run wrote. text: the compare table, shown above them."""
    data = dict(title=title or "A against B", text=text, A=open(a, encoding="utf-8").read(), B=open(b, encoding="utf-8").read())
    html = open(COMPARE, encoding="utf-8").read().replace("/*DATA*/null", json.dumps(data).replace("</", "<\\/"))
    open(path, "w", encoding="utf-8").write(html); return path
