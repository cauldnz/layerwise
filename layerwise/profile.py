"""What a hook's load case needs and a bounding box cannot give: the slots and the inside bends of a part's profile,
with their coordinates in mesh axes (issue 76).

The profile is the section at mid-thickness along the part's thinnest axis. A slot is a straight-sided gap closed at
one end and open at the other, lined up with an axis: `over_edge_hook` takes its two `faces` as `panel` and its closed
end as `seat`. A bend is an inside arc of at least 100 degrees: `j_hook`'s bar sits in it. Both are read off the
outline, so a slot or bend that does not reach mid-thickness is not found, and neither is a slot at an angle."""
import numpy as np, shapely, shapely.geometry as sg

def outline(mesh, a, at=None):
    """The section normal to axis a (at mid-extent unless `at`), as a shapely geometry in the other two axes."""
    o = [i for i in range(3) if i != a]; origin = mesh.bounds.mean(0); n = np.zeros(3); n[a] = 1.0
    if at is not None: origin[a] = at
    sec = mesh.section(plane_origin=origin, plane_normal=n)
    if sec is None: return sg.Polygon(), o
    out = sg.Polygon()
    for ring in sorted((sg.Polygon(p[:, o]) for p in sec.discrete if len(p) >= 4), key=lambda q: -q.area):
        if ring.is_valid and ring.area > 1e-6: out = out.symmetric_difference(ring)             # largest first: a ring inside material is a hole, one inside a hole is material again
    return out, o

def slots(poly, o, g=0.2, tol=0.3, min_depth=2.0):
    if poly.is_empty: return []
    x0, y0, x1, y1 = poly.bounds; xs = np.arange(x0 - g / 2, x1 + g, g); ys = np.arange(y0 - g / 2, y1 + g, g)
    occ = shapely.contains_xy(poly, *np.meshgrid(xs, ys, indexing="ij")); found = []
    for d in (0, 1):                                                       # d: the profile axis the slot runs along; rows are stacked along it
        m = occ if d == 1 else occ.T; across, along = (xs, ys) if d == 1 else (ys, xs); open_ = []; done = []
        look = lambda l, r: int(max(2.0, 0.6 * (r - l)) / g)                 # a rounded end closes over about half the width: look that far for it
        def shut(l, r, rows):                                                # is the gap closed by material within these rows?
            w = (across > l) & (across < r)
            return any(0 <= k_ < m.shape[1] and m[w, k_].mean() > 0.9 for k_ in rows) if w.any() else False
        for k in range(m.shape[1] + 1):
            row = m[:, k] if k < m.shape[1] else np.zeros(m.shape[0], bool); e = np.flatnonzero(np.diff(row.astype(int)))
            gaps = [(across[i] + g / 2, across[j] + g / 2) for i, j in zip(e[:-1], e[1:]) if row[i] and not row[i + 1]]     # void with material on both sides
            nxt = []
            for l, r in gaps:
                c = next((c for c in open_ if abs(c["l"] - l) < tol and abs(c["r"] - r) < tol), None)
                if c: open_.remove(c); c["k1"] = k; nxt.append(c)
                else:
                    nxt.append(dict(l=l, r=r, k0=k, k1=k, start="closed" if shut(l, r, range(k - 1, k - 1 - look(l, r), -1)) else "open"))
            for c in open_:                                                # these gaps ended at this row
                c["end"] = "closed" if shut(c["l"], c["r"], range(k, k + look(c["l"], c["r"]))) else "open"; done.append(c)
            open_ = nxt
        for c in done:
            depth = (c["k1"] - c["k0"] + 1) * g
            if depth < max(min_depth, 0.5 * (c["r"] - c["l"])) or {c["start"], c["end"]} != {"closed", "open"}: continue
            mid = along[(c["k0"] + c["k1"]) // 2]; w = (c["l"] + c["r"]) / 2; end = c["k0"] if c["start"] == "closed" else c["k1"] + 1
            # exact coordinates from the outline itself: the faces on a line through mid-depth, the seat on a line down the middle
            cut = lambda p, q: np.array([[pt.x, pt.y] for pt in shapely.get_parts(shapely.get_parts(poly.boundary.intersection(sg.LineString([p, q]))).tolist()) if pt.geom_type == "Point"] or [[np.nan, np.nan]])
            line = cut((x0 - 1, mid), (x1 + 1, mid))[:, 0] if d == 1 else cut((mid, y0 - 1), (mid, y1 + 1))[:, 1]
            sl = cut((w, y0 - 1), (w, y1 + 1))[:, 1] if d == 1 else cut((x0 - 1, w), (x1 + 1, w))[:, 0]
            near = lambda v, t: float(v[np.nanargmin(np.abs(v - t))]) if np.isfinite(v).any() else float(t)
            faces = sorted((near(line, c["l"]), near(line, c["r"]))); seat = near(sl, along[min(end, len(along) - 1)] - g / 2)
            found.append(dict(across="xyz"[o[1 - d]], faces=[round(v, 2) for v in faces], width_mm=round(faces[1] - faces[0], 2), runs_along="xyz"[o[d]], seat=round(seat, 2),
                              opens=("-" if c["start"] == "open" else "+") + "xyz"[o[d]], depth_mm=round(depth, 1)))
    return sorted(found, key=lambda q: -q["depth_mm"])

def bends(poly, o, step=0.5, min_turn=100.0, rmin=2.0):
    out = []
    for q in (shapely.get_parts(poly).tolist() if not poly.is_empty else []):
        q = sg.polygon.orient(q, 1.0)                                      # material on the left of every ring, so an inside arc is a run of right turns
        for ring in [q.exterior, *q.interiors]:
            n = max(int(ring.length / step), 12); P = np.array([ring.interpolate(i * ring.length / n).coords[0] for i in range(n)]); v = np.roll(P, -1, 0) - P; w = np.roll(v, 1, 0)
            turn = np.degrees(np.arctan2(w[:, 0] * v[:, 1] - w[:, 1] * v[:, 0], (w * v).sum(1))); right = turn < -0.2
            if right.all(): continue                                       # a whole circle: a hole, which `holes` reports
            k = int(np.argmin(right)); idx = (np.arange(n) + k) % n; r_ = right[idx]; i = 0   # start on a point that is not turning right, so no run wraps the end
            while i < n:
                if not r_[i]: i += 1; continue
                j = i
                while j < n and (r_[j] or (j + 1 < n and r_[j + 1])): j += 1                     # one straight step inside an arc does not end it
                run = idx[i:j]; i = j
                if -turn[run].sum() < min_turn or len(run) < 6: continue
                X = P[run]; A = np.c_[2 * X, np.ones(len(X))]; (cx, cy, c0), *_ = np.linalg.lstsq(A, (X ** 2).sum(1), rcond=None); r = float(np.sqrt(c0 + cx * cx + cy * cy))
                if r < rmin or np.sqrt(np.mean((np.hypot(X[:, 0] - cx, X[:, 1] - cy) - r) ** 2)) > 0.05 * r + 0.1: continue
                ends = (X[0] + X[-1]) / 2 - (cx, cy); a = int(np.argmax(np.abs(ends))); span = float(-turn[run].sum())
                out.append(dict(axis="xyz"[3 - o[0] - o[1]], center=[round(float(cx), 2), round(float(cy), 2)], center_axes="xyz"[o[0]] + "xyz"[o[1]], radius=round(r, 2), span_deg=round(min(span, 360.0)),
                                opens=("+" if ends[a] > 0 else "-") + "xyz"[o[a]] if span < 300 else "nearly closed"))
    return sorted(out, key=lambda q: -q["radius"])

def profile(mesh, a=None):
    a = int(np.argmin(mesh.bounds[1] - mesh.bounds[0])) if a is None else a; poly, o = outline(mesh, a)
    return dict(section="mid-thickness, looking along " + "xyz"[a], slots=slots(poly, o), bends=bends(poly, o))
