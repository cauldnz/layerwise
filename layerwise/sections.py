"""How thick a part is where it is thin, and the grid size that resolves it (issue 121).

Thickness is read off the mesh, not the grid: a ray from a point on the surface straight in to where it leaves the
part. Only a ray that leaves through a face looking back at it (within 15 degrees) counts, so a wall, a flange or a round
bar gives its thickness, while a chamfer, a fillet, a corner or a countersink, whose rays leave at a slant, gives
nothing. Points are spread evenly by area. The thinnest section is the thickness that 5% of the area with a face
opposite is at or under: engraved text, a tapering tip or a thin lip is a smaller share than that and does not set it.
A throat smaller than that does not either, so the 1% figure is given beside it as the thinnest detail."""
import numpy as np

SHARE, DETAIL = 0.05, 0.01     # of the area with a face opposite: what sets the section, and what sets the detail
CELLS = 6                      # across the section, for the suggested h: a clean beam's sag is then 2% low (validation/README.md)
MOST = 100_000                 # elements the suggestion may cost: contact cases have run out of memory at about 140,000
COARSEST = 2.0                 # mm, however thick the part is

def chords(mesh, n=1500):
    """(points, inward directions, thickness, squareness) for n points on the surface. Squareness is the cosine between the
    ray and the face it leaves by. Thickness is nan where the point is inside another body of the mesh."""
    tri = np.asarray(mesh.triangles, float); mid = mesh.bounds.mean(0); tri = tri - mid; nor = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); area = np.linalg.norm(nor, axis=1)
    k = area > 1e-12; tri, nor, area = tri[k], nor[k] / area[k, None], area[k]
    if not len(tri): return np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0), np.zeros(0)
    n = int(np.clip(4e7 / len(tri), 300, n)); i = np.arange(n) + 0.5; f = np.minimum(np.searchsorted(np.cumsum(area) / area.sum(), i / n), len(tri) - 1)
    a, b = np.sqrt(i * 0.7548776662 % 1), i * 0.5698402910 % 1                 # a low-discrepancy sequence, not a random one: the same mesh always gives the same answer
    P = (1 - a)[:, None] * tri[f, 0] + (a * (1 - b))[:, None] * tri[f, 1] + (a * b)[:, None] * tri[f, 2]; D = -nor[f]; T = np.full(n, np.nan); sq = np.zeros(n)
    A, e1, e2 = tri[:, 0], tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]; C = (tri.min(1) + tri.max(1)) / 2; R2 = ((tri - C[:, None]) ** 2).sum(2).max(1) * (1 + 1e-6) + 1e-9; C2 = (C ** 2).sum(1)
    for i in range(0, n, 64):
        p, d = P[i:i + 64], D[i:i + 64]; along = d @ C.T - (p * d).sum(1)[:, None]
        r, t = np.nonzero(((p ** 2).sum(1)[:, None] + C2 - 2 * p @ C.T - along ** 2 <= R2) & (along > -np.sqrt(R2)))       # triangles whose bounding ball the ray meets: a few in a thousand
        q = np.cross(d[r], e2[t]); det = (e1[t] * q).sum(1); k = np.abs(det) > 1e-12; r, t, q, det = r[k], t[k], q[k], det[k]
        s = p[r] - A[t]; u = (s * q).sum(1) / det; w = np.cross(s, e1[t]); v = (d[r] * w).sum(1) / det; L = (e2[t] * w).sum(1) / det
        k = (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1 + 1e-9) & (L > 1e-4); r, t, L = r[k], t[k], L[k]; c = (d[r] * nor[t]).sum(1)
        for j in range(len(p)):
            m = np.flatnonzero(r == j); m = m[np.argsort(L[m])]; out = np.sign(c[m]); k = np.r_[True, (np.diff(L[m]) > 1e-6) | (np.diff(out) != 0)][:len(m)]; m, out = m[k], out[k]      # an edge two triangles share is crossed once
            if out.sum() != 1: continue                                        # bodies that overlap: this point is on a face inside another body
            z = int(np.argmax(np.cumsum(out) == 1)); T[i + j] = L[m[z]]; sq[i + j] = abs(c[m[z]])                                    # out through as many faces as it went in by
    return P + mid, D, T, sq

def thinnest(mesh):
    """dict(mm, at_mm, across, detail) or None when no part of the surface has a face opposite. at_mm is the middle of the
    section, in mesh coordinates; across is the direction the thickness is measured along."""
    P, D, T, sq = chords(mesh); k = np.isfinite(T) & (sq >= np.cos(np.radians(15)))
    if not k.any(): return None
    P, D, T = P[k], D[k], T[k]; mid = P + D * T[:, None] / 2; ts = np.sort(T)
    def at(share):
        t = float(ts[min(int(share * len(ts)), len(ts) - 1)]); w = np.flatnonzero(np.abs(T - t) <= 0.02 * t); e = w[np.argmin(np.linalg.norm(mid[w] - np.median(mid[w], 0), axis=1))]; d = np.abs(D[e])
        return dict(mm=round(t, 2), at_mm=[round(float(v), 1) for v in mid[e]], across="xyz"[int(d.argmax())] if d.max() > 0.99 else [round(float(v) + 0.0, 2) for v in D[e].round(2)])
    s = at(SHARE); x = at(DETAIL)
    if x["mm"] < 0.95 * s["mm"]: s["detail"] = x
    return s

def suggest(s, volume, rate):
    """The h for a part of this volume (mm3) and thinnest section s: a whole number of cells across the section, so its faces
    fall on the grid when it lies along an axis, six of them if that is affordable. rate: elements solved per second."""
    cost = lambda h: dict(elements=int(round(volume / h ** 3, -2)), solve_s=round(volume / h ** 3 / rate, 1)); least = (volume / MOST) ** (1 / 3)
    if s is None: h = round(float(np.clip(least, 0.05, COARSEST)), 2); return dict(suggested_h=h, suggested_h_gives=cost(h))
    t = s["mm"]; six = round(t / CELLS, 3); n = max(CELLS, int(np.ceil(t / COARSEST - 1e-9))) if six >= least else int(t / least)
    h = round(t / n, 3) if n >= 2 else round(least + 0.005, 2)                  # not even two cells: as fine as is affordable
    out = dict(suggested_h=h, suggested_h_gives=dict(cells_across_thinnest=round(t / h, 1), **cost(h)), h_for_six_cells=dict(h=six, **cost(six)))
    if n < CELLS: out["h_warning"] = (f"the {t:g} mm section gets {t / h:.1f} cells at the suggested h, not {CELLS}. {CELLS} cells need h = {six:g}: {cost(six)['elements']:,} elements against {cost(h)['elements']:,}."
                                      + (" If the load passes through it, sag and failure load are rough: check them with --grid-shift." if t / h < 3.5 else ""))
    return out

def coarse(s, h, name="the part"):
    """The run's warning when h leaves the thinnest section three cells or fewer, else None. Under 3.5, not 4: the grid holds
    whole cells, so 3.9 is four of them."""
    if s is None or s["mm"] / h >= 3.5: return None
    return (f"the thinnest section of {name} ({s['mm']:g} mm, around {s['at_mm']} mm) is {s['mm'] / h:.1f} cells across at h = {h:g}. If the load passes through it, sag and failure load are rough: "
            f"use h = {s['mm'] / 4:.2g} for four cells or {s['mm'] / CELLS:.2g} for six, or check with --grid-shift.")
