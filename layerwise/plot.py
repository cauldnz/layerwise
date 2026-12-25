"""Pictures: where the supports and loads landed (setup), and projection maps of the two failure indices (maps).

Both draw every support and load group the same way, in its own colour, under its name from the case:
fixed = squares, push-only = crosses with an arrow for the way the support pushes, spring = diamonds,
a force = dots with one arrow at the centre of its patch labelled in newtons, a set displacement = dots with a
dashed arrow labelled in mm. Seen flat, marks on the far side of the part are hollow and marks on the near side
are filled, so a load on one face is not mistaken for a load through the whole width. An arrow pointing along the
view shows as a circle with a dot (towards you) or a cross (away). A mark drawn as an outline round another is a
second group on the same nodes. Each panel is fitted to the part and its arrows; a force's label stands beside the
part on a thin leader line. A `keep` region is an outline.

The maps also ring and number each hot spot, on the panel for the way it fails, and put a diamond on the weakest
small place; no label, tag or arrow shaft is drawn over one."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import patheffects

COLOURS = ["#00a6d6", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00", "#f0e442", "#7f7f7f"]
BOX = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85)
HALO = [patheffects.withStroke(linewidth=2.6, foreground="white")]           # a white edge, so a thin line shows on the grey part and on any colour of the map
RING = 6.5                                                                  # radius in points of the ring round a hot spot; labels, tags and arrow shafts keep clear of it
LOAD = "#e6007e"; MARK = dict(fixed="s", push_only="x", spring="D", force="o", displacement="o", keep=".", modifier=".")

def thinnest(bounds):
    """The axis to look along when the case does not say: the one the part is thinnest in, so the profile shows."""
    return "xyz"[int(np.argmin(np.asarray(bounds[1]) - np.asarray(bounds[0])))]

def _vector(q):
    """Direction and label of a group's arrow, or (None, None)."""
    if q["kind"] == "force": v = np.array(q["force_N"], float); return v, f"{np.linalg.norm(v):g} N"
    if q["kind"] == "displacement": v = np.array([0.0 if x is None else x for x in q["displacement_mm"]]); return v, f"{np.linalg.norm(v):g} mm"
    if q["kind"] == "push_only": v = np.zeros(3); v["xyz".index(q["pushes"][1])] = 1.0 if q["pushes"][0] == "+" else -1.0; return v, None
    return None, None

def _describe(q, reaction=None):
    what = dict(fixed=lambda: f"fixed {q['holds']}", push_only=lambda: f"push-only, pushes {q['pushes']}", spring=lambda: "spring " + "/".join(f"{k:g}" for k in q["k_N_per_mm"]) + " N/mm",
                keep=lambda: "kept: never offered for removal", modifier=lambda: "modifier, prints with " + ", ".join(f"{k} {v:g}" for k, v in q.get("print", {}).items()), force=lambda: "force [" + ", ".join(f"{v:g}" for v in q["force_N"]) + "] N", displacement=lambda: f"moved {q['displacement_mm']} mm")[q["kind"]]()
    return f"{q['name']}: {what}, {q['nodes']} nodes" + (f", {reaction:.0f} N at first failure" if reaction is not None else "")

def colours(groups):
    out = []; k = 0
    for q in groups:
        if q["kind"] in ("force", "displacement"): out.append(LOAD)
        elif q["kind"] == "keep": out.append("#555555")
        elif q["kind"] == "modifier": out.append("#8e44ad")
        else: out.append(COLOURS[k % len(COLOURS)]); k += 1
    return out

def _arrows(groups, a, bounds):
    """Each group's arrow in the flat view along axis a. dir is None when it points along the view (drawn as a circle)."""
    o = [i for i in range(3) if i != a]; span = float(max(bounds[1][i] - bounds[0][i] for i in o)); out = []
    for q, c in zip(groups, colours(groups)):
        v, label = _vector(q)
        if v is None or not np.linalg.norm(v) > 0: continue
        v = v / np.linalg.norm(v); ctr = q["_at"].mean(0); flat = float(np.hypot(v[o[0]], v[o[1]]))
        if flat > 0.3: out.append(dict(head=ctr[o], dir=v[o] / flat, L=0.16 * span, label=label, c=c, dash=q["kind"] == "displacement"))   # tail outside the patch, head on it, as a force is drawn
        else: out.append(dict(head=ctr[o], dir=None, label=label and label + (" towards you" if v[a] > 0 else " away from you"), c=c, towards=bool(v[a] > 0)))
    return out

def _limits(ext, arrows):
    """The part, the tails of its arrows and a small margin: a panel no bigger than what is drawn in it."""
    P = np.array([[ext[0], ext[2]], [ext[1], ext[3]]] + [q["head"] - q["L"] * q["dir"] for q in arrows if q["dir"] is not None]); m = max(2.0, 0.05 * float(np.ptp(P, 0).max()))
    return [P[:, 0].min() - m, P[:, 0].max() + m, P[:, 1].min() - m, P[:, 1].max() + m]

def _down(groups):
    """The way the largest load points, as (axis, sign), or None with no load: the pictures are drawn with it pointing down the page."""
    loads = [np.asarray(q["force_N"], float) for q in groups if q["kind"] == "force" and np.any(q["force_N"])]
    if not loads: return None
    v = max(loads, key=np.linalg.norm); a = int(np.argmax(np.abs(v))); return a, float(np.sign(v[a]))

def _turned(groups, a):
    """Is the flat view along axis a drawn half a turn round? Yes when the largest load would otherwise point up the page (issue 113)."""
    d = _down(groups); return d is not None and d[0] == [i for i in range(3) if i != a][1] and d[1] > 0

def _fit(ax, lim, turn=None):
    """Set a panel's limits. A turned panel has both axes reversed, which is the same view from the same side, half a turn round."""
    if turn is not None: ax._turn = turn
    t = getattr(ax, "_turn", False); ax.set_xlim(*(lim[:2][::-1] if t else lim[:2])); ax.set_ylim(*(lim[2:][::-1] if t else lim[2:]))

TURNED = ", turned so the load points down"

def _scale(ax):
    """Points per mm in a panel. Only right once the figure has been laid out (fig.draw_without_rendering())."""
    (x0, _), (x1, _) = ax.transData.transform([(0, 0), (1, 0)]); return abs(x1 - x0) * 72 / ax.figure.dpi

def _clear(p, q, pts):
    """The shortest distance from the line p to q to any of pts."""
    if not len(pts): return np.inf
    pts = np.asarray(pts, float); d = q - p; t = np.clip(((pts - p) @ d) / max(float(d @ d), 1e-12), 0, 1); return float(np.linalg.norm(pts - (p + t[:, None] * d), axis=1).min())

def _place(arrows, ext, lim, s, avoid=()):
    """Settle each arrow's length and where its label goes, at s points per mm, and return the limits with room for the
    labels. A label goes beside, above or below the part, level with the arrow's tail and joined to it by a thin leader
    line, so it never covers the part. An arrow is shortened until its shaft is clear of the places in `avoid` (the hot
    spots); the leader takes the shortest way out that stays clear of them and does not run back along the shaft."""
    r = 1.5 * RING / s; lh = 13 / s; gap = 7 / s; lim = list(lim); used = []
    for q in arrows:
        q["tail"] = q["head"]
        for k in (1.0, 0.7, 0.45, 0.25) if q["dir"] is not None else ():
            q["tail"] = q["head"] - k * q["L"] * q["dir"]
            if _clear(q["tail"], q["head"], avoid) > r: break
        if not q["label"]: continue
        at = q["tail"]; w = 1.25 * (0.62 * 8 * len(q["label"]) + 8) / s; cand = []
        for d, e in (((-1, 0), min(at[0], ext[0]) - gap), ((1, 0), max(at[0], ext[1]) + gap), ((0, -1), min(at[1], ext[2]) - gap), ((0, 1), max(at[1], ext[3]) + gap)):
            d = np.array(d); p = np.where(d != 0, e, at).astype(float); box = lambda p: (p[0] + (d[0] - 1) * w / 2, p[0] + (d[0] + 1) * w / 2, p[1] + (d[1] - 1) * lh / 2, p[1] + (d[1] + 1) * lh / 2)
            while any(box(p)[0] < u[1] and u[0] < box(p)[1] and box(p)[2] < u[3] and u[2] < box(p)[3] for u in used): p = p + (d if d[1] else np.array([0, 1])) * lh   # two labels at one place: the later one moves a line out
            cand.append((_clear(at, p, avoid) <= r, q["dir"] is not None and float(d @ q["dir"]) > 0.7, float(np.linalg.norm(p - at)), tuple(d), tuple(p), box(p)))
        _, _, far, d, p, box = min(cand); used.append(box); q["text"] = (*p, ("right", "center", "left")[d[0] + 1], ("top", "center", "bottom")[d[1] + 1]); q["leader"] = far > 1.5 * gap
        lim = [min(lim[0], box[0]), max(lim[1], box[1]), min(lim[2], box[2] - lh / 2), max(lim[3], box[3] + lh / 2)]
    return lim

def _outline(ax, P, h, colour):
    """The edge of a region seen flat, as a line. Dots over the whole region hid the colours under it."""
    lo = P.min(0); ij = np.round((P - lo) / h).astype(int); img = np.zeros(ij.max(0) + 3); img[ij[:, 0] + 1, ij[:, 1] + 1] = 1
    cs = ax.contour(lo[0] + (np.arange(img.shape[0]) - 1) * h, lo[1] + (np.arange(img.shape[1]) - 1) * h, img.T, levels=[0.5], colors=[colour], linewidths=1.3, zorder=4); cs.set_path_effects(HALO)

def draw_groups(ax, groups, a, bounds, h, s, arrows, outline=None):
    """Draw every group on a flat view looking along axis a from its plus side, at s points per mm, with the arrows as
    _place left them. Marks are no bigger than the grid step, so a row of them stays a row of marks."""
    o = [i for i in range(3) if i != a]; mid = 0.5 * (bounds[0][a] + bounds[1][a]); big = float(np.clip(0.85 * h * s, 2.0, 4.5)); mew = max(0.5, big / 4.5); seen = set()
    for q, c in zip(groups, colours(groups)):
        X = q["_at"]; mk = MARK[q["kind"]]; ms = big * (0.8 if mk == "o" else 1.0); edge = dict(markeredgecolor=outline, markeredgewidth=0.4) if outline else {}
        if q["kind"] in ("keep", "modifier"): _outline(ax, X[:, o], h, c); continue
        key = [tuple(v) for v in np.round(2 * X / h).astype(int)]; both = np.array([v in seen for v in key]); seen.update(key); near = (X[:, a] >= mid) & ~both; far = (X[:, a] < mid) & ~both
        if mk == "x": ax.plot(X[:, o[0]], X[:, o[1]], mk, color=c, ms=ms, mew=mew, zorder=5)
        else:
            ax.plot(X[far, o[0]], X[far, o[1]], mk, mfc="none", mec=c, ms=ms, mew=0.8 * mew, zorder=5)
            ax.plot(X[near, o[0]], X[near, o[1]], mk, color=c, ms=ms, zorder=6, **edge)
            ax.plot(X[both, o[0]], X[both, o[1]], mk, mfc="none", mec=c, ms=1.15 * big, mew=mew, zorder=7)   # nodes an earlier group also holds: an outline, so the mark under it still shows
    for q in arrows:
        c = q["c"]
        if q["dir"] is not None: ax.annotate("", xy=q["head"], xytext=q["tail"], zorder=8, arrowprops=dict(arrowstyle="-|>", color=c, lw=2.0, ls="--" if q["dash"] else "-", mutation_scale=14))
        else: ax.plot(*q["head"], "o", mfc="white", mec=c, ms=11, mew=1.8, zorder=8); ax.plot(*q["head"], "." if q["towards"] else "x", color=c, ms=6, mew=1.8, zorder=9)   # along the view: towards you is a dot in a circle, away is a cross in a circle
        if not q["label"]: continue
        x, y, ha, va = q["text"]
        if getattr(ax, "_turn", False): ha = {"left": "right", "right": "left"}.get(ha, ha); va = {"top": "bottom", "bottom": "top"}.get(va, va)   # the label still stands clear of the part on a turned panel
        if q["leader"]: ax.plot([q["tail"][0], x], [q["tail"][1], y], "-", color=c, lw=0.9, zorder=7, path_effects=HALO)
        ax.text(x, y, q["label"], ha=ha, va=va, fontsize=8, color=c, weight="bold", zorder=12, bbox=BOX)

def _silhouette(ax, solid, a, h, colour="#d9d9d9"):
    o = [i for i in range(3) if i != a]; lo = solid.min(0); i = np.round((solid[:, o[0]] - lo[o[0]]) / h).astype(int); k = np.round((solid[:, o[1]] - lo[o[1]]) / h).astype(int)
    img = np.zeros((i.max() + 1, k.max() + 1)); img[i, k] = 1
    ax.imshow(np.where(img.T > 0, 1.0, np.nan), origin="lower", extent=_extent(solid, o, h), cmap=matplotlib.colors.ListedColormap([colour]), vmin=0, vmax=1, zorder=1)
    ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)"); ax.set_aspect("equal")

def _extent(P, o, h): return [P[:, o[0]].min() - h / 2, P[:, o[0]].max() + h / 2, P[:, o[1]].min() - h / 2, P[:, o[1]].max() + h / 2]

def _legend(groups, react=None, scale=1.0):
    return [Line2D([], [], **(dict(ls="-", lw=1.3) if q["kind"] in ("keep", "modifier") else dict(marker=MARK[q["kind"]], ls="", ms=7)), color=c,
                   label=_describe(q, float(np.linalg.norm(react[q["name"]])) * scale if react and q["name"] in react and q["kind"] != "force" else None)) for q, c in zip(groups, colours(groups))]

def setup(S, path, title=""):
    """The part in light grey from three sides and one angle, with every support and load group drawn on it. Written
    before the solve, so it is the place to check the case says what was meant."""
    groups, solid, bounds, h = S["groups"], S["solid"], S["bounds"], S["grid_mm"]; cols = colours(groups)
    V = {a: dict(ext=_extent(solid, [i for i in range(3) if i != a], h), arrows=_arrows(groups, a, bounds)) for a in (2, 1, 0)}
    for v in V.values(): v["lim"] = _limits(v["ext"], v["arrows"])
    # the view along z sits over the one along y (same x across), and the one along x sits beside that (same z up), so one
    # scale fits all three and each fills its cell; the angled view takes the corner left over, never less than 0.4 of a side
    wide = [V[2]["lim"][1] - V[2]["lim"][0], V[0]["lim"][1] - V[0]["lim"][0]]; tall = [V[2]["lim"][3] - V[2]["lim"][2], V[1]["lim"][3] - V[1]["lim"][2]]
    wide = [max(w, 0.4 * max(wide)) for w in wide]; tall = [max(t, 0.4 * max(tall)) for t in tall]; rows = len(groups) if len(groups) < 4 else (len(groups) + 1) // 2
    fig = plt.figure(figsize=(12.5, float(np.clip(10.5 * sum(tall) / sum(wide), 5.5, 10.0)) + 1.3 + 0.2 * rows), layout="constrained"); gs = fig.add_gridspec(2, 2, width_ratios=wide, height_ratios=tall)
    for a, cell in ((2, gs[0, 0]), (1, gs[1, 0]), (0, gs[1, 1])):
        ax = V[a]["ax"] = fig.add_subplot(cell); _silhouette(ax, solid, a, h); ax.set_title(f"looking along {'xyz'[a]}, from the +{'xyz'[a]} side" + (TURNED if _turned(groups, a) else ""), fontsize=9); _fit(ax, V[a]["lim"], _turned(groups, a))
    ax = fig.add_subplot(gs[0, 1], projection="3d"); P = solid[::max(1, len(solid) // 6000)]; ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=4, color="#8c8c8c", alpha=0.55, linewidths=0, depthshade=False)
    span = float(max(np.asarray(bounds[1]) - np.asarray(bounds[0]))); box = np.array(bounds, float)
    for q, c in zip(groups, cols):
        X = q["_at"][::max(1, len(q["_at"]) // 1500)]; ax.scatter(X[:, 0], X[:, 1], X[:, 2], s=9, color=c, marker=MARK[q["kind"]], depthshade=False)
        v, label = _vector(q)
        if v is not None and np.linalg.norm(v) > 0:
            v = v / np.linalg.norm(v); L = 0.2 * span; t = q["_at"].mean(0) - L * v; ax.quiver(*t, *(L * v), color=c, lw=2.2, arrow_length_ratio=0.25); box = np.array([np.minimum(box[0], t), np.maximum(box[1], t)])
            if label: ax.text(*t, label, color=c, fontsize=8, weight="bold")
    for d, f in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)): f(box[0][d], box[1][d])
    dn = _down(groups) or (2, -1.0); ax.view_init(22, -55, vertical_axis="xyz"[dn[0]])            # before the box aspect, which is set for the axis that is up
    if dn[1] > 0: (ax.invert_xaxis, ax.invert_yaxis, ax.invert_zaxis)[dn[0]]()
    ax.set_box_aspect(box[1] - box[0], zoom=1.1); ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.set_title("from an angle" + (", the load pointing down" if dn != (2, -1.0) else ""), fontsize=9)
    for d, axis in enumerate((ax.xaxis, ax.yaxis, ax.zaxis)): axis.set_major_locator(matplotlib.ticker.MaxNLocator(6 if box[1][d] - box[0][d] > 0.4 * span else 3))   # a short axis gets few numbers, or they run together   # each axis as long as the part is, so a thin part is not lost in a cube
    fig.legend(handles=_legend(groups), loc="outside lower center", ncol=1 if len(groups) < 4 else 2, fontsize=8.5, frameon=False, title_fontsize=8,
               title="filled mark = near side, hollow = far side; an outline round another mark = both groups hold those nodes.\nForce arrow: head at the centre of the patch the force is spread over.  Push-only arrow: the way the support pushes the part.")
    fig.suptitle(title or "supports and loads as placed (before solving)", fontsize=11)
    fig.draw_without_rendering()                                            # the labels need the scale and the scale needs the room the labels take: lay out, place, lay out again
    for v in V.values(): v["lim"] = _place(v["arrows"], v["ext"], v["lim"], _scale(v["ax"])); _fit(v["ax"], v["lim"])
    fig.draw_without_rendering()
    for a, v in V.items(): draw_groups(v["ax"], groups, a, bounds, h, _scale(v["ax"]), v["arrows"])
    fig.savefig(path, dpi=110); plt.close(fig)

def table(S):
    """The same as text: one line per group."""
    rows = [("group", "what", "nodes", "area mm2", "centre mm", "extent mm", "on faces")]
    for q in S["groups"]: rows.append((q["name"], _describe(q).split(": ", 1)[1].rsplit(", ", 1)[0], str(q["nodes"]), f"{q['area_mm2']:g}", str(q["centre_mm"]), f"{q['box_mm'][0]} to {q['box_mm'][1]}", ", ".join(q["on_faces"]) or "none"))
    w = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]; return "\n".join("  ".join(c.ljust(w[i]) for i, c in enumerate(r)).rstrip() for r in rows)

def spot_text(q):
    """One hot spot as the keys of the map and the 3D view list it."""
    return f"hot spot, {q['kind']}" + (f": reaches its limit at {q['spot_N']:g} N" if "spot_N" in q else "") + (", sets first failure" if q.get("sets_headline") else "")

def weak_text(res): return f"weakest small place: reaches its limit at {res['weakest_spot_N']:g} N"

def _rings(ax, spots, weak, s):
    """Numbered rings on the hot spots (several at one place in this view share a ring) and a diamond on the weakest
    small place; where that is a hot spot too, the diamond is its ring. Both are open in the middle: the colour under
    them is the thing being pointed at."""
    two = dict(mfc="none", ls=""); at = []
    for n, p in spots:
        g = next((g for g in at if np.linalg.norm(g[1] - p) < 2 * RING / s), None)
        if g: g[0].append(n)
        else: at.append(([n], p))
    if weak is not None: ax.plot(*weak, "D", ms=2 * RING + 1, mec="black", mew=3.2, zorder=13, **two); ax.plot(*weak, "D", ms=2 * RING + 1, mec="white", mew=1.6, zorder=13, **two)
    for ns, p in at:
        same = weak is not None and np.linalg.norm(p - weak) < RING / s
        if not same: ax.plot(*p, "o", ms=2 * RING, mec="black", mew=3.2, zorder=14, **two); ax.plot(*p, "o", ms=2 * RING, mec="white", mew=1.6, zorder=14, **two)
        others = [q for _, q in at if q is not p] + ([weak] if weak is not None and not same else []); far = lambda d: min([np.linalg.norm(p + np.array(d) * (RING + 7) / s - q) for q in others] or [np.inf])
        d = max(((1, 1), (-1, 1), (1, -1), (-1, -1)), key=far)               # the number goes on the corner furthest from the other rings
        if getattr(ax, "_turn", False): d = (-d[0], -d[1])                    # offsets are on the page, and the page is turned
        ax.annotate(",".join(str(n) for n in ns), xy=p, xytext=((RING + 1) * d[0], (RING + 1) * d[1]), textcoords="offset points", ha="left" if d[0] > 0 else "right", va="bottom" if d[1] > 0 else "top",
                    fontsize=7.5, weight="bold", color="black", zorder=15, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="black", lw=0.5))

def maps(res, path, view=None, scale=1.0, title=""):
    """The two failure indices, worst value along the view. view: an axis, or None for the part's thinnest one. Each hot
    spot is ringed and numbered on the panel for the way it fails, and listed under the picture."""
    f = res["_fields"]; ec = f["ec"]; S = f.get("setup"); view = view or (thinnest(S["bounds"]) if S else "y"); a = "xyz".index(view); o = [i for i in range(3) if i != a]; h = res["grid_mm"]
    i = np.round((ec[:, o[0]] - ec[:, o[0]].min()) / h).astype(int); k = np.round((ec[:, o[1]] - ec[:, o[1]].min()) / h).astype(int); groups = S["groups"] if S else []; ext = _extent(ec, o, h)
    arrows = _arrows(groups, a, S["bounds"]) if S else []; lim = _limits(ext, arrows) if S else ext; hot = res.get("hot_spots", []); sens = res.get("sensitivity", {})
    weak = np.array(res["weakest_spot_at_mm"], float)[o] if res.get("weakest_spot_at_mm") else None; avoid = [np.array(q["at_mm"], float)[o] for q in hot] + ([weak] if weak is not None else [])
    lines = _legend(groups, res.get("reactions_N", {}), scale)
    for n, q in enumerate(hot): lines.append(Line2D([], [], marker=f"${n + 1}$", ls="", color="black", ms=7, label=spot_text(q)))
    if weak is not None: lines.append(Line2D([], [], marker="D", ls="", mfc="none", mec="black", ms=7, label=weak_text(res)))
    if sens.get("add"): lines.append(Line2D([], [], color="#39ff14", lw=2, label="add plastic here"))
    if sens.get("remove"): lines.append(Line2D([], [], color="#00e5ff", lw=2, ls="--", label="plastic doing little: remove"))
    shape = (lim[3] - lim[2]) / (lim[1] - lim[0]); stack = shape < 0.6; rows = len(lines) if len(lines) < 4 else (len(lines) + 1) // 2   # a long low part gets its two panels one over the other, so each is as wide as the page
    tall = 2 * float(np.clip(9.3 * shape, 1.3, 3.4)) + 0.9 if stack else float(np.clip(4.4 * shape, 2.6, 6.5))
    fig, axs = plt.subplots(2 if stack else 1, 1 if stack else 2, figsize=(11, tall + 1.1 + 0.2 * rows), layout="constrained")
    for ax, key, name in zip(axs, ("fi_in", "fi_il"), ("along layers", "between layers")):
        img = np.full((i.max() + 1, k.max() + 1), np.nan); np.fmax.at(img, (i, k), np.where(f["ok"], f[key], 0) * scale)
        im = ax.imshow(img.T, origin="lower", cmap="turbo", vmin=0, vmax=1, extent=ext, zorder=1); ax.set_title(name, fontsize=10); ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)"); _fit(ax, lim, _turned(groups, a))
    if lines: fig.legend(handles=lines, loc="outside lower center", ncol=1 if len(lines) < 4 else 2, fontsize=8, frameon=False, title_fontsize=8,
                         title="filled mark = near side, hollow = far side" + ("; a numbered ring is on the panel for the way that spot fails" if hot else ""))
    fig.suptitle((title + ", " if title else "") + f"build {res['build_axis']}, looking along {view} from +{view}" + (TURNED if _turned(groups, a) else ""), fontsize=10)
    fig.colorbar(im, ax=list(axs), fraction=0.03, pad=0.02, shrink=0.9).set_label("stress over strength at the first-failure load (1 = first failure)", fontsize=8)
    fig.draw_without_rendering(); s = _scale(axs[0])                         # lay out, give the labels their room, lay out again: see setup
    if S: lim = _place(arrows, ext, lim, s, avoid); [_fit(ax, lim) for ax in axs]; fig.draw_without_rendering(); s = _scale(axs[0])
    for ax, kind in zip(axs, ("in-layer", "between layers")):
        if S: draw_groups(ax, groups, a, S["bounds"], h, s, arrows, outline="white")
        else: ax.plot(f["marks"][:, o[0]], f["marks"][:, o[1]], ".", color="white", ms=1.5); ax.plot(f["loads"][:, o[0]], f["loads"][:, o[1]], ".", color="magenta", ms=1.5)
        tags = []
        for what, ls, c in (("add", "-", "#39ff14"), ("remove", "--", "#00e5ff")):         # where the sensitivity map says to add plastic, and where to take it away
            for q in sens.get(what, []):
                (x0, x1), (y0, y1) = [(max(q["box_mm"][0][j], ext[2 * n]), min(q["box_mm"][1][j], ext[2 * n + 1])) for n, j in enumerate(o)]
                ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], "-", color="black", lw=3.4, zorder=10); ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], ls, color=c, lw=2.0, zorder=11)
                w = (0.62 * 7.5 * (len(what) + 2) + 4) / s; t = 13 / s; r = 1.3 * RING / s                                   # the tag takes the first corner of its box where it covers no hot spot and no earlier tag, else it sits on top of the box
                rect = lambda x, y, ha, va: (x - (w if ha == "right" else 0), x + (w if ha == "left" else 0), y - (t if va == "top" else 0), y + (t if va == "bottom" else 0))
                def gone(v): x0, x1, y0, y1 = rect(*v); return any(x0 - r < p[0] < x1 + r and y0 - r < p[1] < y1 + r for p in avoid) or any(x0 < u[1] and u[0] < x1 and y0 < u[3] and u[2] < y1 for u in tags)
                v = next((v for v in ((x0, y1, "left", "top"), (x1, y1, "right", "top"), (x0, y0, "left", "bottom"), (x1, y0, "right", "bottom")) if not gone(v)), (x0, y1, "left", "bottom")); tags.append(rect(*v))
                ax.text(v[0], v[1], " " + what + " ", color="black", fontsize=7.5, weight="bold", va=v[3], ha=v[2], zorder=12, bbox=dict(boxstyle="square,pad=0.1", fc=c, ec="none"))
        _rings(ax, [(n + 1, np.array(q["at_mm"], float)[o]) for n, q in enumerate(hot) if q["kind"] == kind], weak, s)
    fig.savefig(path, dpi=110); plt.close(fig)
