"""Pictures: where the supports and loads landed (setup), and projection maps of the two failure indices (maps).

Both draw every support and load group the same way, in its own colour, under its name from the case:
fixed = squares, push-only = crosses with an arrow for the way the support pushes, spring = diamonds,
a force = dots with one arrow at the centre of its patch labelled in newtons, a set displacement = dots with a
dashed arrow labelled in mm. Seen flat, marks on the far side of the part are hollow and marks on the near side
are filled, so a load on one face is not mistaken for a load through the whole width. An arrow pointing along the
view shows as a circle with a dot (towards you) or a cross (away)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

COLOURS = ["#00a6d6", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00", "#f0e442", "#7f7f7f"]
BOX = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85)
LOAD = "#e6007e"; MARK = dict(fixed="s", push_only="x", spring="D", force="o", displacement="o", keep=".")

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
                keep=lambda: "kept: never offered for removal", force=lambda: "force [" + ", ".join(f"{v:g}" for v in q["force_N"]) + "] N", displacement=lambda: f"moved {q['displacement_mm']} mm")[q["kind"]]()
    return f"{q['name']}: {what}, {q['nodes']} nodes" + (f", {reaction:.0f} N at first failure" if reaction is not None else "")

def colours(groups):
    out = []; k = 0
    for q in groups:
        if q["kind"] in ("force", "displacement"): out.append(LOAD)
        elif q["kind"] == "keep": out.append("#555555")
        else: out.append(COLOURS[k % len(COLOURS)]); k += 1
    return out

def draw_groups(ax, groups, a, bounds, size=1.0, outline=None):
    """Draw every group on a flat view looking along axis a from its plus side."""
    o = [i for i in range(3) if i != a]; mid = 0.5 * (bounds[0][a] + bounds[1][a]); span = float(max(bounds[1][i] - bounds[0][i] for i in o))
    for q, c in zip(groups, colours(groups)):
        X = q["_at"]; near = X[:, a] >= mid; mk = MARK[q["kind"]]; ms = (4.5 if mk != "o" else 3.5) * size; edge = dict(markeredgecolor=outline, markeredgewidth=0.4) if outline else {}
        if mk == "x": ax.plot(X[:, o[0]], X[:, o[1]], mk, color=c, ms=ms, mew=1.0, zorder=5)
        else:
            ax.plot(X[~near, o[0]], X[~near, o[1]], mk, mfc="none", mec=c, ms=ms, mew=0.8, zorder=5)
            ax.plot(X[near, o[0]], X[near, o[1]], mk, color=c, ms=ms, zorder=6, **edge)
        v, label = _vector(q)
        if v is None or not np.linalg.norm(v) > 0: continue
        v = v / np.linalg.norm(v); ctr = X.mean(0); L = 0.16 * span; flat = float(np.hypot(v[o[0]], v[o[1]]))
        if flat > 0.3:                                                        # tail outside the patch, head on it, as a force is drawn
            tail = ctr[o] - L * v[o] / flat; ax.annotate("", xy=ctr[o], xytext=tail, zorder=8, arrowprops=dict(arrowstyle="-|>", color=c, lw=2.0, ls="--" if q["kind"] == "displacement" else "-", mutation_scale=14))
            if label: ax.annotate(label, xy=tail, xytext=tuple(-9 * v[o] / flat), textcoords="offset points", ha="center", va="center", fontsize=8, color=c, weight="bold", zorder=12, bbox=BOX)
        else:                                                                 # along the view: towards you is a dot in a circle, away is a cross in a circle
            ax.plot(*ctr[o], "o", mfc="white", mec=c, ms=11, mew=1.8, zorder=8); ax.plot(*ctr[o], "." if v[a] > 0 else "x", color=c, ms=6, mew=1.8, zorder=9)
            if label: ax.annotate(label + (" towards you" if v[a] > 0 else " away from you"), xy=ctr[o], xytext=(0, 11), textcoords="offset points", ha="center", va="bottom", fontsize=8, color=c, weight="bold", zorder=12, bbox=BOX, annotation_clip=False)

def _room(ax, ext):
    """Leave a margin round the part so arrows that start outside it stay inside the frame."""
    pad = 0.3 * max(ext[1] - ext[0], ext[3] - ext[2]); ax.set_xlim(ext[0] - pad, ext[1] + pad); ax.set_ylim(ext[2] - pad, ext[3] + pad)

def _silhouette(ax, solid, a, h, colour="#d9d9d9"):
    o = [i for i in range(3) if i != a]; lo = solid.min(0); i = np.round((solid[:, o[0]] - lo[o[0]]) / h).astype(int); k = np.round((solid[:, o[1]] - lo[o[1]]) / h).astype(int)
    img = np.zeros((i.max() + 1, k.max() + 1)); img[i, k] = 1
    ext = [lo[o[0]] - h / 2, solid[:, o[0]].max() + h / 2, lo[o[1]] - h / 2, solid[:, o[1]].max() + h / 2]
    ax.imshow(np.where(img.T > 0, 1.0, np.nan), origin="lower", extent=ext, cmap=matplotlib.colors.ListedColormap([colour]), vmin=0, vmax=1, zorder=1)
    ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)"); ax.set_aspect("equal"); _room(ax, ext)

def _legend(groups, react=None, scale=1.0):
    return [Line2D([], [], marker=MARK[q["kind"]], ls="", color=c, ms=7,
                   label=_describe(q, float(np.linalg.norm(react[q["name"]])) * scale if react and q["name"] in react and q["kind"] != "force" else None)) for q, c in zip(groups, colours(groups))]

def setup(S, path, title=""):
    """The part in light grey from three sides and one angle, with every support and load group drawn on it. Written
    before the solve, so it is the place to check the case says what was meant."""
    groups, solid, bounds, h = S["groups"], S["solid"], S["bounds"], S["grid_mm"]; fig = plt.figure(figsize=(12.5, 9.5)); cols = colours(groups)
    for n, a in enumerate((2, 1, 0)):
        ax = fig.add_subplot(2, 2, n + 1); _silhouette(ax, solid, a, h); draw_groups(ax, groups, a, bounds); ax.set_title(f"looking along {'xyz'[a]}, from the +{'xyz'[a]} side", fontsize=9)
    ax = fig.add_subplot(2, 2, 4, projection="3d"); P = solid[::max(1, len(solid) // 6000)]; ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=4, color="#8c8c8c", alpha=0.55, linewidths=0, depthshade=False)
    span = float(max(np.asarray(bounds[1]) - np.asarray(bounds[0])))
    for q, c in zip(groups, cols):
        X = q["_at"][::max(1, len(q["_at"]) // 1500)]; ax.scatter(X[:, 0], X[:, 1], X[:, 2], s=9, color=c, marker=MARK[q["kind"]], depthshade=False)
        v, label = _vector(q)
        if v is not None and np.linalg.norm(v) > 0:
            v = v / np.linalg.norm(v); L = 0.2 * span; t = q["_at"].mean(0) - L * v; ax.quiver(*t, *(L * v), color=c, lw=2.2, arrow_length_ratio=0.25)
            if label: ax.text(*t, label, color=c, fontsize=8, weight="bold")
    ctr = 0.5 * (np.asarray(bounds[0]) + np.asarray(bounds[1]))
    for d, f in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)): f(ctr[d] - span / 2, ctr[d] + span / 2)
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.view_init(22, -55); ax.set_title("from an angle", fontsize=9)
    rows = len(groups) if len(groups) < 4 else (len(groups) + 1) // 2
    fig.legend(handles=_legend(groups), loc="lower center", ncol=1 if len(groups) < 4 else 2, fontsize=8.5, frameon=False,
               title="filled mark = near side, hollow = far side.  Force arrow: head at the centre of the patch the force is spread over.  Push-only arrow: the way the support pushes the part.", title_fontsize=8)
    fig.suptitle(title or "supports and loads as placed (before solving)", fontsize=11); fig.tight_layout(rect=(0, 0.045 + 0.022 * rows, 1, 0.97)); fig.savefig(path, dpi=110); plt.close(fig)

def table(S):
    """The same as text: one line per group."""
    rows = [("group", "what", "nodes", "area mm2", "centre mm", "extent mm", "on faces")]
    for q in S["groups"]: rows.append((q["name"], _describe(q).split(": ", 1)[1].rsplit(", ", 1)[0], str(q["nodes"]), f"{q['area_mm2']:g}", str(q["centre_mm"]), f"{q['box_mm'][0]} to {q['box_mm'][1]}", ", ".join(q["on_faces"]) or "none"))
    w = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]; return "\n".join("  ".join(c.ljust(w[i]) for i, c in enumerate(r)).rstrip() for r in rows)

def maps(res, path, view=None, scale=1.0, title=""):
    """The two failure indices, worst value along the view. view: an axis, or None for the part's thinnest one."""
    f = res["_fields"]; ec = f["ec"]; S = f.get("setup"); view = view or (thinnest(S["bounds"]) if S else "y"); a = "xyz".index(view); o = [i for i in range(3) if i != a]; h = res["grid_mm"]
    i = np.round((ec[:, o[0]] - ec[:, o[0]].min()) / h).astype(int); k = np.round((ec[:, o[1]] - ec[:, o[1]].min()) / h).astype(int)
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.4)); groups = S["groups"] if S else []
    for ax, key, name in zip(axs, ("fi_in", "fi_il"), ("along layers", "between layers")):
        img = np.full((i.max() + 1, k.max() + 1), np.nan); np.fmax.at(img, (i, k), np.where(f["ok"], f[key], 0) * scale)
        ext = [ec[:, o[0]].min() - h / 2, ec[:, o[0]].max() + h / 2, ec[:, o[1]].min() - h / 2, ec[:, o[1]].max() + h / 2]
        im = ax.imshow(img.T, origin="lower", cmap="turbo", vmin=0, vmax=1, extent=ext, zorder=1); ax.set_title(name, fontsize=10); ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)")
        if groups: draw_groups(ax, groups, a, S["bounds"], size=0.8, outline="white")
        else: ax.plot(f["marks"][:, o[0]], f["marks"][:, o[1]], ".", color="white", ms=1.5); ax.plot(f["loads"][:, o[0]], f["loads"][:, o[1]], ".", color="magenta", ms=1.5)
        for kind, ls, c in (("add", "-", "#39ff14"), ("remove", "--", "#00e5ff")):         # where the sensitivity map says to add plastic, and where to take it away
            for q in res.get("sensitivity", {}).get(kind, []):
                (x0, x1), (y0, y1) = [(max(q["box_mm"][0][j], ext[2 * n]), min(q["box_mm"][1][j], ext[2 * n + 1])) for n, j in enumerate(o)]
                ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], "-", color="black", lw=3.4, zorder=10); ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], ls, color=c, lw=2.0, zorder=11)
                ax.text(x0, y1, " " + kind + " ", color="black", fontsize=7.5, weight="bold", va="top", ha="left", zorder=12, bbox=dict(boxstyle="square,pad=0.1", fc=c, ec="none"))
        _room(ax, ext) if groups else (ax.set_xlim(ext[0], ext[1]), ax.set_ylim(ext[2], ext[3]))
    lines = _legend(groups, res.get("reactions_N", {}), scale)
    if res.get("sensitivity", {}).get("add"): lines.append(Line2D([], [], color="#39ff14", lw=2, label="add plastic here"))
    if res.get("sensitivity", {}).get("remove"): lines.append(Line2D([], [], color="#00e5ff", lw=2, ls="--", label="plastic doing little: remove"))
    rows = len(lines) if len(lines) < 4 else (len(lines) + 1) // 2
    if lines: fig.legend(handles=lines, loc="lower center", ncol=1 if len(lines) < 4 else 2, fontsize=8, frameon=False)
    fig.suptitle((title + ", " if title else "") + f"build {res['build_axis']}, looking along {view} from +{view} (filled marks near side, hollow far side)", fontsize=10)
    bottom = 0.12 + 0.032 * rows; fig.subplots_adjust(left=0.06, right=0.89, top=0.9, bottom=bottom, wspace=0.22)
    cb = fig.colorbar(im, cax=fig.add_axes([0.915, bottom + 0.06, 0.014, 0.84 - bottom - 0.06])); cb.set_label("stress over strength at the first-failure load (1 = first failure)", fontsize=8)
    fig.savefig(path, dpi=110); plt.close(fig)
