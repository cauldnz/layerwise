"""Projection maps of the two failure indices (worst value along the viewing axis)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

def maps(res, path, view="y", scale=1.0):
    f = res["_fields"]; ec = f["ec"]; a = "xyz".index(view); o = [i for i in range(3) if i != a]; h = res["grid_mm"]
    i = np.round((ec[:, o[0]] - ec[:, o[0]].min()) / h).astype(int); k = np.round((ec[:, o[1]] - ec[:, o[1]].min()) / h).astype(int)
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
    for ax, key, title in zip(axs, ("fi_in", "fi_il"), ("along the layers", "between layers")):
        img = np.full((i.max() + 1, k.max() + 1), np.nan); np.fmax.at(img, (i, k), np.where(f["ok"], f[key], 0) * scale)
        ext = [ec[:, o[0]].min() - h / 2, ec[:, o[0]].max() + h / 2, ec[:, o[1]].min() - h / 2, ec[:, o[1]].max() + h / 2]
        im = ax.imshow(img.T, origin="lower", cmap="turbo", vmin=0, vmax=1, extent=ext); ax.set_title(f"{title} (1 = first failure; white = supports, magenta = load)", fontsize=8); ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)")
        ax.plot(f["marks"][:, o[0]], f["marks"][:, o[1]], ".", color="white", ms=1.5); ax.plot(f["loads"][:, o[0]], f["loads"][:, o[1]], ".", color="magenta", ms=1.5)
        for kind, ls in (("add", "-"), ("remove", "--")):                    # the sensitivity map's regions: solid = add here, dashed = remove here
            for q in res.get("sensitivity", {}).get(kind, []):
                (x0, x1), (y0, y1) = [(q["box_mm"][0][j], q["box_mm"][1][j]) for j in o]; ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], ls, color="white", lw=1.2)
    if res.get("sensitivity"): fig.text(0.45, 0.0, "white box = add plastic here, dashed box = plastic to remove", ha="center", fontsize=8)
    fig.colorbar(im, ax=axs, shrink=0.7); fig.savefig(path, dpi=110, bbox_inches="tight"); plt.close(fig)
