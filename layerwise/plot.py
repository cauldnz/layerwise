"""Projection maps of the two failure indices (worst value along the viewing axis)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

def maps(res, path, view="y", scale=1.0):
    f = res["_fields"]; ec = f["ec"]; a = "xyz".index(view); o = [i for i in range(3) if i != a]; h = res["grid_mm"]
    i = np.round((ec[:, o[0]] - ec[:, o[0]].min()) / h).astype(int); k = np.round((ec[:, o[1]] - ec[:, o[1]].min()) / h).astype(int)
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
    for ax, key, title in zip(axs, ("fi_in", "fi_il"), ("along the layers", "between layers")):
        img = np.full((i.max() + 1, k.max() + 1), np.nan); np.fmax.at(img, (i, k), np.where(f["ok"], f[key], 0) * scale)
        im = ax.imshow(img.T, origin="lower", cmap="turbo", vmin=0, vmax=1); ax.set_title(f"{title} (1 = first failure)", fontsize=9); ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=axs, shrink=0.7); fig.savefig(path, dpi=110, bbox_inches="tight"); plt.close(fig)
