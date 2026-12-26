"""Look at a mesh before writing a case: bounds, holes on each outer face, three labelled views."""
import numpy as np, scipy.ndimage as ndi, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from .voxelise import load, voxelise
from . import sections, fea

def holes(solid, lo, h, depth=2.0, rmin=0.8, rmax=8.0):
    """Round holes opening on each bounding face: centre in mesh coordinates, diameter at the face."""
    out = []; d = max(1, int(round(depth / h)))
    for a in range(3):
        o = [i for i in range(3) if i != a]
        for side in ("min", "max"):
            slab = np.take(solid, range(min(d, solid.shape[a])) if side == "min" else range(max(solid.shape[a] - d, 0), solid.shape[a]), axis=a).any(a)
            lab, n = ndi.label(ndi.binary_fill_holes(slab) & ~slab)
            for i in range(1, n + 1):
                ii, jj = np.nonzero(lab == i); r = (len(ii) * h * h / np.pi) ** 0.5
                if rmin <= r <= rmax and abs(np.ptp(ii) - np.ptp(jj)) <= 2 and len(ii) / ((np.ptp(ii) + 1) * (np.ptp(jj) + 1)) > 0.55:
                    c = [None, None, None]; c[o[0]] = round(float(lo[o[0]] + (ii.mean() + 0.5) * h), 1); c[o[1]] = round(float(lo[o[1]] + (jj.mean() + 0.5) * h), 1)
                    out.append(dict(face=f"{'xyz'[a]} {side}", axis="xyz"[a], center=c, diameter_mm=round(float((np.ptp(ii) + np.ptp(jj) + 2) * h / 2), 1), diameter_is_within_mm=round(h, 2)))
    return out

def inspect(path, obj=None, recentre=False, png=None):
    mesh, info = load(path, obj, recentre); size = mesh.bounds[1] - mesh.bounds[0]; h = float(np.clip(size.min() / 40, 0.3, 0.75))
    solid, lo = voxelise(mesh, h); info.update(size_mm=size.round(2).tolist(), volume_cm3=round(float(mesh.volume) / 1000, 2), watertight=bool(mesh.is_watertight),
                                               thinnest_extent_axis="xyz"[int(size.argmin())], holes=holes(solid, lo, h))
    s = sections.thinnest(mesh); info["thinnest_section"] = s; info.update(sections.suggest(s, float(solid.sum()) * h ** 3, fea.solve_rate()))     # the grid's volume: bodies that overlap count once
    try:
        from .profile import profile; info["profile"] = profile(mesh)          # slots and inside bends, with the coordinates the hook load cases ask for
    except Exception as e: info["profile"] = dict(error=f"no profile: {e}")   # a mesh that will not section cleanly still gets the rest of the report
    if png:
        fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
        for ax, a in zip(axs, (2, 1, 0)):
            o = [i for i in range(3) if i != a]; ext = [lo[o[0]], lo[o[0]] + h * solid.shape[o[0]], lo[o[1]], lo[o[1]] + h * solid.shape[o[1]]]
            ax.imshow(solid.sum(a).T, origin="lower", extent=ext, cmap="viridis"); ax.set_xlabel("xyz"[o[0]] + " (mm)"); ax.set_ylabel("xyz"[o[1]] + " (mm)"); ax.set_title(f"looking along {'xyz'[a]} (brighter = more material)", fontsize=9)
        fig.savefig(png, dpi=90, bbox_inches="tight"); plt.close(fig)
    return info
