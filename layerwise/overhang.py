"""Does a build orientation need supports? Read off the voxel grid, layer by layer, without a slicer.

A cell is unsupported when it is above the first layer and nothing lies under it within 45 degrees: neither the cell
below nor any of that cell's eight neighbours. A patch of unsupported cells is let through as a bridge when it is no
longer than `bridge_mm` along one direction and has plastic at both ends of that span on its own layer; anything else
counts as overhang. It is a flag for choosing an orientation, not a support plan: the grid cannot see an overhang
smaller than a cell, and a slope just steeper than 45 degrees shows as a row of single cells."""
import numpy as np, scipy.ndimage as ndi

NEEDS = 5.0                                                                    # mm2 of overhang that makes an orientation "needs supports"

def area(solid, h, b, bridge_mm=10.0):
    """solid: bool grid of one part. b: build axis index (plus is up). Returns unsupported area in mm2, less bridges."""
    s = np.moveaxis(np.asarray(solid, bool), b, 2); under = ndi.maximum_filter(s, size=(3, 3, 1), mode="constant", cval=0)
    bad = np.zeros_like(s); bad[:, :, 1:] = s[:, :, 1:] & ~under[:, :, :-1]; first = int(np.argmax(s.any((0, 1)))); bad[:, :, first] = False   # the first layer sits on the bed
    total = 0
    for k in np.nonzero(bad.any((0, 1)))[0]:
        lab, n = ndi.label(bad[:, :, k]); lay = s[:, :, k]
        for i, sl in enumerate(ndi.find_objects(lab)):
            reg = lab[sl] == i + 1; cells = int(reg.sum()); bridge = False
            for d in (0, 1):
                if reg.shape[d] * h > bridge_mm: continue
                lo, hi = sl[d].start - 1, sl[d].stop; o = sl[1 - d]; rows = reg.any(d)
                if lo < 0 or hi >= lay.shape[d]: continue
                ends = (lay[lo, o] if d == 0 else lay[o, lo]) & (lay[hi, o] if d == 0 else lay[o, hi])
                if ends[rows].mean() >= 0.8: bridge = True
            if not bridge: total += cells
    return round(float(total * h * h), 1)
