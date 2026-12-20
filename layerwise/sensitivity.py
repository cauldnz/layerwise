"""Where to add plastic and where to take it away: the solved load case summed onto a coarse grid of blocks.

Two numbers per block. `energy_per_mass`: the block's share of the strain energy over its share of the mass (1 is the
part's average). Strain energy per gram is how much stiffness a gram there buys, so high means add here and low means
that plastic is along for the ride. `peak_utilisation`: stress over strength at the first-failure load (1 = at the
limit), which is what limits strength. A block's `score` is the larger of the two, each scaled to its largest value on
the part. Blocks scoring at least 0.75 that touch are joined into one "add" region. Blocks with both numbers under
0.25 that touch, and carry no support or load, are joined into one "remove" region. Plastic within `exclude_radius`
of a support or load is left out of both numbers, as it is in the strength check."""
import numpy as np, scipy.ndimage as ndi

ADD, REMOVE = 0.75, 0.25

def regions(M, u, work, near, busy, names, util_scale, block=None, top=3):
    """M, u: the model and its solution. work: failure index per element at the applied load. near: elements beside a
    support or load. busy: nodes that carry a load or a support reaction. Returns (summary for results.json, blocks)."""
    h = M.h; b = max(1, round(float(block or max((M.n * h).max() / 6, 3 * h)) / h)) * h           # whole cells per block
    ue = u[M.dofs]; live = ~near; en = np.zeros(len(ue))
    for c, K in enumerate(M.Kc): w = M.ecls == c; en[w] = 0.5 * ((ue[w] @ K) * ue[w]).sum(1)                 # strain energy, each element with its own class's stiffness
    en *= live; em = np.where(M.shell[M.eijk], 1.0, np.array([q["pr"]["infill"] for q in M.parts])[M.ebody])   # grams: each part's own density and infill
    em *= (np.array(M.part_mass) / np.bincount(M.ebody, em, len(M.parts)))[M.ebody]; em *= M.mass / em.sum()
    ijk = np.floor((M.ec - M.lo) / b + 1e-9).astype(int); shape = (len(names), *(ijk.max(0) + 1)); at = (M.ebody, *ijk.T)
    grid = lambda w: np.bincount(np.ravel_multi_index(at, shape), w, int(np.prod(shape))).reshape(shape)
    E = grid(en) / max(en.sum(), 1e-300); m = grid(em); held = grid(busy[M.en].any(1)) > 0; peak = np.zeros(shape); np.maximum.at(peak, at, work * live * util_scale)
    dens = E / np.maximum(m, 1e-300) * m.sum(); score = np.maximum(dens / max(dens.max(), 1e-300), peak / max(peak.max(), 1e-300))
    def row(w):                                                                # one block, or several joined
        ix = np.argwhere(w); lo = M.lo + b * ix[:, 1:].min(0); hi = np.minimum(M.lo + b * (ix[:, 1:].max(0) + 1), M.lo + M.n * h)
        return dict(box_mm=[[round(float(v), 2) for v in lo], [round(float(v), 2) for v in hi]], part=names[int(ix[0, 0])], mass_g=round(float(m[w].sum()), 3),
                    energy_share=round(float(E[w].sum()), 4), energy_per_mass=round(float(E[w].sum() / m[w].sum() * m.sum()), 2), peak_utilisation=round(float(peak[w].max()), 2),
                    score=round(float(score[w].max()), 3), holds_support_or_load=bool(held[w].any()))
    blocks = [row(np.arange(m.size).reshape(shape) == i) for i in np.flatnonzero(m > 0)]
    def joined(pool, add):
        lab, k = ndi.label(pool, structure=ndi.generate_binary_structure(4, 1) & (np.arange(3) == 1).reshape(3, 1, 1, 1)); out = [row(lab == i + 1) for i in range(k)]   # never across parts
        for q in out: q["verdict"] = (f"add here: {q['energy_share']:.0%} of the strain energy in {q['mass_g'] / M.mass:.0%} of the mass, peak {q['peak_utilisation']:.2f} of the failure limit" if add else
                                      f"remove here: {q['mass_g'] / M.mass:.0%} of the mass carries {q['energy_share']:.1%} of the strain energy, peak {q['peak_utilisation']:.2f} of the failure limit")
        return sorted(out, key=lambda q: -q["score"] if add else q["energy_per_mass"])[:top]
    big = m >= 0.25 * np.median(m[m > 0])                                     # a sliver of a block is not worth a verdict
    return dict(block_mm=round(float(b), 2), add=joined(big & (score >= ADD), True), remove=joined(big & (dens < REMOVE) & (peak < REMOVE) & ~held, False)), blocks
