"""Where to add plastic and where to take it away: the solved load case summed onto a coarse grid of blocks.

Two numbers per block. `energy_per_mass`: the block's share of the strain energy over its share of the mass (1 is the
part's average). Strain energy per gram is how much stiffness a gram there buys, so high means add here and low means
that plastic is along for the ride. `peak_utilisation`: stress over strength at the first-failure load (1 = at the
limit), which is what limits strength. A block's `score` is the larger of the two, each scaled to its largest value on
the part. Blocks scoring at least 0.75 that touch are joined into one "add" region. Blocks with both numbers under
0.25 that touch, and carry no support or load, are joined into one "remove" region. Plastic within `exclude_radius`
of a support or load is left out of both numbers, as it is in the strength check.

Each axis is cut into whole blocks of equal size, so a symmetric part gets symmetric blocks. The sums are then made a
second time with the blocks moved half a block along every axis. An add or remove region is reported only if the
second cut finds one of the same kind overlapping it; the rest are listed under `unstable`, because a verdict that
depends on where a block edge falls is not about the design. Parts marked as fixtures are left out. Blocks touching a
`keep` region are never offered for removal."""
import numpy as np, scipy.ndimage as ndi

ADD, REMOVE = 0.75, 0.25

def _cut(M, b, half):
    """Block index per element and block edges per axis: nb whole blocks along each axis, moved half a block if `half`."""
    n = np.asarray(M.n); nb = np.maximum(1, np.round(n * M.h / b).astype(int)); sh = (np.round(0.5 * n / nb).astype(int) if half else np.zeros(3, int)) * (nb > 1)
    ijk = np.stack([((np.asarray(M.eijk[d]) + sh[d]) * nb[d]) // n[d] for d in range(3)], 1)
    edges = [M.lo[d] + M.h * np.clip(np.ceil(np.arange(nb[d] + (2 if sh[d] else 1)) * n[d] / nb[d]) - sh[d], 0, n[d]) for d in range(3)]
    return ijk, edges

def regions(M, u, work, near, busy, names, util_scale, block=None, top=3, skip=(), keep=None):
    """M, u: the model and its solution. work: failure index per element at the applied load. near: elements beside a
    support or load. busy: nodes that carry a load or a support reaction. skip: indices of parts to leave out (fixtures).
    keep: nodes of regions with a job the load case does not show. Returns (summary for results.json, blocks)."""
    h = M.h; b = float(block or max((np.asarray(M.n) * h).max() / 6, 3 * h))
    ue = u[M.dofs]; printed = ~np.isin(M.ebody, list(skip)); live = ~near & printed; en = np.zeros(len(ue))
    for c, K in enumerate(M.Kc): w = M.ecls == c; en[w] = 0.5 * ((ue[w] @ K) * ue[w]).sum(1)                 # strain energy, each element with its own class's stiffness
    en *= live; em = np.where(M.shell[M.eijk], 1.0, np.array([q["pr"]["infill"] for q in M.parts])[M.ebody])   # grams: each part's own density and infill
    em *= (np.array(M.part_mass) / np.bincount(M.ebody, em, len(M.parts)))[M.ebody]; em *= M.mass / em.sum(); em *= printed; total = float(em.sum())
    kept_e = keep[M.en].any(1) if keep is not None else np.zeros(len(ue), bool)
    def cut(half):
        ijk, edges = _cut(M, b, half); shape = (len(names), *(ijk.max(0) + 1)); at = (M.ebody, *ijk.T)
        grid = lambda w: np.bincount(np.ravel_multi_index(at, shape), w, int(np.prod(shape))).reshape(shape)
        E = grid(en) / max(en.sum(), 1e-300); m = grid(em); held = grid(busy[M.en].any(1)) > 0; kept = grid(kept_e) > 0; peak = np.zeros(shape); np.maximum.at(peak, at, work * live * util_scale)
        dens = E / np.maximum(m, 1e-300) * m.sum(); score = np.maximum(dens / max(dens.max(), 1e-300), peak / max(peak.max(), 1e-300))
        def row(w):                                                            # one block, or several joined
            ix = np.argwhere(w); lo = [edges[d][ix[:, d + 1].min()] for d in range(3)]; hi = [edges[d][ix[:, d + 1].max() + 1] for d in range(3)]
            return dict(box_mm=[[round(float(v), 2) for v in lo], [round(float(v), 2) for v in hi]], part=names[int(ix[0, 0])], mass_g=round(float(m[w].sum()), 3),
                        energy_share=round(float(E[w].sum()), 4), energy_per_mass=round(float(E[w].sum() / m[w].sum() * m.sum()), 2), peak_utilisation=round(float(peak[w].max()), 2),
                        score=round(float(score[w].max()), 3), holds_support_or_load=bool(held[w].any()), **({"kept": True} if kept[w].any() else {}))
        def joined(pool, add):
            st = np.zeros((3, 3, 3, 3), bool); st[1] = ndi.generate_binary_structure(3, 2); lab, k = ndi.label(pool, structure=st); out = [row(lab == i + 1) for i in range(k)]   # blocks sharing a face or an edge, never across parts
            for q in out: q["verdict"] = (f"add here: {q['energy_share']:.0%} of the strain energy in {q['mass_g'] / total:.0%} of the mass, peak {q['peak_utilisation']:.2f} of the failure limit" if add else
                                          f"remove here: {q['mass_g'] / total:.0%} of the mass carries {q['energy_share']:.1%} of the strain energy, peak {q['peak_utilisation']:.2f} of the failure limit")
            return sorted(out, key=lambda q: -q["score"] if add else q["energy_per_mass"])
        big = m >= 0.25 * np.median(m[m > 0])                                 # a sliver of a block is not worth a verdict
        blocks = [row(np.arange(m.size).reshape(shape) == i) for i in np.flatnonzero(m > 0)]
        return joined(big & (score >= ADD), True), joined(big & (dens < REMOVE) & (peak < REMOVE) & ~held & ~kept, False), blocks, edges
    add, rem, blocks, edges = cut(False); add2, rem2, _, _ = cut(True)
    meet = lambda p, q: p["part"] == q["part"] and all(p["box_mm"][0][d] < q["box_mm"][1][d] - 1e-9 and q["box_mm"][0][d] < p["box_mm"][1][d] - 1e-9 for d in range(3))
    firm = lambda mine, theirs: ([p for p in mine if any(meet(p, q) for q in theirs)], [dict(p, verdict=p["verdict"] + " (only with the blocks cut this way: not a firm finding)") for p in mine if not any(meet(p, q) for q in theirs)])
    (add, shaky_a), (rem, shaky_r) = firm(add, add2), firm(rem, rem2)
    return dict(block_mm=[round(float(e[1] - e[0]), 2) for e in edges], add=add[:top], remove=rem[:top], unstable=(shaky_a + shaky_r)[:2 * top]), blocks
