"""The print as the slicer made it: G-code laid onto the voxel grid by the Rust core (core/src/gcode.rs).

read() gives, per cell, the volume of wall, skin and sparse infill plastic. as_sliced() turns that into what the solver
needs: which cells are shell, and how full the rest are. local_fill() gives each cell its own infill density. Needs the core: cd core && cargo build --release."""
import json, os, re, subprocess, tempfile, numpy as np
from . import fea

def print_time_min(path):
    """The slicer's own estimate of print time in minutes, from the comment it writes in the file (Bambu Studio and Orca
    near the top, PrusaSlicer near the end), or None. It is for the speeds in the settings the file was sliced with."""
    with open(path, "rb") as f:
        head = f.read(6000); f.seek(0, 2); size = f.tell(); f.seek(max(0, size - 60000)); text = (head + b"\n" + f.read()).decode("utf8", "ignore")
    m = re.search(r";\s*(?:estimated printing time \(normal mode\)|total estimated time|model printing time)\s*[:=]\s*([^;\n]+)", text)
    if not m: return None
    t = sum(float(x) * {"d": 1440, "h": 60, "m": 1, "s": 1 / 60}[u] for x, u in re.findall(r"(\d+(?:\.\d+)?)\s*([dhms])", m.group(1)))
    return round(t, 1) if t > 0 else None

def read(path, h, shift=0.0):
    exe = fea.core_path()
    if not exe: raise RuntimeError("reading G-code needs the Rust core: cd core && cargo build --release")
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "grid.bin"); run = subprocess.run([exe, "gcode", path, str(h), out] + ([str(shift)] if shift else []), capture_output=True, text=True)
        if run.returncode != 0: raise RuntimeError("G-code reader failed" + (" (a grid shift needs a core built from this checkout: cd core && cargo build --release)" if shift else "") + ": " + run.stderr[-400:])
        raw = open(out, "rb").read()
    info = json.loads(run.stdout); info["print_time_min"] = print_time_min(path); n = np.frombuffer(raw, "<u4", 3, 4).astype(int); lo = np.frombuffer(raw, "<f8", 3, 16); a = np.frombuffer(raw, "<f4", offset=48).reshape(5, *n)
    return dict(n=n, lo=lo.copy(), h=h, wall=a[0], skin=a[1], infill=a[2], cos2=a[3], sin2=a[4], info=info)

def as_sliced(g, shell_at=0.5):
    """(solid, shell, fill): cells with plastic, cells that are mostly wall or skin, and each cell's fill (0 to 1)."""
    cell = g["h"] ** 3; dense = (g["wall"] + g["skin"]) / cell; fill = np.clip((g["wall"] + g["skin"] + g["infill"]) / cell, 0, 1)
    return fill > 0.02, dense >= shell_at, fill

MAX_SHARE = 1.5   # a cell may stand for up to half a cell more wall than it holds: the plastic moved in from outside the grid's part

def onto(v, solid):
    """Per-cell plastic `v` with what lies in cells outside `solid` moved into a solid neighbour (the face neighbours, in
    turn; anything two or more cells out stays put and is lost). The grid's part is the mesh voxelised at cell centres, so
    a face that a cell border runs close to keeps or drops a whole row of cells as the grid moves; the wall plastic in a
    dropped row went with it, and that was most of the grid noise on sliced runs (issue 93)."""
    left = np.where(solid, 0.0, v); v = np.where(solid, v, 0.0)
    for a in range(3):
        for st in (1, -1):
            nb = np.roll(solid, -st, a); mv = left * nb                       # the neighbour at +st along a is part
            edge = [slice(None)] * 3; edge[a] = -1 if st == 1 else 0; mv[tuple(edge)] = 0  # no wrapping round the grid
            v += np.roll(mv, st, a); left = left - mv
    return v

def infill_fill(g, core):
    """The sparse infill's own fill: infill plastic over cell volume, in core cells that hold no wall or skin. Cells that
    straddle the inner wall are left out; counting them made the figure grow with the grid size (issue 82)."""
    cell = g["h"] ** 3; pure = core & ((g["wall"] + g["skin"]) / cell < 0.02)
    if pure.sum() >= 20: return float((g["infill"][pure] / cell).mean())
    return float(np.clip((g["wall"] + g["skin"] + g["infill"])[core] / cell, 0, 1).mean()) if core.any() else 1.0   # too thin to have such cells: every core cell, as before

def local_fill(w, own, part, h, zones=None, line=0.45):
    """(f, solid): each cell's own infill density, as sparse plastic over the room its walls and skins leave, and which cells are
    filled solid. w and own are the wall-and-skin and the sparse infill plastic as shares of a cell. A cell is smaller than the pattern, so
    both are summed over a box round it: 10 mm, or one pitch of a cubic pattern (3 x line / density) if that is more. zones numbers the
    cells of modifiers with infill of their own, and no box reaches across a zone's edge. Bambu Studio calls the plastic of a 100% zone
    sparse infill too, so solid goes by how full a cell and its neighbours are (issues 136 and 138)."""
    from scipy.ndimage import uniform_filter
    odd = lambda mm: max(3, int(round(mm / h)) | 1); room = np.where(part, 1.0 - np.clip(w, 0, 1), 0.0); own = np.where(part, own, 0.0)
    zones = np.zeros(part.shape, int) if zones is None else zones; f = np.zeros(part.shape); solid = np.zeros(part.shape, bool)
    for z in np.unique(zones[part]):
        m = part & (zones == z); R = room * m; O = own * m; k = odd(2.5); room_near = uniform_filter(R, k); near = uniform_filter(O, k) / np.maximum(room_near, 1e-9)
        s = m & (R > 0.02) & (room_near > 0.25) & (near > 0.85) & (O > 0.6 * R); loose = m & ~s; mean = float(O[loose].sum() / max(R[loose].sum(), 1e-9))
        k = odd(np.clip(3 * line / max(mean, 1e-3), 10, 30) / 2 ** 0.5)           # two passes: one box wobbles as strands enter and leave it
        a, b = (uniform_filter(uniform_filter(x * loose, k), k) for x in (O, R))
        f[loose] = np.where(b > 1e-3, a / np.maximum(b, 1e-3), mean)[loose].clip(0, 1); f[s] = 1.0; solid |= s
    return f, solid

def fill_range(f, w, part):
    """Lowest, mean and highest local infill density over the cells that are mostly infill, or None if there are none."""
    v = f[part & (w < 0.5)]; return dict(lowest=round(float(v.min()), 3), mean=round(float(v.mean()), 3), highest=round(float(v.max()), 3)) if len(v) else None

def bead_bins(g, shell, aligned_at=0.8):
    """Per cell: the bead direction bin (fea.BINS over 180 degrees, as the slicer sees it), or -1 where the cell is not
    shell or its plastic has no one direction. Alignment is |volume-weighted mean of (cos 2a, sin 2a)|: 1 when every
    path in the cell runs one way, 0 for a +45/-45 stack. Also returns the share of shell cells that are aligned."""
    vol = g["wall"] + g["skin"] + g["infill"]; A = np.hypot(g["cos2"], g["sin2"]) / np.maximum(vol, 1e-12)
    ok = shell & (A >= aligned_at); k = np.round(0.5 * np.arctan2(g["sin2"], g["cos2"]) / (np.pi / fea.BINS)).astype(int) % fea.BINS
    return np.where(ok, k, -1).astype(np.int8), round(float(ok.sum() / max(shell.sum(), 1)), 3)
