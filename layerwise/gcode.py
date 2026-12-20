"""The print as the slicer made it: G-code laid onto the voxel grid by the Rust core (core/src/gcode.rs).

read() gives, per cell, the volume of wall, skin and sparse infill plastic. as_sliced() turns that into what the solver
needs: which cells are shell, and how full the rest are. Needs the core: cd core && cargo build --release."""
import json, os, subprocess, tempfile, numpy as np
from . import fea

def read(path, h):
    exe = fea.core_path()
    if not exe: raise RuntimeError("reading G-code needs the Rust core: cd core && cargo build --release")
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "grid.bin"); run = subprocess.run([exe, "gcode", path, str(h), out], capture_output=True, text=True)
        if run.returncode != 0: raise RuntimeError("G-code reader failed: " + run.stderr[-400:])
        raw = open(out, "rb").read()
    info = json.loads(run.stdout); n = np.frombuffer(raw, "<u4", 3, 4).astype(int); lo = np.frombuffer(raw, "<f8", 3, 16); a = np.frombuffer(raw, "<f4", offset=48).reshape(5, *n)
    return dict(n=n, lo=lo.copy(), h=h, wall=a[0], skin=a[1], infill=a[2], cos2=a[3], sin2=a[4], info=info)

def as_sliced(g, shell_at=0.5):
    """(solid, shell, fill): cells with plastic, cells that are mostly wall or skin, and each cell's fill (0 to 1)."""
    cell = g["h"] ** 3; dense = (g["wall"] + g["skin"]) / cell; fill = np.clip((g["wall"] + g["skin"] + g["infill"]) / cell, 0, 1)
    return fill > 0.02, dense >= shell_at, fill

def bead_bins(g, shell, aligned_at=0.8):
    """Per cell: the bead direction bin (fea.BINS over 180 degrees, as the slicer sees it), or -1 where the cell is not
    shell or its plastic has no one direction. Alignment is |volume-weighted mean of (cos 2a, sin 2a)|: 1 when every
    path in the cell runs one way, 0 for a +45/-45 stack. Also returns the share of shell cells that are aligned."""
    vol = g["wall"] + g["skin"] + g["infill"]; A = np.hypot(g["cos2"], g["sin2"]) / np.maximum(vol, 1e-12)
    ok = shell & (A >= aligned_at); k = np.round(0.5 * np.arctan2(g["sin2"], g["cos2"]) / (np.pi / fea.BINS)).astype(int) % fea.BINS
    return np.where(ok, k, -1).astype(np.int8), round(float(ok.sum() / max(shell.sum(), 1)), 3)
