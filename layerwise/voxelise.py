"""Mesh in (STL, OBJ, or a Bambu/Orca 3MF project) and voxel grid out, in millimetres."""
import json, os, re, zipfile, numpy as np, trimesh

def _T(s):
    m = np.array((s or "1 0 0 0 1 0 0 0 1 0 0 0").split(), float); return m[:9].reshape(3, 3), m[9:]

def read_3mf(path):
    """A sliced-project 3MF as the slicer shows it: every object on its plate, in plate coordinates (z up off the bed).
    Returns ([(name, Trimesh), ...], print settings found in the project)."""
    z = zipfile.ZipFile(path); names = z.namelist(); meshes = {}
    def parse(n):
        xml = z.read(n).decode("utf8", "ignore")
        for m in re.finditer(r'<object id="(\d+)"[^>]*>(.*?)</object>', xml, re.S):
            if "<mesh" in m.group(2):
                v = np.array(re.findall(r'<vertex x="([^"]+)" y="([^"]+)" z="([^"]+)"', m.group(2)), float)
                t = np.array(re.findall(r'<triangle v1="(\d+)" v2="(\d+)" v3="(\d+)"', m.group(2)), int); meshes["/" + n + "#" + m.group(1)] = (v, t)
        return xml
    root = parse("3D/3dmodel.model")
    for n in names:
        if n.startswith("3D/Objects/") and n.endswith(".model"): parse(n)
    comps = {m.group(1): re.findall(r"<component ([^>]*)/>", m.group(2)) for m in re.finditer(r'<object id="(\d+)"[^>]*>(.*?)</object>', root, re.S)}
    label = dict(re.findall(r'<object id="(\d+)">\s*<metadata key="name" value="([^"]*)"', z.read("Metadata/model_settings.config").decode("utf8", "ignore"))) if "Metadata/model_settings.config" in names else {}
    out = []
    for it in re.findall(r"<item ([^>]*)/>", root):
        oid = re.search(r'objectid="(\d+)"', it).group(1); tr = re.search(r'transform="([^"]+)"', it); R, t = _T(tr.group(1) if tr else None); vs, ts, off = [], [], 0
        parts = [(re.search(r'p:path="([^"]+)"', c), re.search(r'objectid="(\d+)"', c).group(1), re.search(r'transform="([^"]+)"', c)) for c in comps.get(oid, [])] or [(None, oid, None)]
        for p, cid, ctr in parts:
            key = (p.group(1) if p else "/3D/3dmodel.model") + "#" + cid
            if key not in meshes: continue
            v, tri = meshes[key]; Rc, tc = _T(ctr.group(1) if ctr else None); vs.append((v @ Rc + tc) @ R + t); ts.append(tri + off); off += len(v)
        if vs: out.append((label.get(oid, oid), trimesh.Trimesh(np.vstack(vs), np.vstack(ts), process=True)))
    pr = {}
    if "Metadata/project_settings.config" in names:
        ps = json.loads(z.read("Metadata/project_settings.config")); f = lambda k: float(str(ps[k][0] if isinstance(ps[k], list) else ps[k]).strip("%"))
        for ours, theirs in (("walls", "wall_loops"), ("line", "line_width"), ("top", "top_shell_layers"), ("bottom", "bottom_shell_layers"), ("layer", "layer_height")):
            if theirs in ps: pr[ours] = f(theirs)
        if "sparse_infill_density" in ps: pr["infill"] = f("sparse_infill_density") / 100
        pr["_from"] = {k: ps.get(k) for k in ("sparse_infill_pattern", "filament_type", "printer_model")}
    return out, pr

def load(path, obj=None, recentre=False):
    """Returns (mesh, info). A 3MF with several objects needs obj, an index or a name: there is no default."""
    info = {}
    if not os.path.isfile(path): raise ValueError(f"mesh not found: {path}")
    if str(path).lower().endswith(".3mf"):
        objs, pr = read_3mf(path); info["objects"] = [n for n, _ in objs]; info["print"] = pr; names = [n for n, _ in objs]
        if isinstance(obj, str) and obj.isdigit() and obj not in names: obj = int(obj)
        if obj is None and len(objs) > 1 or isinstance(obj, str) and obj not in names or isinstance(obj, int) and not 0 <= obj < len(objs):
            rows = "\n".join(f"  {i}: {n!r}, {' x '.join(f'{v:.1f}' for v in m.bounds[1] - m.bounds[0])} mm, {m.volume / 1000:.2f} cm3" for i, (n, m) in enumerate(objs))
            raise ValueError(f"{path} holds {len(objs)} objects" + (f" and none is called or numbered {obj!r}" if obj is not None else "") + '. Say which with "object" in the case (or --object), by index or name:\n' + rows)
        i = names.index(obj) if isinstance(obj, str) else obj or 0; mesh = objs[i][1]; info["object"] = dict(index=i, name=names[i])
    else: mesh = trimesh.load(path, force="mesh")
    if recentre: info["moved_by"] = (-mesh.bounds[0]).round(4).tolist(); mesh.apply_translation(-mesh.bounds[0])
    info["bounds"] = mesh.bounds.round(3).tolist(); return mesh, info

def voxelise(mesh, h, lo=None, n=None, _bodies=True):
    """Cells whose centre is inside the mesh. lo and n place it on a given grid (for several parts on one grid)."""
    if not isinstance(mesh, trimesh.Trimesh): mesh = load(mesh)[0]
    lo = mesh.bounds[0].copy() if lo is None else np.asarray(lo, float); n = np.maximum(1, np.ceil((mesh.bounds[1] - lo) / h - 1e-9).astype(int)) if n is None else np.asarray(n, int)
    if _bodies and mesh.body_count > 1:                                       # bodies that overlap: counting crossings would read the overlap as outside, so fill each body and join them
        solid = np.zeros(n, bool); parts = mesh.split(only_watertight=False)
        for part in parts:
            if part.volume >= 0: solid |= voxelise(part, h, lo, n, False)[0]
        for part in parts:                                                    # a shell facing inwards is a cavity in the body round it
            if part.volume < 0: solid &= ~voxelise(part, h, lo, n, False)[0]
        return solid, lo
    xc = lo[0] + h * (np.arange(n[0]) + 0.5); solid = np.zeros(n, bool)
    for k in range(n[2]):
        seg = trimesh.intersections.mesh_plane(mesh, plane_normal=[0, 0, 1], plane_origin=[0, 0, lo[2] + h * (k + 0.5) + 1e-7])
        if len(seg) == 0: continue
        x0, y0, x1, y1 = seg[:, 0, 0], seg[:, 0, 1], seg[:, 1, 0], seg[:, 1, 1]
        for j in range(n[1]):
            for nudge in (2.37e-7, 1.9e-6, 1.3e-5):                                         # not the z nudge: on a box face cut corner to corner, equal nudges put every ray on the diagonal
                y = lo[1] + h * (j + 0.5) + nudge; c = (y0 <= y) != (y1 <= y)                 # half-open, so a ray through a shared vertex counts it once
                if c.sum() % 2 == 0: break                                                  # an odd count means the ray grazed a vertex: move it and try again
            if not c.any(): continue
            xs = np.sort(x0[c] + (y - y0[c]) / (y1[c] - y0[c]) * (x1[c] - x0[c]))
            solid[:, j, k] = (np.searchsorted(xs, xc) % 2) == 1
    return solid, lo
