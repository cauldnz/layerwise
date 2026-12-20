"""Mesh in (STL, OBJ, or a Bambu/Orca 3MF project) and voxel grid out, in millimetres."""
import json, re, zipfile, numpy as np, trimesh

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

def load(path, obj=0, recentre=False):
    """Returns (mesh, info). For a 3MF with several objects, obj picks one by index or name."""
    info = {}
    if str(path).lower().endswith(".3mf"):
        objs, pr = read_3mf(path); info["objects"] = [n for n, _ in objs]; info["print"] = pr
        mesh = objs[obj][1] if isinstance(obj, int) else dict(objs)[obj]
    else: mesh = trimesh.load(path, force="mesh")
    if recentre: info["moved_by"] = (-mesh.bounds[0]).round(4).tolist(); mesh.apply_translation(-mesh.bounds[0])
    info["bounds"] = mesh.bounds.round(3).tolist(); return mesh, info

def voxelise(mesh, h):
    """mesh: a path or a Trimesh. Returns (solid[i, j, k] bool, lo[3]): voxel (i, j, k) spans lo + h * (i, j, k) .. + h."""
    if not isinstance(mesh, trimesh.Trimesh): mesh = load(mesh)[0]
    vox = mesh.voxelized(h).fill(); return np.asarray(vox.matrix, bool), np.asarray(vox.transform[:3, 3], float) - h / 2
