"""Fast checks: python -m pytest -q   (about 20 s)"""
import math, numpy as np, pytest
from layerwise import fea, materials

def test_petg_card():
    m = materials.material("PETG"); assert m["Xt"] == 48.0 and 0.45 < m["Zt"] / m["Xt"] < 0.52 and m["S"] > m["Zt"] * 0.9
    assert materials.material("PETG", level="p25")["Zt"] < m["Zt"] < materials.material("PETG", level="p75")["Zt"]

def test_other_materials_need_unlock():
    if len(materials._table()) > 1: pytest.skip("local MyTechFun table present")
    with pytest.raises(ValueError, match="Patreon"): materials.material("PLA")

def _bar(build):
    s = np.ones((6, 6, 30), bool); M = fea.Model(s, (0, 0, 0), 1.0, build, solid_print=True, sym_y=False, log=lambda *a: None)
    z = M.X[:, 2]; base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]
    F = np.zeros(3 * M.nn); F[3 * top + 2] = 100.0 / len(top); u = M.solve(3 * base + 2, F) if False else M.solve(np.concatenate([3 * base + d for d in range(3)]), F)
    r = M.indices(u); mid = (M.ec[:, 2] > 10) & (M.ec[:, 2] < 20); return r["fi_in"][mid].max(), r["fi_il"][mid].max()

def test_tension_along_and_across_layers():
    m = materials.material("PETG"); sigma = 100.0 / 36.0
    fin, fil = _bar(0); assert fin == pytest.approx(sigma / m["Xt"], rel=0.05) and fil < 0.2 * fin        # pulled along the layers
    fin, fil = _bar(2); assert fil == pytest.approx(sigma / m["Zt"], rel=0.05)                              # pulled across them

def test_euler_column():
    E = 1790.0; mat = dict(materials.material("PETG"), Ez=E, Gz_factor=1.0); euler = math.pi ** 2 * E * (5 * 27 / 12) / (4 * 40 ** 2)
    s = np.ones((3, 5, 40), bool); M = fea.Model(s, (0, 0, 0), 1.0, 2, mat=mat, solid_print=True, sym_y=False, log=lambda *a: None)
    z = M.X[:, 2]; base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]
    F = np.zeros(3 * M.nn); F[3 * top + 2] = -1.0 / len(top); M.solve(np.concatenate([3 * base + d for d in range(3)]), F)
    f, _ = M.buckling(sigma=20.0); assert 1.0 < f / euler < 1.15

def test_3mf_and_inspect(tmp_path):
    import zipfile, json, trimesh
    from layerwise.voxelise import load
    from layerwise.inspect import inspect
    b = trimesh.creation.box([20, 10, 6]); hole = trimesh.creation.cylinder(2.5, 20); m = trimesh.boolean.difference([b, hole])
    v = "".join(f'<vertex x="{p[0]}" y="{p[1]}" z="{p[2]}"/>' for p in m.vertices); t = "".join(f'<triangle v1="{f[0]}" v2="{f[1]}" v3="{f[2]}"/>' for f in m.faces)
    model = f'<model><resources><object id="1" type="model"><mesh><vertices>{v}</vertices><triangles>{t}</triangles></mesh></object></resources><build><item objectid="1" transform="1 0 0 0 1 0 0 0 1 100 50 3"/></build></model>'
    p = tmp_path / "part.3mf"
    with zipfile.ZipFile(p, "w") as z:
        z.writestr("3D/3dmodel.model", model); z.writestr("Metadata/project_settings.config", json.dumps({"wall_loops": "3", "sparse_infill_density": "20%", "layer_height": "0.24", "line_width": "0.42"}))
    mesh, info = load(str(p)); assert np.allclose(mesh.bounds, [[90, 45, 0], [110, 55, 6]], atol=1e-6) and info["print"]["walls"] == 3 and info["print"]["infill"] == pytest.approx(0.2)
    mesh, info = load(str(p), recentre=True); assert np.allclose(mesh.bounds[0], 0) and info["moved_by"] == [-90.0, -45.0, 0.0]
    i = inspect(str(p), recentre=True); h = [q for q in i["holes"] if q["axis"] == "z"]
    assert len(h) == 2 and h[0]["center"][:2] == pytest.approx([10, 5], abs=0.3) and h[0]["diameter_mm"] == pytest.approx(5.0, abs=0.8)

def test_grid_volume_matches_mesh_and_forces_balance():
    import json, os, trimesh
    from layerwise import case as C
    from layerwise.voxelise import voxelise
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); mesh = trimesh.load(os.path.join(here, "l_bracket.stl"), force="mesh")
    for h in (1.5, 1.0):
        s, lo = voxelise(mesh, h); assert s.sum() * h ** 3 == pytest.approx(mesh.volume, rel=0.01)
    cs = json.load(open(os.path.join(here, "case.json"))); cs.update(h=2.0, build_axis="y")
    r = C.run(cs, here, log=lambda *a: None)[0]["reactions_N"]
    assert r["balance_check"] == pytest.approx([0, 0, 0], abs=0.5) and r["wall screw"][2] == pytest.approx(100, abs=0.5) and r["wall"][0] < 0 < r["wall screw"][0]

def test_rust_core_matches_python(monkeypatch):
    if fea.core_path() is None: pytest.skip("Rust core not built (cd core && cargo build --release)")
    s = np.zeros((20, 8, 20), bool); s[-4:] = True; s[:, :, -4:] = True
    M = fea.Model(s, (0, 0, 0), 1.0, 1, sym_y=False, log=lambda *a: None); X = M.X
    wall = X[:, 0] > 19.99; screw = wall & (X[:, 2] < 8) & (X[:, 2] > 3); load = (X[:, 2] > 19.99) & (X[:, 0] < 4)
    fixed = np.concatenate([3 * np.nonzero(screw)[0] + d for d in range(3)]); cd = 3 * np.nonzero(wall)[0]; F = np.zeros(3 * M.nn); F[3 * np.nonzero(load)[0] + 2] = -1.0
    u = M.solve(fixed, F, contact=(cd, -1.0, cd[:0]), tol=1e-10).copy(); act = M.act.copy(); R = M.R.copy()
    monkeypatch.setenv("LAYERWISE_CORE", "off"); u2 = M.solve(fixed, F, contact=(cd, -1.0, cd[:0]), tol=1e-10)
    assert np.abs(u - u2).max() < 1e-7 * np.abs(u2).max() and (act == M.act).all() and np.abs(R - M.R).max() < 1e-5

def test_buckling_needs_no_guess():
    s = np.ones((3, 5, 40), bool); M = fea.Model(s, (0, 0, 0), 1.0, 2, solid_print=True, sym_y=False, log=lambda *a: None)
    z = M.X[:, 2]; base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]
    F = np.zeros(3 * M.nn); F[3 * top + 2] = -1.0 / len(top); M.solve(np.concatenate([3 * base + d for d in range(3)]), F)
    assert M.buckling()[0] == pytest.approx(M.buckling(sigma=500.0)[0], rel=1e-9)
