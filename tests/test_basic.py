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

needs_core = pytest.mark.skipif(fea.core_path() is None, reason="Rust core not built (cd core && cargo build --release)")

@needs_core
def test_two_parts_bear_on_each_other():
    lab = np.zeros((20, 6, 8), np.int32); lab[:, :, :2] = 1; lab[:4, :, 2:5] = 1; lab[16:, :, 2:5] = 1; lab[:, :, 5:] = 2      # beam loose across two pillars
    M = fea.Model(lab, (0, 0, 0), 2.0, 2, sym_y=False, solid_print=True, log=lambda *a: None); X = M.X; top = M.node_body == 1
    base = np.nonzero((X[:, 2] < 1e-9) & ~top)[0]; mid = np.nonzero(top & (np.abs(X[:, 0] - 20) < 1e-9) & (X[:, 2] > 15.9))[0]
    F = np.zeros(3 * M.nn); F[3 * mid + 2] = -200.0 / len(mid); M.find_pairs(); M.tangent = 0.0
    u = M.solve(np.concatenate([3 * base + d for d in range(3)] + [3 * mid, 3 * mid + 1]), F, tol=1e-9)
    joint = abs(M.R[[b for a, b, _ in M.pairs]].sum()); ends = top & (X[:, 0] < 1e-9) & (X[:, 2] < 10.1)
    assert 0 < M.closed.sum() < len(M.pairs) and joint == pytest.approx(200, rel=1e-3) and u[3 * np.nonzero(ends)[0] + 2].mean() > 0    # bears on the inner edges, lifts at the ends

@needs_core
def test_a_gap_in_one_part_closes_and_carries():
    s = np.zeros((20, 4, 9), bool); s[:, :, :3] = True; s[:, :, 6:] = True; s[:3] = True                                         # a U on its side: two arms, 3 cells apart
    M = fea.Model(s, (0, 0, 0), 1.0, 1, sym_y=False, solid_print=True, log=lambda *a: None); X = M.X
    root = np.nonzero(X[:, 0] < 1e-9)[0]; tip = np.nonzero((X[:, 0] > 19.9) & (X[:, 2] > 8.9))[0]; low = np.nonzero((X[:, 0] > 19.9) & (X[:, 2] < 1e-9))[0]
    F = np.zeros(3 * M.nn); F[3 * tip + 2] = -60.0 / len(tip); fixed = np.concatenate([3 * root + d for d in range(3)] + [3 * low + 2])
    free = M.solve(fixed, F).copy(); assert -free[3 * tip + 2].mean() > 3.5                                                         # without contact the arm passes through the other
    M.find_pairs(reach=3.0); u = M.solve(fixed, F); assert M.closed.sum() > 0 and 2.9 < -u[3 * tip + 2].mean() < 3.3              # with it, it stops at the gap

@needs_core
def test_buckling_core_matches_python(monkeypatch):
    s = np.ones((3, 5, 40), bool); M = fea.Model(s, (0, 0, 0), 1.0, 2, solid_print=True, sym_y=False, log=lambda *a: None)
    z = M.X[:, 2]; base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]
    F = np.zeros(3 * M.nn); F[3 * top + 2] = -1.0 / len(top); M.solve(np.concatenate([3 * base + d for d in range(3)]), F, tol=1e-10)
    f = M.buckling()[0]; monkeypatch.setenv("LAYERWISE_BUCKLING", "python"); assert f == pytest.approx(M.buckling()[0], rel=2e-4)

@needs_core
def test_gcode_volume_lands_on_the_grid(tmp_path):
    from layerwise import gcode
    lines = ["M83", "; filament_diameter = 1.75"]
    for k in range(5):
        lines += [f"; Z_HEIGHT: {0.2 * (k + 1):.1f}", "; LAYER_HEIGHT: 0.2", "; FEATURE: Outer wall", "G1 X10 Y10", "G1 X30 Y10 E1", "G1 X30 Y30 E1", "G1 X10 Y30 E1", "G1 X10 Y10 E1",
                  "; FEATURE: Sparse infill", "G1 X12 Y12", "G1 X28 Y28 E0.5", "; FEATURE: Support", "G1 X50 Y50", "G1 X60 Y50 E1"]
    p = tmp_path / "t.gcode"; p.write_text("\n".join(lines)); g = gcode.read(str(p), 1.0); a = math.pi * 1.75 ** 2 / 4
    assert g["wall"].sum() == pytest.approx(20 * a, rel=1e-5) and g["infill"].sum() == pytest.approx(2.5 * a, rel=1e-5) and g["info"]["left_out_mm3"] == pytest.approx(5 * a, abs=0.06) and g["n"][0] <= 22

def _block(tmp_path):
    import trimesh
    rot = trimesh.transformations.rotation_matrix; hz = trimesh.creation.cylinder(3, 40); hz.apply_translation([-20, 0, 0])
    hy = trimesh.creation.cylinder(3, 40); hy.apply_transform(rot(math.pi / 2, [1, 0, 0])); hy.apply_translation([15, 0, 0])
    m = trimesh.boolean.difference([trimesh.creation.box([60, 30, 20]), hz, hy]); m.apply_translation(-m.bounds[0]); m.export(tmp_path / "block.stl")
    return dict(mesh="block.stl", h=2.5, build_axis="z")

def test_load_case_matches_the_hand_written_one():
    import json, os
    from layerwise import library
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); cs = json.load(open(os.path.join(here, "case.json"))); hand = cs.pop("supports"); cs.pop("loads")
    ex = library.expand(dict(cs, load_case=dict(type="shelf_bracket", wall="x max", down="-z", at=18)), here)
    assert [s["where"] for s in ex["supports"]] == [s["where"] for s in hand] and ex["loads"][0]["force"] == [0, 0, -100] and "load_case" not in ex

@pytest.mark.parametrize("lc", [dict(type="shelf_bracket", wall="z min", down="-y"), dict(type="wall_hook", wall="z min", down="-y", at=12), dict(type="cantilever_arm", wall="z min", down="+x", **{"from": 12}),
                                dict(type="pull_handle", base="z min"), dict(type="tension_link"), dict(type="clip", mouth="x max", opens="z", action="close"), dict(type="foot", floor="y min"),
                                dict(type="lug", base="z max", pin="y", pull="-z"), dict(type="lever", pivot="z"), dict(type="lever", pivot="y", held="x min", push="-z"), dict(type="beam", down="-z")])
def test_every_load_case_runs_and_balances(tmp_path, lc):
    from layerwise import case as C
    r = C.run(dict(_block(tmp_path), load_case=dict(lc, force=50), buckling=False), str(tmp_path), log=lambda *a: None)[0]
    assert r["applied_load_N"] == 50 and r["reactions_N"]["balance_check"] == pytest.approx([0, 0, 0], abs=0.5)

def test_load_case_errors_say_what_to_do(tmp_path):
    from layerwise import library
    cs = _block(tmp_path); ex = lambda **lc: library.expand(dict(cs, load_case=lc), str(tmp_path))
    with pytest.raises(ValueError, match="choose from"): ex(type="bracket")
    with pytest.raises(ValueError, match="needs \\['wall', 'down'\\]"): ex(type="wall_hook", wall="z min", downward="-y")
    with pytest.raises(ValueError, match='holes are on.*"fixing": "face"'): ex(type="wall_hook", wall="x min", down="-y")
    assert ex(type="wall_hook", wall="x min", down="-y", fixing="face")["supports"][0]["type"] == "fixed" and ex(type="foot", floor="z min")["buckling"] is True
