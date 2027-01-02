"""Fast checks: python -m pytest -q   (about 20 s)"""
import json, math, os, sys, numpy as np, pytest
from layerwise import fea, materials

def test_petg_card():
    m = materials.material("PETG"); assert m["Xt"] == 48.0 and 0.45 < m["Zt"] / m["Xt"] < 0.52 and m["S"] > m["Zt"] * 0.9
    assert materials.material("PETG", level="p25")["Zt"] < m["Zt"] < materials.material("PETG", level="p75")["Zt"]

def test_other_materials_need_unlock():
    if len(materials._table()) > 1: pytest.skip("local MyTechFun table present")
    with pytest.raises(ValueError, match="Patreon"): materials.material("TPU")

def test_datasheet_families_work_without_the_table(tmp_path):
    """Issue #24: PLA, the commonest filament, hit a wall on a fresh install."""
    if len(materials._table()) > 1: pytest.skip("local MyTechFun table present")
    from layerwise import case as C, compare as X
    z = [materials.material("PLA", level=l)["Zt"] for l in ("p25", "median", "p75", "tds")]; m = materials.material("PLA"); petg = materials.material("PETG")
    assert z == sorted(z) and z[3] == 35.0 and m["Xt"] == 39.0 and m["Ep"] == 2750.0 and m["source"] == "datasheet (Bambu PLA Basic)" and "ASSUMED" in m["provenance"]["Zt"] and "Patreon" in m["warnings"][0]
    assert z[1] / 35.0 == pytest.approx(petg["Zt"] / 39.0, rel=1e-6) and materials.available() == (["PETG"], ["ABS", "ASA", "NYLON", "PAHT-CF", "PC", "PCTG", "PETG-CF", "PLA", "PLA-CF"])      # marked down as far as PETG falls short of its own sheet
    said = []; a = C.run(_box_case(tmp_path, material="PLA"), str(tmp_path), log=lambda *x: said.append(" ".join(map(str, x))))[0]; b = C.run(_box_case(tmp_path), str(tmp_path), log=lambda *x: None)[0]
    assert a["material_source"].startswith("datasheet") and "shipped PETG row" in b["material_source"] and any("datasheet figures only" in s for s in said)
    for q in (a, b): q.pop("_fields")
    assert "different material figures" in X.compare([a], [b])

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
    joint = abs(M.C[[b for a, b, _ in M.pairs]].sum()); ends = top & (X[:, 0] < 1e-9) & (X[:, 2] < 10.1)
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
    assert g["wall"].sum() == pytest.approx(20 * a, rel=1e-5) and g["infill"].sum() == pytest.approx(2.5 * a, rel=1e-5) and g["info"]["support_mm3"] == pytest.approx(5 * a, abs=0.06) and g["info"]["left_out_mm3"] == 0 and g["n"][0] <= 22

def test_turning_a_build_axis_up_and_back():
    from layerwise import slicer
    v = np.array([1.0, 2.0, 3.0]); a = np.zeros((4, 5, 6))
    for b, k in (("x", 0), ("y", 1), ("z", 2)):
        T = slicer.to_bed(np.eye(3), b); assert np.linalg.det(T) == pytest.approx(1) and slicer.to_bed(v, b)[2] == v[k]          # a turn, not a mirror, and b ends up as z
        assert (slicer.from_bed(slicer.to_bed(v, b), b) == v).all() and slicer.from_bed(np.zeros(slicer.to_bed(a.shape, b)), b).shape == a.shape

def _program(path, body):
    """A small Python program that can be run by its path, on Windows too."""
    path.with_suffix(".py").write_text(body)
    if os.name == "nt": exe = path.with_suffix(".cmd"); exe.write_text(f'@"{sys.executable}" "{path.with_suffix(".py")}" %*\n')
    else: exe = path.with_suffix(".sh"); exe.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{path.with_suffix(".py")}" "$@"\n'); exe.chmod(0o755)
    return exe

def _fake_slicer(tmp_path, monkeypatch, code=0, name="bambu-fake"):
    body = f"import os, sys\nos.chdir({str(tmp_path)!r}); a = sys.argv[1:]; open('calls', 'a').write('run\\n'); open('args', 'w').write(' '.join(a))\nif {code}: sys.exit({code})\nopen(os.path.join(a[a.index('--outputdir') + 1], 'plate_1.gcode'), 'w').write('; fake\\n')\n"
    monkeypatch.setenv("LAYERWISE_SLICER", str(_program(tmp_path / name, body))); return tmp_path / "calls"

def test_slices_are_cached_by_mesh_and_settings(tmp_path, monkeypatch):
    import trimesh
    from layerwise import slicer
    calls = _fake_slicer(tmp_path, monkeypatch); box = trimesh.creation.box([10, 20, 30]); pr = dict(fea.PRINT); go = lambda b, pr: slicer.gcode(box, b, pr, cache=str(tmp_path / "cache"))
    p = go("z", pr); assert open(p).read() == "; fake\n" and go("z", pr) == p and len(calls.read_text().split()) == 1
    assert go("x", pr) != p and go("z", dict(pr, walls=2)) != p and len(calls.read_text().split()) == 3
    process = json.load(open(os.path.join(os.path.dirname(p), "process.json"))); assert process["wall_loops"] == "5" and process["sparse_infill_density"] == "15%"
    _fake_slicer(tmp_path, monkeypatch, 3)
    with pytest.raises(RuntimeError, match="slicer failed"): go("y", pr)

def test_orca_gets_its_own_settings_and_bambu_studio_does_not(tmp_path, monkeypatch):
    """Orca refuses relative extrusion without G92 E0 at each layer and a 3MF stamped newer than itself, and Snapmaker Orca can crash exporting one."""
    import trimesh
    from layerwise import slicer
    for name, orca in (("bambu-fake", False), ("snapmaker-orca", True), ("OrcaSlicer", True)):
        _fake_slicer(tmp_path, monkeypatch, name=name); p = slicer.gcode(trimesh.creation.box([10, 20, 30]), "z", dict(fea.PRINT), cache=str(tmp_path / "cache"))
        args = (tmp_path / "args").read_text().split(); machine = json.load(open(os.path.join(os.path.dirname(p), "machine.json")))
        assert ("--allow-newer-file" in args) == orca and ("--export-3mf" in args) != orca and machine.get("layer_change_gcode") == ("G92 E0" if orca else None)

def test_prusaslicer_gets_a_pattern_that_prints_solid(tmp_path):
    """Issue #134: PrusaSlicer's default sparse pattern refuses 100% density."""
    from layerwise import slicer
    said = []; flags = lambda infill, **extra: slicer.prusa_flags(dict(fea.PRINT, infill=infill), 1.27, extra, said.append)
    pattern = lambda f: f[f.index("--fill-pattern") + 1] if "--fill-pattern" in f else None
    assert pattern(flags(0.15)) is None and not said
    assert pattern(flags(1.0)) == "rectilinear" and len(said) == 1 and "rectilinear" in said[0]
    assert pattern(flags(1.0, fill_pattern="concentric")) == "concentric" and len(said) == 1          # the case's own pattern stands
    f = flags(0.15, fill_density="100%"); assert pattern(f) == "rectilinear" and f.count("--fill-density") == 1
    assert "--support-material" in flags(0.15) and "--support-material" not in flags(0.15, support_material=False)

@pytest.mark.slicer
def test_a_solid_part_slices_in_prusaslicer(tmp_path):
    import trimesh
    from layerwise import slicer
    if "prusa" not in os.path.basename(slicer.find() or "").lower(): pytest.skip("needs PrusaSlicer")
    assert os.path.exists(slicer.gcode(trimesh.creation.box([20, 20, 10]), "z", dict(fea.PRINT, infill=1.0), cache=str(tmp_path)))

def test_slice_cache_is_one_folder_per_user(tmp_path, monkeypatch):
    """Issue #75: a cache inside each results folder sliced the same part again for every --out."""
    import trimesh
    from layerwise import slicer
    calls = _fake_slicer(tmp_path, monkeypatch); box = trimesh.creation.box([10, 20, 30]); said = []; monkeypatch.delenv("LAYERWISE_CACHE", raising=False); monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    p = slicer.gcode(box, "z", dict(fea.PRINT), log=said.append); assert p.startswith(str(tmp_path / "xdg" / "layerwise") + os.sep) and slicer.gcode(box, "z", dict(fea.PRINT), log=said.append) == p
    assert said[0].startswith("slicing") and said[1].startswith("G-code from cache") and len(calls.read_text().split()) == 1
    monkeypatch.delenv("XDG_CACHE_HOME"); monkeypatch.setenv("HOME", str(tmp_path)); monkeypatch.setenv("USERPROFILE", str(tmp_path)); assert slicer.cache_dir() == str(tmp_path / ".cache" / "layerwise")
    monkeypatch.setenv("LAYERWISE_CACHE", str(tmp_path / "mine")); assert slicer.gcode(box, "z", dict(fea.PRINT)).startswith(str(tmp_path / "mine") + os.sep)

def test_no_slicer_falls_back_to_the_estimate(monkeypatch):
    from layerwise import case as C
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); cs = json.load(open(os.path.join(here, "case.json"))); cs.update(h=2.0, build_axis="y")
    monkeypatch.setenv("LAYERWISE_SLICER", "off"); said = []; a = C.run(dict(cs, slice=True), here, log=lambda *x: said.append(" ".join(map(str, x))))[0]; b = C.run(cs, here, log=lambda *x: None)[0]
    assert any("not slicing" in s for s in said) and "gcode" not in a and a["mass_g"] == b["mass_g"] and a["strength"] == b["strength"]

@needs_core
def test_gcode_of_a_part_on_its_side_comes_back_in_mesh_coordinates(tmp_path):
    import trimesh
    from layerwise import case as C
    box = trimesh.creation.box([10, 20, 30]); box.apply_translation([10, 17, 24]); lines = ["M83", "; filament_diameter = 1.75"]    # corner at (5, 7, 9); x up, so on the bed it is 20 by 30 and 10 tall
    for k in range(50): lines += [f"; Z_HEIGHT: {0.2 * (k + 1):.1f}", "; LAYER_HEIGHT: 0.2", "; FEATURE: Outer wall", "G1 X100.2 Y100.2", "G1 X119.8 Y100.2 E2", "G1 X119.8 Y129.8 E2", "G1 X100.2 Y129.8 E2", "G1 X100.2 Y100.2 E2"]
    p = tmp_path / "side.gcode"; p.write_text("\n".join(lines)); s = C.as_sliced(box, str(p), 1.0, "x"); sh = s["shell"]
    sh = sh[:, :20, :30]; assert s["solid"].shape == (10, 21, 31) and s["solid"][:, :20, :30].all() and s["solid"].sum() == 6000 and s["lo"] == pytest.approx([5, 6.96, 8.96], abs=0.02)
    assert sh[:, 0, :].all() and sh[:, -1, :].all() and sh[:, :, 0].all() and sh[:, :, -1].all() and not sh[:, 1:-1, 1:-1].any()   # walls on the y and z faces, none on the x faces

@pytest.mark.slicer
def test_slicing_in_the_tool_end_to_end():
    from layerwise import case as C, slicer
    if fea.core_path() is None or slicer.find() is None: pytest.skip("needs the Rust core and a slicer (LAYERWISE_SLICER, or bambu-studio / orca-slicer / prusa-slicer on PATH)")
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); cs = json.load(open(os.path.join(here, "case.json"))); cs.update(h=2.0, build_axis="y", slice=True)
    r = C.run(cs, here, log=lambda *a: None)[0]; head = open(r["gcode"]["file"]).read(4000); grams = [float(l.split(":")[-1]) for l in head.splitlines() if "total filament weight" in l]
    assert r["reactions_N"]["balance_check"] == pytest.approx([0, 0, 0], abs=0.5) and r["reactions_N"]["wall screw"][2] == pytest.approx(100, abs=0.5) and 12 < r["mass_g"] < 21
    if grams: assert r["mass_g"] + r["support_mass_g"] == pytest.approx(grams[0], abs=0.05)             # the slicer's total is the part plus the supports it chose to add
    assert r["mass_source"] == "gcode" and r["needs_supports_from"] == "slicer" and not r["needs_supports"] and (r["print_time_min"] is None or r["print_time_min"] > 5)   # on its side the L-bracket prints clean

def test_the_slicer_is_told_to_leave_the_part_where_it_is(tmp_path, monkeypatch):
    """Left to arrange the plate, Bambu Studio turns a diagonal part about z, and the G-code no longer lines up with the mesh."""
    import trimesh
    from layerwise import slicer
    _fake_slicer(tmp_path, monkeypatch); box = trimesh.creation.box([40, 10, 6]); box.apply_translation([500, -300, 77]); p = slicer.gcode(box, "z", dict(fea.PRINT), cache=str(tmp_path / "cache"))
    args = (tmp_path / "args").read_text().split(); assert args[args.index("--arrange") + 1] == "0" and args[args.index("--orient") + 1] == "0"
    m = trimesh.load(os.path.join(os.path.dirname(p), "part.stl")); assert m.bounds[0] == pytest.approx([108, 123, 0], abs=1e-3) and m.bounds[1] == pytest.approx([148, 133, 6], abs=1e-3)   # centred on a 256 mm bed, sitting on it
    assert json.load(open(os.path.join(os.path.dirname(p), "process.json")))["enable_support"] == "1"

@pytest.mark.slicer
def test_an_assembly_is_sliced_part_by_part():
    from layerwise import case as C, slicer
    if fea.core_path() is None or slicer.find() is None: pytest.skip("needs the Rust core and a slicer (LAYERWISE_SLICER, or bambu-studio / orca-slicer / prusa-slicer on PATH)")
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "strut_bracket"); cs = json.load(open(os.path.join(here, "case.json"))); est = C.run(cs, here, log=lambda *a: None)[0]
    cs["slice"] = True; r = C.run(cs, here, log=lambda *a: None)[0]; g = r["gcode"]["parts"]
    for name in ("bracket", "strut"):                                         # each part weighs what its own G-code says, less the supports
        head = open(g[name]["file"]).read(4000); grams = [float(l.split(":")[-1]) for l in head.splitlines() if "total filament weight" in l]
        if grams: assert r["parts"][name]["mass_g"] + g[name]["support_mm3"] * 1.25e-3 == pytest.approx(grams[0], abs=0.06)
    assert r["mass_g"] == pytest.approx(sum(q["mass_g"] for q in r["parts"].values()), abs=0.02) and r["mass_source"] == "gcode"
    assert r["first_failure_N"] == pytest.approx(est["first_failure_N"], rel=0.1) and r["sag_mm"] == pytest.approx(est["sag_mm"], rel=0.1)       # the strut lies diagonally: turned by the slicer, it came out 23% off

SOFT = dict(Ep=120.0, Ez=90.0, nu=0.45, Gz_factor=0.85, Xt=30.0, Zt=18.0, S=14.0, rho=1.2e-3)        # made-up soft material, to tell two parts apart

@pytest.mark.slicer
@needs_core
def test_an_assembly_keeps_every_part_of_the_sliced_wall(tmp_path, monkeypatch):
    """Issue 139: wherever the assembly's grid falls, the wall plastic in the G-code lands on it. A cell centre just past the last G-code
    cell used to read as empty, and a part lost its whole outer skin."""
    from layerwise import case as C, gcode as G, slicer
    import trimesh
    if slicer.find() is None: pytest.skip("needs a slicer (LAYERWISE_SLICER, or bambu-studio / orca-slicer / prusa-slicer on PATH)")
    made, kept = [], []; read, onto = G.read, G.onto
    def spy_read(*a, **k): g = read(*a, **k); made.append(float((g["wall"] + g["skin"]).sum())); return g
    def spy_onto(v, own): r = onto(v, own); kept.append(float(r[own].sum())); return r
    monkeypatch.setattr(G, "read", spy_read); monkeypatch.setattr(G, "onto", spy_onto); box = lambda lo, hi: trimesh.creation.box(bounds=[lo, hi])
    for off in (0.0, 0.02, 0.9):
        for h in (2.0, 1.786):
            box([0, 0, 0], [14 * h, 24, 24]).export(tmp_path / "a.stl"); box([-10 - off, 34, 0], [10 - off, 44, 12]).export(tmp_path / "b.stl")
            C.run(dict(parts=[dict(name="a", mesh="a.stl"), dict(name="b", mesh="b.stl")], material="PETG", build_axis="x", h=h, print=dict(walls=3, top=6, bottom=6, infill=0.15), supports=[dict(name="foot", type="fixed", where=dict(plane=dict(axis="z", at="min")))],
                       loads=[dict(force=[0, 10, 0], where=dict(all=[dict(part="a"), dict(plane=dict(axis="z", at="max"))]))]), str(tmp_path), log=lambda *a: None)
    assert len(made) == 12 and all(k > 0.97 * m for m, k in zip(made, kept))

def _pull(M, axis=2, N=100.0):
    x = M.X[:, axis]; lo = np.nonzero(x < 1e-9)[0]; hi = np.nonzero(x > x.max() - 1e-9)[0]; F = np.zeros(3 * M.nn)
    for b in range(M.nbody): e = hi[M.node_body[hi] == b]; F[3 * e + axis] = N / len(e)
    u = M.solve(np.concatenate([3 * lo + d for d in range(3)]), F, tol=1e-9); return u, M.indices(u), u[3 * hi + axis]

def test_each_part_has_its_own_build_axis_and_material():
    lab = np.zeros((14, 6, 30), np.int32); lab[:6] = 1; lab[8:] = 2; petg = materials.material("PETG"); sigma = 100.0 / 36.0     # two bars, each pulled along z
    M = fea.Model(lab, (0, 0, 0), 1.0, 2, sym_y=False, solid_print=True, log=lambda *a: None, parts=[dict(build=0), dict(mat=SOFT)])
    u, r, top = _pull(M); mid = (M.ec[:, 2] > 10) & (M.ec[:, 2] < 20); a, b = mid & (M.ebody == 0), mid & (M.ebody == 1); hi = M.node_body[M.X[:, 2] > 29.9]
    assert r["fi_in"][a].max() == pytest.approx(sigma / petg["Xt"], rel=0.05) and r["fi_il"][a].max() < 0.2 * r["fi_in"][a].max()         # PETG bar, layers along the pull
    assert r["fi_il"][b].max() == pytest.approx(sigma / SOFT["Zt"], rel=0.05)                                                             # soft bar, pulled across its layers
    assert top[hi == 1].mean() / top[hi == 0].mean() == pytest.approx(petg["Ep"] / SOFT["Ez"], rel=0.05)
    assert M.part_mass[1] / M.part_mass[0] == pytest.approx(SOFT["rho"] / petg["rho"]) and M.mass == pytest.approx(sum(M.part_mass))
    assert M.indices(u, [petg, dict(SOFT, Zt=9.0)])["fi_il"][b].max() == pytest.approx(2 * r["fi_il"][b].max())                           # strengths can be swapped per part

def test_bead_direction_sets_stiffness_and_strength_in_the_layer():
    m = materials.material("PETG"); D0, D90, Dn = fea.D_matrix(m, 2, 0.0), fea.D_matrix(m, 2, math.pi / 2), fea.D_matrix(m, 2)
    swap = [1, 0, 2, 3, 5, 4]; assert D90 == pytest.approx(D0[np.ix_(swap, swap)]) and D0[0, 0] > D0[1, 1] and Dn[0, 0] == pytest.approx(Dn[1, 1]) and m["Yt"] == m["Zt"]
    D45 = fea.D_matrix(m, 2, math.pi / 4); assert D45[0, 0] == pytest.approx(D45[1, 1]) and abs(D45[0, 3]) > 1 and np.linalg.eigvalsh(D45).min() > 0
    s = np.ones((30, 6, 6), bool); sigma = 100.0 / 36.0; out = {}
    for k in (0, fea.BINS // 2):                                             # beads along the pull, then across it
        M = fea.Model(s, (0, 0, 0), 1.0, 2, solid_print=True, sym_y=False, log=lambda *a: None, bead=np.full(s.shape, k, np.int8))
        u, r, end = _pull(M, 0); mid = (M.ec[:, 0] > 10) & (M.ec[:, 0] < 20); out[k] = (r["fi_in"][mid].max(), end.mean())
    assert out[0][0] == pytest.approx(sigma / m["Xt"], rel=0.05) and out[fea.BINS // 2][0] == pytest.approx(sigma / m["Yt"], rel=0.05)
    assert out[fea.BINS // 2][1] / out[0][1] == pytest.approx(m["Ep"] / m["Ey"], rel=0.03)

@needs_core
def test_gcode_bead_direction_per_cell(tmp_path):
    from layerwise import gcode
    lines = ["M83", "; filament_diameter = 1.75"]
    for k in range(10):                                                      # a square of wall around a skin that turns 90 degrees each layer
        d = "G1 X12 Y12\nG1 X28 Y28 E1" if k % 2 else "G1 X28 Y12\nG1 X12 Y28 E1"
        lines += [f"; Z_HEIGHT: {0.2 * (k + 1):.1f}", "; LAYER_HEIGHT: 0.2", "; FEATURE: Outer wall", "G1 X10 Y10", "G1 X30 Y10 E1", "G1 X30 Y30 E1", "G1 X10 Y30 E1", "G1 X10 Y10 E1", "; FEATURE: Internal solid infill", d]
    p = tmp_path / "b.gcode"; p.write_text("\n".join(lines)); g = gcode.read(str(p), 2.0); shell = (g["wall"] + g["skin"]) > 0; k, share = gcode.bead_bins(g, shell)
    assert (k[3:8, 0, 0] == 0).all() and (k[0, 3:8, 0] == fea.BINS // 2).all() and k[5, 5, 0] == -1 and k[2, 8, 0] == 6 and 0 < share < 1    # walls along x and y, the crossing, one diagonal alone

@needs_core
def test_parts_case_with_own_settings(tmp_path):
    import trimesh
    from layerwise import case as C
    a = trimesh.creation.box([20, 10, 10]); a.apply_translation([10, 5, 5]); b = trimesh.creation.box([20, 10, 6]); b.apply_translation([10, 5, 13]); a.export(tmp_path / "a.stl"); b.export(tmp_path / "b.stl")
    cs = dict(parts=[dict(name="block", mesh="a.stl", build_axis="x"), dict(name="pad", mesh="b.stl", material=SOFT, print={"infill": 1.0})], h=2.0, build_axis="z",
              supports=[dict(type="fixed", where={"plane": {"axis": "z", "at": "min"}}), dict(type="fixed", dofs="xy", where={"all": [{"part": "pad"}, {"plane": {"axis": "z", "at": "max"}}]})],
              loads=[dict(force=[0, 0, -100], where={"plane": {"axis": "z", "at": "max"}})])
    r = C.run(cs, str(tmp_path), log=lambda *x: None)[0]; p = r["parts"]
    assert p["block"]["build_axis"] == "x" and p["pad"]["build_axis"] == "z" and p["pad"]["material"] == "custom" and p["pad"]["mass_g"] == pytest.approx(1.2e-3 * 1200, rel=1e-6)
    assert r["mass_g"] == pytest.approx(p["block"]["mass_g"] + p["pad"]["mass_g"], abs=0.02) and r["contact"]["force_N"] == pytest.approx(100, rel=1e-2)
    assert "scaling_warning" not in r
    spring = dict(type="spring", k=[0, 0, 10], where=cs["loads"][0]["where"])
    gap = C.run(dict(cs, supports=cs["supports"] + [spring], contact={"clearance": 0.01}), str(tmp_path), log=lambda *x: None)[0]
    assert "Closing a gap" in gap["scaling_warning"]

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

def test_load_case_entries_inherit_top_level_supports_and_loads(tmp_path):
    from layerwise import cli
    base_support = dict(name="base hold", type="fixed", where=dict(plane=dict(axis="x", at="min")))
    base_load = dict(name="base load", force=[1, 0, 0], where=dict(plane=dict(axis="x", at="max")))
    case = dict(_block(tmp_path), supports=[base_support], loads=[base_load],
                load_cases=[dict(name="named", load_case=dict(type="tension_link", force=40))])
    _, expanded = next(cli.each_case(case, str(tmp_path)))
    assert expanded["supports"][-1] == base_support and expanded["loads"][-1] == base_load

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

def _l_bracket(tmp_path, **kw):
    import shutil
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); shutil.copy(os.path.join(here, "l_bracket.stl"), tmp_path)
    cs = json.load(open(os.path.join(here, "case.json"))); cs.update(h=2.0, build_axis="y", **kw); p = tmp_path / "case.json"; json.dump(cs, open(p, "w")); return str(p)

def test_sensitivity_map_and_grid_spread(tmp_path):
    from layerwise import cli
    assert cli.main(["run", _l_bracket(tmp_path), "--quiet", "--no-summary", "--grid-spread"]) == 0
    r = json.load(open(tmp_path / "results" / "results.json"))[0]; s = r["sensitivity"]; blocks = json.load(open(tmp_path / "results" / s["file"]))
    inside = lambda q, p: all(a <= v <= b for a, v, b in zip(q["box_mm"][0], p, q["box_mm"][1]))
    assert inside(s["add"][0], [52, 15, 57]) and inside(s["remove"][0], [3, 15, 57])                     # the corner works, the shelf tip beyond the load idles
    assert not any(q["holds_support_or_load"] for q in s["remove"]) and s["add"][0]["energy_per_mass"] > 1 > s["remove"][0]["energy_per_mass"]
    assert sum(q["mass_g"] for q in blocks) == pytest.approx(r["mass_g"], rel=0.01) and sum(q["energy_share"] for q in blocks) == pytest.approx(1, abs=0.01)
    g = r["grid_spread"]; assert g["h_mm"] == [2.0, 2.5] and all(0 <= g[k] < 0.6 for k in ("mass_g", "first_failure_N", "smooth_score_N", "sag_mm"))

def test_compare(tmp_path, capsys):
    from layerwise import cli, compare
    a = dict(build_axis="y", grid_mm=1.0, applied_load_N=100.0, mass_g=10.0, deflection_mm_at_applied_load=2.0, smooth_score_N=300.0, strength_to_weight_N_per_g=20.0,
             strength=dict(median=dict(first_failure_N=200.0)), hot_spots=[dict(at_mm=[1, 2, 3], kind="in-layer")], grid_spread=dict(first_failure_N=0.05, sag_mm=0.5))
    b = dict(a, mass_g=10.2, deflection_mm_at_applied_load=2.4, strength=dict(median=dict(first_failure_N=230.0)), hot_spots=[dict(at_mm=[1, 2, 23], kind="between layers")]); b.pop("grid_spread")
    assert compare.spread(a, dict(b, grid_mm=1.25))["first_failure_N"] == pytest.approx(30 / 215, abs=1e-3)
    for n, r in (("a", a), ("b", b)): json.dump([r], open(tmp_path / f"{n}.json", "w"))
    assert cli.main(["compare", str(tmp_path / "a.json"), str(tmp_path / "b.json")]) == 0; t = capsys.readouterr().out
    line = lambda k: next(l for l in t.splitlines() if l.startswith(k))
    assert "+15.0%" in line("first failure") and "5%" in line("first failure") and line("first failure").endswith("B better")       # measured spread used
    assert line("sag").endswith("within grid noise") and line("mass").endswith("not judged: noise not measured") and "moved 20 mm" in line("hot spot")   # issue 73: no verdict from a default floor
    assert "B is better on first failure" in t and "measured grid_spread" in t
    assert "noise: not measured" in compare.compare([b], [b]) and "Not judged (" in compare.compare([b], [b]) and "Inconclusive" in compare.compare([b], [b]) and "grids differ" in compare.compare([a], [dict(b, grid_mm=2.0)])

def test_compare_runs_case_files(tmp_path):
    from layerwise import compare
    p = _l_bracket(tmp_path); r = compare.results(p, log=lambda *a: None); assert r[0]["build_axis"] == "y" and os.path.exists(tmp_path / "results" / "case" / "results.json")
    assert "same place" in compare.compare(r, compare.results(p, log=None))                                # second call reads the saved results

def _column(mat=None):
    """6 x 6 x 30 bar standing on z = 0, two symmetry planes: pure tension or compression along z."""
    M = fea.Model(np.ones((6, 6, 30), bool), (0, 0, 0), 1.0, 2, mat=mat, solid_print=True, sym_y=False, log=lambda *a: None); X = M.X
    return M, np.nonzero(X[:, 2] < 1e-9)[0], np.nonzero(X[:, 2] > 30 - 1e-9)[0], np.concatenate([3 * np.nonzero(X[:, 0] < 1e-9)[0], 3 * np.nonzero(X[:, 1] < 1e-9)[0] + 1])

BOARD = dict(isotropic=True, E=2500.0, nu=0.3, rho=0.65, strength=10.0)
either = pytest.mark.parametrize("core", ["core", "off"])

@either
def test_held_displacement_takes_the_hand_force(core, monkeypatch):
    if core == "off": monkeypatch.setenv("LAYERWISE_CORE", "off")
    M, base, top, sym = _column(); m = materials.material("PETG"); ub = np.zeros(3 * M.nn); ub[3 * top + 2] = 0.3
    u = M.solve(np.concatenate([sym, 3 * base + 2, 3 * top + 2]), np.zeros(3 * M.nn), ubar=ub, tol=1e-10); force = m["Ez"] * 36 * 0.3 / 30      # E A d / L
    assert M.R[3 * top + 2].sum() == pytest.approx(force, rel=1e-6) and M.R[3 * base + 2].sum() == pytest.approx(-force, rel=1e-6)
    assert M.indices(u)["sn"] == pytest.approx(m["Ez"] * 0.01, rel=1e-6) and u[3 * top + 2] == pytest.approx(0.3)

@either
def test_spring_support_and_isotropic_part(core, monkeypatch):
    if core == "off": monkeypatch.setenv("LAYERWISE_CORE", "off")
    M, base, top, sym = _column(BOARD); nd = 3 * M.nn; w = np.bincount(M.en.ravel())[base]; k = np.zeros(nd); k[3 * base + 2] = 500.0 * w / w.sum(); ub = np.zeros(nd); ub[3 * top + 2] = -0.5   # an even bed: each node its share of the area
    u = M.solve(np.concatenate([sym, 3 * top + 2]), np.zeros(nd), spring=k, ubar=ub, tol=1e-10); force = 0.5 / (1 / 500 + 30 / (2500 * 36))     # spring and bar in series
    assert M.R[3 * base + 2].sum() == pytest.approx(force, rel=1e-6) and u[3 * base + 2] == pytest.approx(-force / 500, rel=1e-6)
    assert M.mass == pytest.approx(0.65e-3 * 36 * 30) and M.shell.all()
    F = np.zeros(nd); F[3 * top + 2] = 100.0 / len(top); r = M.indices(M.solve(np.concatenate([sym, 3 * base + 2]), F)); mid = (M.ec[:, 2] > 10) & (M.ec[:, 2] < 20)
    assert r["fi_in"][mid].max() == pytest.approx(100 / 36 / 10, rel=0.01) and not r["fi_il"].any()        # largest principal tension / strength
    assert not M.indices(M.u, [dict(M.mat, Xt=math.inf)])["fi_in"].any()                                   # no strength given: not checked

def test_natural_frequency_of_a_mass_on_a_bar(monkeypatch):
    M, base, top, sym = _column(BOARD); on = np.zeros(M.nn, bool); on[top] = True; mass = M.dof_mass([(7.0, on)]); F = np.zeros(3 * M.nn); F[3 * top + 2] = 1.0
    assert mass[::3].sum() * 1e3 == pytest.approx(7 + M.mass / 1000)
    hand = math.sqrt(2500 * 36 / 30 * 1e3 / (7 + M.mass / 1000 / 3)) / (2 * math.pi)                       # sqrt(k / (m + bar / 3)) / 2 pi, k in N/m
    monkeypatch.setenv("LAYERWISE_CORE", "off"); M.solve(np.concatenate([sym, 3 * base + 2]), F, modal=(mass, 3)); py = M.hz
    assert py[0] == pytest.approx(hand, rel=0.02) and py == sorted(py) and np.abs(M.shapes[0][3 * base + 2]).max() == 0
    monkeypatch.delenv("LAYERWISE_CORE")
    if fea.core_path(): M.solve(np.concatenate([sym, 3 * base + 2]), F, modal=(mass, 3)); assert M.hz == pytest.approx(py, rel=1e-4)

@needs_core
def test_case_with_board_springs_displacement_and_modal(tmp_path):
    import trimesh
    from layerwise import case as C
    a = trimesh.creation.box([20, 10, 10]); a.apply_translation([10, 5, 5]); b = trimesh.creation.box([20, 10, 6]); b.apply_translation([10, 5, 13]); a.export(tmp_path / "a.stl"); b.export(tmp_path / "b.stl")
    top = {"all": [{"part": "board"}, {"plane": {"axis": "z", "at": "max"}}]}
    cs = dict(parts=[dict(name="foot", mesh="a.stl"), dict(name="board", mesh="b.stl", material=BOARD)], h=2.0, build_axis="z",
              supports=[dict(name="bumpers", type="spring", k=[100, 100, 1000], where={"plane": {"axis": "z", "at": "min"}}), dict(type="fixed", dofs="xy", where=top)],
              loads=[dict(displacement=[None, None, -0.2], where=top)], modal=dict(masses=[dict(kg=7, where=top)], modes=3))
    r = C.run(cs, str(tmp_path), log=lambda *x: None)[0]; d = r["displacement"][0]; f = -d["force_N"][2]; x = r["strength"]["median"]["first_failure_N"] / r["applied_load_N"]
    assert 0 < f < 200 and r["reactions_N"]["bumpers"][2] == pytest.approx(f, rel=1e-3) and r["applied_load_N"] == pytest.approx(f, abs=0.01) and r["reactions_N"]["balance_check"] == pytest.approx([0, 0, 0], abs=0.05)
    assert d["first_failure_mm"] == [None, None, pytest.approx(-0.2 * x, rel=1e-3)] and r["contact"]["force_N"] == pytest.approx(f, rel=1e-2)
    assert r["parts"]["board"] == dict(mass_g=pytest.approx(0.65e-3 * 1200, abs=0.01), material="isotropic", fixture=True) and all(h["part"] == "foot" for h in r["hot_spots"])
    assert r["fixtures"]["parts"] == ["board"] and r["mass_g"] == r["parts"]["foot"]["mass_g"] and all(q["part"] == "foot" for q in r["sensitivity"]["add"] + r["sensitivity"]["remove"])   # the board is there to load the foot
    cs["parts"][1]["fixture"] = False; r2 = C.run(cs, str(tmp_path), log=lambda *x: None)[0]
    assert "fixtures" not in r2 and r2["mass_g"] == pytest.approx(r["mass_g"] + r["parts"]["board"]["mass_g"], abs=0.02) and r2["sag_mm"] == r["sag_mm"]                                # the same solve, counted differently
    m = r["modal"]; hz = m["frequencies_Hz"]; assert len(hz) == 3 and hz == sorted(hz) and m["mass_kg"] == pytest.approx(7 + r["mass_g"] / 1000, abs=1e-3) and r["_modes"]["shapes"].shape[::2] == (3, 3)
    with pytest.raises(ValueError, match="fixed, push_only or spring"): C.run(dict(cs, supports=[dict(type="sprung", where=top)]), str(tmp_path), log=lambda *x: None)

# ---- guard rails: a wrong question or a broken solve stops with a message, never a number

def _box_case(tmp_path, size=(20, 10, 10), **over):
    import trimesh
    b = trimesh.creation.box(size); b.apply_translation(-b.bounds[0]); b.export(tmp_path / "box.stl")
    case = dict(mesh="box.stl", h=2.0, build_axis="z", supports=[dict(type="fixed", where=dict(plane=dict(axis="x", at="min")))],
                loads=[dict(force=[0, 0, -10], where=dict(plane=dict(axis="x", at="max")))]); case.update(over); return case

@pytest.mark.parametrize("key, hint", [("out", "--out"), ("bucking", "buckling"), ("build-axis", "build_axis")])
def test_unknown_case_key_stops_the_run(tmp_path, key, hint):
    from layerwise import case as C
    with pytest.raises(ValueError, match=hint): C.run(_box_case(tmp_path, **{key: True}), str(tmp_path), log=lambda *a: None)
    c = _box_case(tmp_path); c["supports"][0]["where"]["plane"]["axs"] = "x"
    with pytest.raises(ValueError, match="did you mean 'axis'"): C.run(c, str(tmp_path), log=lambda *a: None)

TWO = dict(mesh=None, parts=[dict(name="hook", mesh="box.stl"), dict(name="glass", mesh="box.stl")])
HOOK = dict(supports=None, loads=None)
@pytest.mark.parametrize("over, says", [                                       # issue #69, one per row of its table: a wrong value names the field, what it got and what it takes
    (dict(build_axis="Z"), None),
    (dict(HOOK, load_case=dict(type="j_hook", bar=dict(axis="z", center=[10, 5], radius=3), pull="y-")), 'load_case j_hook, pull: got "y-", takes one of \\+x, -x'),
    (dict(HOOK, load_case=dict(type="j_hook", bar=dict(axis="z", centre=[10, 5], radius=3), pull="-y")), "unknown key 'centre' in load_case j_hook, bar: did you mean 'center'"),
    (dict(loads=[dict(force=[0, -150], where=dict(plane=dict(axis="x", at="max")))]), "load 1, force: got \\[0, -150\\], takes three numbers"),
    (dict(h=0), "h: got 0, takes a grid size in mm above zero"),
    (dict(keep=dict(box=dict(min=[8, -1, -1], max=[12, 11, 11]))), None),
    (dict(TWO, keep=[dict(part="hok")]), "keep 1: no part called 'hok'. The parts are: 'hook', 'glass'")])
def test_a_wrong_value_in_a_case_is_named(tmp_path, over, says):
    from layerwise import case as C
    c = {k: v for k, v in _box_case(tmp_path, **over).items() if v is not None}
    if says:
        with pytest.raises(ValueError, match=says): C.run(c, str(tmp_path), log=lambda *a: None)
    else: r = C.run(c, str(tmp_path), log=lambda *a: None)[0]; assert r["build_axis"] == "z" and ("keep" not in c or r["groups"][-1]["kind"] == "keep")

def test_a_mistake_is_one_plain_line_and_exit_code_1(tmp_path, capsys):
    """Issue #70: the message used to arrive under 10 to 20 lines of traceback."""
    from layerwise import cli
    f = tmp_path / "case.json"; f.write_text(json.dumps(_box_case(tmp_path, bucking=True))); assert cli.main(["run", str(f), "--quiet"]) == 1
    err = capsys.readouterr().err; assert err.startswith("layerwise: unknown key 'bucking'") and "Traceback" not in err and len(err.splitlines()) == 1
    with pytest.raises(ValueError, match="bucking"): cli.main(["run", str(f), "--quiet", "--debug"])
    f.write_text(json.dumps(_box_case(tmp_path, mesh="moved/box.stl"))); assert cli.main(["run", str(f), "--dry-run"]) == 1
    assert capsys.readouterr().err == f"layerwise: mesh not found: {os.path.join(tmp_path, 'moved/box.stl')} (paths are relative to the case file)\n"
    assert cli.main(["inspect", str(tmp_path / "nope.stl")]) == 1 and capsys.readouterr().err.startswith("layerwise: mesh not found")
    assert cli.main(["compare", str(f), str(f)]) == 1 and "mesh not found" in capsys.readouterr().err         # a case that cannot run stops compare too

def test_expand_writes_out_every_load_case(tmp_path, capsys):
    """Issue #66: with load_cases, expand printed the case back unchanged, and the file each run reads kept its load_case."""
    from layerwise import cli
    c = dict(_block(tmp_path), keep=[dict(box=dict(min=[0, 0, 0], max=[5, 30, 20]))], load_cases=[dict(name="pull", load_case=dict(type="tension_link", force=40)), dict(name="stand", load_case=dict(type="foot", floor="y min"), h=3.0)])
    f = tmp_path / "case.json"; f.write_text(json.dumps(c)); assert cli.main(["expand", str(f)]) == 0; ex = json.loads(capsys.readouterr().out); pull, stand = ex["load_cases"]
    assert ex["mesh"] == "block.stl" and "supports" not in ex and [q["name"] for q in ex["load_cases"]] == ["pull", "stand"] and not any("load_case" in q for q in ex["load_cases"])
    assert pull["supports"][0]["name"] == "held end" and pull["loads"][0]["force"] == [40.0, 0.0, 0.0] and "h" not in pull and stand["h"] == 3.0 and stand["buckling"] is True and stand["supports"][0]["name"] == "floor"
    assert cli.main(["run", str(f), "--dry-run", "--quiet", "--out", str(tmp_path / "o")]) == 0; one = json.load(open(tmp_path / "o" / "pull" / "case.json"))
    assert one["supports"] == pull["supports"] and one["loads"] == pull["loads"] and "load_case" not in one and one["keep"] == c["keep"]

def test_grid_reruns_say_so_and_print_what_moved(tmp_path, capsys):
    """Issue #72: the second solve was silent, its time uncounted, and what it measured only in results.json."""
    from layerwise import cli
    f = tmp_path / "case.json"; f.write_text(json.dumps(_box_case(tmp_path))); assert cli.main(["run", str(f), "--grid-shift", "--grid-spread"]) == 0; said = capsys.readouterr().out.splitlines()
    r = json.load(open(tmp_path / "results" / "results.json"))[0]; at = lambda t: next(i for i, l in enumerate(said) if t in l)
    assert at("running again with the grid moved a quarter, a half and three quarters") < at("with all 4 solves") and at("running again on a grid 1.25 times coarser") < at("with both solves") < at("build z: ")
    assert said[at("  grid shift, build z: mass")].count("%") == 6 and "first failure" in said[at("  grid shift")] and said[at("  grid spread (h 2 and 2.5 mm), build z: mass")].count("%") == 6
    assert "h_mm" not in r["grid_shift"] and r["total_s"] >= r["solve_s"] >= 0 and r["slice_s"] == 0 and "seconds" not in r                       # issue #83: slicing, the solver alone, and everything

def test_summary_line_parts():
    """Issue #79: the several-load-case line is built from these, so it says sliced, NEEDS SUPPORTS and the print time as a single case does."""
    from layerwise import cli
    r = dict(build_axis="x", gcode={}, needs_supports=True, needs_supports_from="slicer", support_mass_g=4.34, mass_g=10.04, print_time_min=112.2, excluded_peak=dict(warning="w"), grid_shift=dict(mass_g=0.009, sag_mm=0.156))
    assert cli.headline(r) == "build x (sliced) (NEEDS SUPPORTS: 4.34 g of them): 10.04 g" and cli.tail(r) == ", prints in 112 min\n  WARNING: w\n  grid shift, build x: mass 0.9%, sag 16%"
    assert cli.headline(dict(build_axis="z", needs_supports=True, needs_supports_from="grid", overhang_area_mm2=120.0, mass_g=3.0)) == "build z (NEEDS SUPPORTS: 120 mm2 of overhang): 3.0 g" and cli.tail({}) == ""

def test_a_warning_prints_once_under_the_summary(tmp_path, capsys, monkeypatch):
    """Issue #79: one case printed its warning in the log and again after the summary; several cases only in the log."""
    from layerwise import cli, case as C
    real = C.run; monkeypatch.setattr(C, "run", lambda *a, **k: [dict(r, excluded_peak=dict(warning="look here")) for r in real(*a, **k)])
    c = _box_case(tmp_path); f = tmp_path / "case.json"; f.write_text(json.dumps(c)); assert cli.main(["run", str(f)]) == 0; said = capsys.readouterr().out.splitlines()
    assert said.count("  WARNING: look here") == 1 and said[said.index("  WARNING: look here") - 1].startswith("build z: ")
    c["load_cases"] = [dict(name="a", loads=c["loads"]), dict(name="b", loads=[dict(c["loads"][0], force=[0, 0, -30])])]; f.write_text(json.dumps(c)); assert cli.main(["run", str(f)]) == 0; said = capsys.readouterr().out.splitlines()
    assert said.count("  WARNING: look here") == 3 and said[-2] == "  WARNING: look here" and said[-3].startswith("build z: ") and ", governs " in said[-3]      # under each case as it runs, and under the summary for the one that governs

def test_results_carry_sag_and_the_headline_numbers(tmp_path):
    from layerwise import case as C
    r = C.run(_box_case(tmp_path), str(tmp_path), log=lambda *a: None)[0]
    assert r["sag_mm"] > 0 and r["first_failure_N"] == r["strength"]["median"]["first_failure_N"] and r["governs"] == r["strength"]["median"]["governs"]

def test_load_on_a_loose_piece_is_an_error(tmp_path):
    import trimesh
    from layerwise import case as C
    a = trimesh.creation.box([10, 10, 10]); b = trimesh.creation.box([10, 10, 10]); b.apply_translation([20, 0, 0]); m = trimesh.util.concatenate([a, b]); m.apply_translation(-m.bounds[0]); m.export(tmp_path / "two.stl")
    c = _box_case(tmp_path, mesh="two.stl")
    with pytest.raises(ValueError, match="no support holds"): C.run(c, str(tmp_path), log=lambda *a: None)

def test_box_with_square_ends_fills_every_cell():
    """Rays through the corner-to-corner edge of a square face used to drop a diagonal line of cells (220 of 250 here)."""
    import trimesh
    from layerwise.voxelise import voxelise
    for size in ([20, 10, 10], [30, 20, 20], [40, 12, 12]):
        b = trimesh.creation.box(size); b.apply_translation(-b.bounds[0]); assert voxelise(b, 2.0)[0].sum() == np.prod(size) // 8

def test_nothing_holding_the_part_along_the_load_is_an_error(tmp_path):
    from layerwise import case as C
    c = _box_case(tmp_path); c["supports"][0]["dofs"] = "x"
    with pytest.raises(ValueError, match="nothing holds the part along z"): C.run(c, str(tmp_path), log=lambda *a: None)

def test_push_only_as_the_only_hold_gives_an_answer(tmp_path):
    """A block resting on a floor, held sideways only: the floor is all that carries the load (this gave NaN and 1e14 N)."""
    from layerwise import case as C
    c = _box_case(tmp_path, supports=[dict(name="floor", type="push_only", where=dict(plane=dict(axis="z", at="min"))),
                                     dict(name="side", type="fixed", dofs="xy", where=dict(plane=dict(axis="x", at="min")))],
                  loads=[dict(force=[0, 0, -10], where=dict(plane=dict(axis="z", at="max")))])
    r = C.run(c, str(tmp_path), log=lambda *a: None)[0]
    assert math.isfinite(r["sag_mm"]) and r["first_failure_N"] < 1e6 and r["reactions_N"]["floor"][2] == pytest.approx(10.0, abs=0.05)
    c["loads"][0]["force"] = [0, 0, 10]                                       # pulled off the floor: nothing holds it
    with pytest.raises((RuntimeError, ValueError), match="did not settle|nothing holds"): C.run(c, str(tmp_path), log=lambda *a: None)

def _corner_case(tmp_path, force):
    """A block in a corner: a floor under it and a wall beside it, both able to push only, and a small patch stopping it sliding along y."""
    return _box_case(tmp_path, supports=[dict(name="floor", type="push_only", where=dict(plane=dict(axis="z", at="min"))), dict(name="wall", type="push_only", where=dict(plane=dict(axis="x", at="min"))),
                                         dict(name="guide", type="fixed", dofs="y", where=dict(box=dict(min=[9, 3, -1], max=[11, 7, 1])))],
                     loads=[dict(force=force, where=dict(plane=dict(axis="z", at="max")))])

def test_two_push_only_planes_each_push_their_own_way(tmp_path, monkeypatch):
    from layerwise import case as C
    r = C.run(_corner_case(tmp_path, [-5, 0, -10]), str(tmp_path), log=lambda *a: None)[0]; R = r["reactions_N"]
    assert R["floor"][2] == pytest.approx(10.0, abs=0.05) and R["wall"][0] == pytest.approx(5.0, abs=0.05) and R["balance_check"] == pytest.approx([0, 0, 0], abs=0.05)
    assert [q["pushes"] for q in r["groups"][:2]] == ["+z", "+x"]
    if fea.core_path():                                                       # the Python solver gives the same answer
        monkeypatch.setenv("LAYERWISE_CORE", "off"); r2 = C.run(_corner_case(tmp_path, [-5, 0, -10]), str(tmp_path), log=lambda *a: None)[0]
        assert r2["sag_mm"] == pytest.approx(r["sag_mm"], rel=1e-3) and r2["first_failure_N"] == pytest.approx(r["first_failure_N"], rel=1e-3) and r2["reactions_N"]["wall"][0] == pytest.approx(5.0, abs=0.05)

def test_a_push_only_wall_cannot_pull(tmp_path):
    from layerwise import case as C
    with pytest.raises((RuntimeError, ValueError), match="did not settle|nothing holds"): C.run(_corner_case(tmp_path, [5, 0, -10]), str(tmp_path), log=lambda *a: None)   # pushed away from the wall: nothing holds it along x

def test_an_old_core_says_to_rebuild(tmp_path):
    old = _program(tmp_path / "old-core", "print('LWS2')")
    with pytest.raises(RuntimeError, match="cargo build --release"): fea.core_check(str(old))

def test_3mf_with_several_objects_needs_one_named(tmp_path):
    import zipfile, trimesh
    from layerwise.voxelise import load
    def obj(i, size):
        m = trimesh.creation.box(size); v = "".join(f'<vertex x="{p[0]}" y="{p[1]}" z="{p[2]}"/>' for p in m.vertices); t = "".join(f'<triangle v1="{f[0]}" v2="{f[1]}" v3="{f[2]}"/>' for f in m.faces)
        return f'<object id="{i}" type="model"><mesh><vertices>{v}</vertices><triangles>{t}</triangles></mesh></object>'
    model = f'<model><resources>{obj(1, [10, 10, 10])}{obj(2, [30, 10, 10])}</resources><build><item objectid="1"/><item objectid="2"/></build></model>'
    cfg = '<config><object id="1">\n<metadata key="name" value="small"/></object><object id="2">\n<metadata key="name" value="large"/></object></config>'
    p = tmp_path / "two.3mf"
    with zipfile.ZipFile(p, "w") as z: z.writestr("3D/3dmodel.model", model); z.writestr("Metadata/model_settings.config", cfg)
    with pytest.raises(ValueError, match="holds 2 objects(.|\n)*'large'"): load(str(p))
    m, info = load(str(p), "large"); assert m.extents.max() == pytest.approx(30) and info["object"] == dict(index=1, name="large")
    assert load(str(p), 0)[0].extents.max() == pytest.approx(10) and load(str(p), "1")[1]["object"]["name"] == "large"

def test_inspect_writes_its_picture_where_it_is_run(tmp_path, monkeypatch):
    import trimesh
    from layerwise import cli
    src = tmp_path / "elsewhere"; src.mkdir(); trimesh.creation.box([10, 10, 10]).export(src / "box.stl"); here = tmp_path / "here"; here.mkdir(); monkeypatch.chdir(here)
    cli.main(["inspect", str(src / "box.stl")]); assert (here / "box_views.png").exists() and not (src / "box_views.png").exists()
    cli.main(["inspect", str(src / "box.stl"), "--out", str(tmp_path / "pics")]); assert (tmp_path / "pics" / "box_views.png").exists()

@needs_core
def test_gcode_layers_counted_for_any_slicer(tmp_path):
    """PrusaSlicer writes ;LAYER_CHANGE and ;Z:, not Bambu's ; Z_HEIGHT: the count comes from the heights of printed moves."""
    from layerwise import gcode
    lines = ["M83", ";TYPE:Perimeter"]
    for k in range(5): lines += [";LAYER_CHANGE", f";Z:{0.2 * (k + 1):.1f}", f"G1 Z{0.2 * (k + 1):.1f} F600", "G1 X0 Y0", "G1 X10 Y0 E0.4", "G1 X10 Y10 E0.4"]
    p = tmp_path / "prusa.gcode"; p.write_text("\n".join(lines)); assert gcode.read(str(p), 1.0)["info"]["layers"] == 5

@needs_core
def test_core_displacement_on_a_grid_too_small_to_coarsen(monkeypatch):
    """With one multigrid level the dense solve ignored the held dofs, so every displacement carried a huge rigid shift
    (stresses and reactions were right, which is why it went unseen)."""
    s = np.ones((10, 5, 5), bool); M = fea.Model(s, (0, 0, 0), 2.0, 2, sym_y=False, log=lambda *a: None)
    z = M.X[:, 2]; bot = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]; F = np.zeros(3 * M.nn); F[3 * top + 2] = -10 / len(top)
    fx = np.concatenate([3 * bot + d for d in range(3)]); u = M.solve(fx, F).copy(); monkeypatch.setenv("LAYERWISE_CORE", "off"); v = M.solve(fx, F)
    assert abs(u[fx]).max() == 0 and abs(u - v).max() < 1e-6 * abs(v).max()

# ---- seeing the setup: where each support and load landed, before any solve

def test_dry_run_places_groups_and_writes_the_picture(tmp_path, capsys):
    from layerwise import cli
    c = _box_case(tmp_path, size=(20, 10, 4)); c["supports"][0]["name"] = "clamp"; c["loads"][0]["where"] = dict(all=[dict(plane=dict(axis="z", at="max")), dict(box=dict(min=[15, -1, -1], max=[21, 11, 5]))])
    (tmp_path / "case.json").write_text(json.dumps(c)); out = tmp_path / "o"; cli.main(["run", str(tmp_path / "case.json"), "--dry-run", "--out", str(out), "--quiet"])
    said = capsys.readouterr().out; g = {q["name"]: q for q in json.load(open(out / "setup.json"))["groups"]}
    assert (out / "setup.png").stat().st_size > 10000 and not (out / "results.json").exists() and "Nothing was solved" in said and "clamp" in said
    assert g["clamp"]["kind"] == "fixed" and "x min" in g["clamp"]["on_faces"] and "x max" not in g["clamp"]["on_faces"] and g["clamp"]["nodes"] == 6 * 3
    L = g["load 1"]; assert L["force_N"] == [0, 0, -10] and L["on_faces"] == ["x max", "y min", "y max", "z max"] and L["box_mm"][0][2] == 4.0 and L["centre_mm"][0] == pytest.approx(18.0)

def test_run_writes_setup_first_and_maps_look_at_the_profile(tmp_path):
    from layerwise import cli, plot
    c = _box_case(tmp_path, size=(20, 10, 4)); (tmp_path / "case.json").write_text(json.dumps(c)); out = tmp_path / "o"
    cli.main(["run", str(tmp_path / "case.json"), "--out", str(out), "--quiet", "--no-summary"]); r = json.load(open(out / "results.json"))[0]
    assert (out / "setup.png").exists() and (out / "map_build_z.png").exists() and [q["kind"] for q in r["groups"]] == ["fixed", "force"]
    assert plot.thinnest([[0, 0, 0], [20, 10, 4]]) == "z" and plot.thinnest([[0, 0, 0], [3, 10, 40]]) == "x"
    c["view"] = "all"; (tmp_path / "case.json").write_text(json.dumps(c)); cli.main(["run", str(tmp_path / "case.json"), "--out", str(out), "--quiet", "--no-summary"])
    assert all((out / f"map_build_z_along_{v}.png").exists() for v in "xyz")

# ---- compare and sensitivity: verdicts that follow the design, not the grid

def _res(**over):
    r = dict(build_axis="y", grid_mm=1.0, applied_load_N=100.0, mass_g=13.33, mass_source="grid", sag_mm=2.0, smooth_score_N=300.0, strength_to_weight_N_per_g=20.8, first_failure_N=277.0,
             strength=dict(median=dict(first_failure_N=277.0)), mesh=dict(volume_cm3=10.0), hot_spots=[dict(at_mm=[8.4, 8.0, 32.4], kind="in-layer", share_of_peak=1.0), dict(at_mm=[8.4, -8.0, 32.4], kind="in-layer", share_of_peak=1.0)])
    r.update(over); return r

def test_compare_credits_a_lighter_part_on_the_same_grid():
    from layerwise import compare as X
    a = _res(grid_shift=dict(mass_g=0.03, first_failure_N=0.03, sag_mm=0.04, smooth_score_N=0.03, strength_to_weight_N_per_g=0.04)); b = _res(mass_g=13.05, strength_to_weight_N_per_g=21.2, strength=dict(median=dict(first_failure_N=276.7)), mesh=dict(volume_cm3=9.79))
    t = X.compare([a], [b]); assert "B lighter (CAD volume -2.1%" in t and "B is lighter with strength within noise: B is better per gram" in t     # issue #27: this read "Neither design is better"
    assert "lighter" not in X.compare([a], [dict(b, grid_mm=1.25)]).split("WARNING")[0]                                                       # different grids: the sign is not reliable
    assert "lighter" not in X.compare([a], [dict(b, mesh=dict(volume_cm3=10.2))])                                                               # volume up but grid mass down: no verdict

def test_compare_takes_sliced_mass_as_exact():
    from layerwise import compare as X
    a = _res(mass_g=327.0, mass_source="gcode"); b = _res(mass_g=249.0, mass_source="gcode"); t = X.compare([a], [b])
    row = [l for l in t.splitlines() if l.startswith("mass")][0]; assert "B better" in row and "0.5%" in row                                    # issue #19: this read "within grid noise"
    assert "not judged" in X.compare([a], [_res(mass_g=249.0)])

def test_compare_uses_grid_shift_when_grids_match():
    from layerwise import compare as X
    a = _res(grid_shift=dict(first_failure_N=0.01, mass_g=0.01)); b = _res(strength=dict(median=dict(first_failure_N=290.0))); t = X.compare([a], [b])
    assert "B better" in [l for l in t.splitlines() if l.startswith("first failure")][0] and "grid_shift" in t                                 # +4.7% against a measured 1%, not the 10% default

def test_compare_knows_a_mirror_twin_is_the_same_hot_spot():
    from layerwise import compare as X
    b = _res(hot_spots=[dict(at_mm=[7.6, -8.8, 33.0], kind="in-layer", share_of_peak=1.0)]); assert "same place" in X.compare([_res()], [b])   # issue #32: this read "moved 18 mm"
    far = _res(hot_spots=[dict(at_mm=[40.0, 0.0, 5.0], kind="in-layer", share_of_peak=1.0)]); assert "moved" in X.compare([_res()], [far])

def _tee(tmp_path, arm_z, **over):
    """A plate on a wall with an arm sticking out, symmetric about y = 0."""
    import trimesh
    plate = trimesh.creation.box([6, 20, 60]); plate.apply_translation([3, 0, 30]); arm = trimesh.creation.box([64, 20, 8]); arm.apply_translation([38, 0, arm_z])
    m = trimesh.boolean.union([plate, arm]); m.export(tmp_path / "tee.stl")
    c = dict(mesh="tee.stl", h=2.0, build_axis="z", supports=[dict(type="fixed", where=dict(plane=dict(axis="x", at="min")))],       # built along z, the print is symmetric about y = 0 too
             loads=[dict(force=[0, 0, -50], where=dict(all=[dict(plane=dict(axis="z", at=arm_z + 4)), dict(box=dict(min=[27, -11, 0], max=[41, 11, 99]))]))]); c.update(over); return c

def test_sensitivity_blocks_are_symmetric_and_whole(tmp_path):
    from layerwise import case as C
    r = C.run(_tee(tmp_path, 40.0), str(tmp_path), log=lambda *a: None)[0]; s = r["sensitivity"]; blocks = r["_fields"]["blocks"]
    assert s["block_mm"][1] == 10.0 and len(s["block_mm"]) == 3                                      # the 20 mm width is two blocks of 10, not 12 + 8
    by = {}
    for q in blocks: by.setdefault((q["box_mm"][0][0], q["box_mm"][0][2]), []).append(q["mass_g"])
    assert all(len(v) == 2 and v[0] == pytest.approx(v[1], rel=1e-6) for v in by.values())            # mirror-image blocks weigh the same
    assert s["add"] and "unstable" in s and all(q["box_mm"][0][0] < 20 for q in s["add"])             # add at the arm root

def test_keep_regions_are_never_offered_for_removal(tmp_path):
    from layerwise import case as C
    c = _tee(tmp_path, 40.0); r = C.run(c, str(tmp_path), log=lambda *a: None)[0]; tip = lambda r: [q for q in r["sensitivity"]["remove"] if q["box_mm"][1][0] > 60]
    assert tip(r)                                                                                     # the arm beyond the load carries nothing in this load case
    c["keep"] = [dict(box=dict(min=[60, -11, 30], max=[71, 11, 50]))]; r = C.run(c, str(tmp_path), log=lambda *a: None)[0]
    assert not tip(r) and any(q.get("kept") for q in r["_fields"]["blocks"]) and r["groups"][-1]["kind"] == "keep"

# ---- supports and loads

def test_facing_and_outermost_pick_the_top_face_only(tmp_path):
    """Issue #29: a slab through a hook's arm took the underside and both side faces as well as the top."""
    from layerwise import case as C, library
    c = _tee(tmp_path, 40.0); c.pop("supports"); c.pop("loads"); c["load_case"] = dict(type="wall_hook", wall="x min", down="-z", at=50, fixing="face", force=50)
    r = C.run(c, str(tmp_path), log=lambda *a: None, dry_run=True)[0]; L = [q for q in r["groups"] if q["kind"] == "force"][0]
    assert L["box_mm"][0][2] == L["box_mm"][1][2] == 44.0 and L["nodes"] == 11 * 3                   # the arm's top face (z = 44), 20 mm wide and three node rows along x
    old = dict(c, load_case=None); old.pop("load_case"); ex = library.expand(c, str(tmp_path)); old["supports"] = ex["supports"]; old["loads"] = [dict(force=[0, 0, -50], where=library.surf(ex["loads"][0]["where"]["all"][0]))]
    S = [q for q in C.run(old, str(tmp_path), log=lambda *a: None, dry_run=True)[0]["groups"] if q["kind"] == "force"][0]; assert S["box_mm"][0][2] == 36.0 and S["nodes"] > 2 * L["nodes"]   # what it used to take

def test_peak_inside_the_skipped_zone_is_reported(tmp_path):
    from layerwise import case as C
    said = []; r = C.run(_box_case(tmp_path, size=(40, 10, 6), h=1.0), str(tmp_path), log=lambda *a: said.append(" ".join(map(str, a))))[0]; p = r["excluded_peak"]
    assert p["beside"] == "fixed 1" and p["at_mm"][0] < 2.6 and p["utilisation"] > 1.0 and "warning" not in p and not any("WARNING" in s for s in said)   # a cantilever's root is beside its clamp: reported, no alarm
    c = _corner_case(tmp_path, [-5, 0, -10]); c["loads"][0]["where"] = dict(all=[dict(plane=dict(axis="z", at="max")), dict(box=dict(min=[15, -1, 0], max=[21, 11, 11]))])
    p = C.run(c, str(tmp_path), log=lambda *a: None)[0]["excluded_peak"]; assert ("warning" in p) == (p["utilisation"] > 1.2 and p["beside"] in ("floor", "wall"))                # beside a bearing surface it may be real

# ---- print orientation: supports, and settings the grid cannot see

def test_overhang_flag_by_orientation(tmp_path):
    import trimesh
    from layerwise import case as C, overhang
    r = {q["build_axis"]: q for q in C.run(_tee(tmp_path, 40.0, build_axis="all"), str(tmp_path), log=lambda *a: None)}
    assert r["z"]["needs_supports"] and r["z"]["overhang_area_mm2"] == pytest.approx(64 * 20, rel=0.1)       # plate upright: the whole underside of the arm hangs in the air
    assert not r["y"]["needs_supports"] and r["y"]["overhang_area_mm2"] == 0                                 # on its side it is an extrusion: nothing overhangs
    s = np.ones((20, 10, 12), bool); s[6:12, :, 4:8] = False; assert overhang.area(s, 1.0, 2) == 0           # a 6 mm slot through the part bridges
    s = np.ones((40, 10, 12), bool); s[5:35, :, 4:8] = False; assert overhang.area(s, 1.0, 2) == 280.0       # a 30 mm one does not (its two ends lean on the sides)
    s = np.zeros((20, 10, 12), bool)
    for k in range(12): s[:8 + k, :, k] = True                                                               # a 45 degree overhang prints without supports
    assert overhang.area(s, 1.0, 2) == 0
    s = np.zeros((40, 10, 12), bool)
    for k in range(12): s[:8 + 2 * k, :, k] = True                                                           # twice as shallow does not
    assert overhang.area(s, 1.0, 2) > 50

def test_walls_thinner_than_a_cell_are_flagged(tmp_path):
    from layerwise import case as C, compare as X
    said = []; c = _box_case(tmp_path, size=(42, 21, 21), h=1.5); c["print"] = dict(walls=2, line=0.42)
    a = C.run(c, str(tmp_path), log=lambda *x: said.append(" ".join(map(str, x))))[0]; c["print"]["walls"] = 3; b = C.run(c, str(tmp_path), log=lambda *x: None)[0]
    assert "walls" in a["unresolved_print_settings"] and any("thinner than one 1.5 mm cell" in s for s in said) and a["mass_g"] == b["mass_g"]     # issue #20: 2 and 3 walls give the same grid
    for q in (a, b): q.pop("_fields")
    assert "cannot show that change" in X.compare([a], [b])

# ---- hooks

def test_over_edge_hook_bears_on_the_panel_and_tugs_outward(tmp_path):
    """A saddle over a 10 mm panel with a cradle arm to one side."""
    import trimesh
    from layerwise import case as C
    top = trimesh.creation.box([18, 16, 4]); top.apply_translation([9, 8, 38]); inner = trimesh.creation.box([4, 16, 20]); inner.apply_translation([2, 8, 26]); outer = trimesh.creation.box([4, 16, 36]); outer.apply_translation([16, 8, 18])
    arm = trimesh.creation.box([20, 16, 4]); arm.apply_translation([26, 8, 2]); lip = trimesh.creation.box([4, 16, 10]); lip.apply_translation([34, 8, 5]); trimesh.boolean.union([top, inner, outer, arm, lip]).export(tmp_path / "saddle.stl")
    c = dict(mesh="saddle.stl", h=1.0, build_axis="y", load_case=dict(type="over_edge_hook", down="-z", across="x", panel=[4, 14], seat=36, cradle=[20, 30], force=50))
    r = C.run(c, str(tmp_path), log=lambda *a: None)[0]; R = r["reactions_N"]; g = {q["name"]: q for q in r["groups"]}
    assert R["panel edge"][2] == pytest.approx(50.0, abs=0.1) and R["panel face 2"][0] == pytest.approx(-R["panel face 1"][0], abs=0.1) and R["panel face 2"][0] > 1          # hangs on the edge; the two faces resist the turning
    assert g["load on the cradle"]["box_mm"][0][2] == g["load on the cradle"]["box_mm"][1][2] == 4.0 and [g[k]["pushes"] for k in ("panel edge", "panel face 1", "panel face 2")] == ["+z", "-x", "+x"]
    c["load_case"]["tug"] = 45; t = C.run(c, str(tmp_path), log=lambda *a: None)[0]
    assert t["groups"][-1]["force_N"] == pytest.approx([35.355, 0, -35.355], abs=1e-3) and t["reactions_N"]["panel edge"][2] == pytest.approx(35.36, abs=0.1) and t["first_failure_N"] < r["first_failure_N"]   # the outward tug governs

def test_j_hook_on_a_bar(tmp_path):
    import trimesh
    from layerwise import case as C
    ring = trimesh.creation.annulus(8, 13, 10); ring.apply_translation([0, 40, 5]); cut = trimesh.creation.box([14, 30, 12]); cut.apply_translation([-9, 28, 5]); shank = trimesh.creation.box([5, 44, 10]); shank.apply_translation([10.5, 18, 5])
    trimesh.boolean.union([trimesh.boolean.difference([ring, cut]), shank]).export(tmp_path / "j.stl")
    c = dict(mesh="j.stl", h=1.0, build_axis="z", load_case=dict(type="j_hook", bar=dict(axis="z", center=[0, 40], radius=8), pull="-y", force=60))
    r = C.run(c, str(tmp_path), log=lambda *a: None)[0]; g = {q["name"]: q for q in r["groups"]}
    assert r["reactions_N"]["bar"][1] == pytest.approx(60.0, abs=0.1) and g["bar"]["box_mm"][0][1] >= 46.5 and g["pull"]["box_mm"][1][1] <= 0 + 3.01 and r["first_failure_N"] > 0   # bears on the top of the bend, pulled at the shank's end
    thin = dict(c, load_case=dict(c["load_case"], bar=dict(axis="z", center=[0, 40], radius=3))); g = {q["name"]: q for q in C.run(thin, str(tmp_path), log=lambda *a: None, dry_run=True)[0]["groups"]}
    assert g["bar"]["nodes"] > 0 and g["bar"]["box_mm"][0][1] >= 46.5 and abs(g["bar"]["centre_mm"][0]) < 2.5        # issue 71: a 6 mm rail in a 16 mm bend slides up until it touches, and bears on a narrow arc at the top
    with pytest.raises(ValueError, match="the bar does not touch the part"): C.run(dict(c, load_case=dict(c["load_case"], bar=dict(axis="z", center=[40, 40], radius=3))), str(tmp_path), log=lambda *a: None, dry_run=True)

def test_example_cases_are_well_formed():
    """Every case file in examples passes the key check, bare and expanded, and the README names every folder (where each model came from)."""
    import glob
    from layerwise import case as C, library
    ex = os.path.join(os.path.dirname(__file__), "..", "examples"); readme = open(os.path.join(ex, "README.md")).read(); files = sorted(glob.glob(os.path.join(ex, "*", "case*.json")))
    for f in files:
        c = json.load(open(f)); top = {k: v for k, v in c.items() if k != "load_cases"}
        for lc in c.get("load_cases", [{}]): s = {**top, **{k: v for k, v in lc.items() if k != "name"}}; C.check_keys(s); C.check_keys(library.expand(s, os.path.dirname(f)))
    assert len(files) >= 15 and all(f"`{d}" in readme for d in os.listdir(ex) if os.path.isdir(os.path.join(ex, d)))

def test_overlapping_bodies_and_cavities_voxelise_right():
    """Issue #53: two closed bodies that overlap read as a hole where they met (the spool holder's grid was 11% short)."""
    import trimesh
    from layerwise.voxelise import voxelise
    a = trimesh.creation.box([20, 10, 10]); b = trimesh.creation.box([20, 10, 10]); b.apply_translation([10, 0, 0]); m = trimesh.util.concatenate([a, b]); m.apply_translation(-m.bounds[0])
    assert voxelise(m, 2.0)[0].sum() == 30 * 10 * 10 // 8
    outer = trimesh.creation.box([20, 20, 20]); inner = trimesh.creation.box([8, 8, 8]); inner.invert(); m = trimesh.util.concatenate([outer, inner]); m.apply_translation(-m.bounds[0])
    assert voxelise(m, 2.0)[0].sum() == (20 ** 3 - 8 ** 3) // 8                                    # a shell facing inwards is still a cavity

# ---- what the slicer says: print time, supports

@needs_core
def test_gcode_reports_supports_overhangs_and_time(tmp_path):
    from layerwise import gcode
    lines = ["; estimated printing time (normal mode) = 1h 30m 30s", "M83", "; FEATURE: Outer wall", "; Z_HEIGHT: 0.2", "G1 Z0.2", "G1 X0 Y0", "G1 X10 Y0 E0.5", "; FEATURE: Support", "G1 X10 Y10 E0.25",
             "; FEATURE: Overhang wall", "G1 X0 Y10 E0.5", "; FEATURE: Bridge", "G1 X0 Y0 E0.5"]
    p = tmp_path / "s.gcode"; p.write_text("\n".join(lines)); i = gcode.read(str(p), 1.0)["info"]; a = math.pi * 1.75 ** 2 / 4
    assert i["print_time_min"] == 90.5 and i["support_mm3"] == pytest.approx(0.25 * a, abs=0.06) and i["overhang_wall_mm3"] == pytest.approx(0.5 * a, abs=0.06) and i["bridge_mm3"] == pytest.approx(0.5 * a, abs=0.06)
    assert i["left_out_mm3"] == 0 and i["wall_mm3"] == pytest.approx(1.0 * a, abs=0.06)                                           # the support is counted on its own, not as part of the print
    (tmp_path / "none.gcode").write_text("G1 X1\n"); q = tmp_path / "prusa.gcode"; q.write_text("G1 X1\n" * 50 + "; estimated printing time (normal mode) = 2d 1h 2m 3s\n"); assert gcode.print_time_min(str(q)) == pytest.approx(2 * 1440 + 62.05, abs=0.06)
    assert gcode.print_time_min(str(tmp_path / "s.gcode")) == 90.5 and gcode.print_time_min(str(q.parent / "none.gcode")) is None

def test_several_load_cases_in_one_run(tmp_path, capsys):
    """Issue #22: on one load case alone, plastic that another case needs is offered for removal."""
    from layerwise import cli
    c = _tee(tmp_path, 40.0); mid = c.pop("loads"); tip = [dict(force=[0, 0, -20], where=dict(plane=dict(axis="x", at="max")))]
    c["load_cases"] = [dict(name="mid arm", loads=mid), dict(name="tip", loads=tip)]; (tmp_path / "case.json").write_text(json.dumps(c)); out = tmp_path / "o"
    cli.main(["run", str(tmp_path / "case.json"), "--out", str(out), "--quiet"]); said = capsys.readouterr().out; r = json.load(open(out / "results.json"))[0]
    one = json.load(open(out / "mid_arm" / "results.json"))[0]; far = lambda q: q["box_mm"][1][0] > 60
    assert any(far(q) for q in one["sensitivity"]["remove"]) and not any(far(q) for q in r["sensitivity"]["remove"])       # the tip is spare for the mid-arm load, but not once the tip load is counted
    L = r["load_cases"]; assert set(L) == {"mid arm", "tip"} and r["governing_load_case"] == min(L, key=lambda k: L[k]["load_factor"]) and r["first_failure_N"] == L[r["governing_load_case"]]["first_failure_N"]
    assert L["tip"]["load_factor"] == pytest.approx(L["tip"]["first_failure_N"] / 20, rel=1e-3) and (out / "tip" / "setup.png").exists() and (out / "tip" / "map_build_z.png").exists()
    g = r["governing_load_case"]; o = next(k for k in L if k != g); line = next(l for l in said.splitlines() if l.startswith("build z "))
    assert f", governs {g}: first failure {r['first_failure_N']} N ({r['strength']['p25']['first_failure_N']}-" in line and f"(x{L[g]['load_factor']:.2f}), {r['governs']}; {o} x{L[o]['load_factor']:.2f}" in line   # issue #79
    c["load_cases"][0]["lods"] = 1; (tmp_path / "case.json").write_text(json.dumps(c))
    assert cli.main(["run", str(tmp_path / "case.json"), "--out", str(out), "--quiet"]) == 1 and "unknown key 'lods'" in capsys.readouterr().err

def test_3d_view_page_holds_every_element(tmp_path):
    """A run writes view_build_<axis>.html beside its maps: one file, no outside scripts, every solved element in it."""
    import base64, gzip, re, json as J
    from layerwise import cli
    case = _box_case(tmp_path); (tmp_path / "case.json").write_text(J.dumps(case)); assert cli.main(["run", str(tmp_path / "case.json"), "--quiet", "--no-summary"]) == 0
    res = J.load(open(tmp_path / "results" / "results.json"))[0]; html = (tmp_path / "results" / f"view_build_{res['build_axis']}.html").read_text()
    assert "http://" not in html and "https://" not in html and "<script src" not in html
    d = J.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1)); raw = gzip.decompress(base64.b64decode(d["b64"]))
    assert d["n"] == res["elements"] and len(raw) == 9 * d["n"] and d["build"] == res["build_axis"]
    assert [g["kind"] for g in d["groups"]].count("force") == 1 and d["up"] in (-3, -2, -1, 1, 2, 3)
    assert [q["at"] for q in d["hot"]] == [q["at_mm"] for q in res["hot_spots"]] and [q["n"] for q in d["hot"]] == list(range(1, len(d["hot"]) + 1)) and d["weak"]["at"] == res["weakest_spot_at_mm"]   # issue 67: every hot spot, numbered as in results.json

def test_3d_view_includes_keep_regions(tmp_path):
    from layerwise import case as C, view3d
    case = _box_case(tmp_path, keep=[dict(box=dict(min=[8, 3, 3], max=[12, 7, 7]))])
    result = C.run(case, str(tmp_path), log=lambda *a: None)[0]
    assert [q["kind"] for q in view3d.payload(result)["groups"]].count("keep") == 1

def test_labels_keep_off_hot_spots_and_panels_fit():
    """Issues 67 and 68: a force's label goes outside the part on a leader that misses the hot spots, its arrow stops short
    of one, and the panel is the part, the arrows and the labels, not a third of the picture."""
    import numpy as np
    from layerwise import plot
    ext = [0, 40, 0, 80]; hot = [np.array([20.0, 31.0])]; mk = lambda: [dict(head=np.array([20.0, 18.0]), dir=np.array([0.0, -1.0]), L=13.0, label="150 N", c="k", dash=False)]
    a = mk(); lim = plot._limits(ext, a); assert lim[0] == -4 and lim[1] == 44 and lim[2] == -4 and lim[3] == 84
    free = mk(); plot._place(free, ext, lim, 4.0); assert free[0]["tail"][1] == pytest.approx(31.0)                      # nothing to avoid: the full arrow, its tail where the hot spot will be
    lim2 = plot._place(a, ext, lim, 4.0, hot); q = a[0]; x, y = q["text"][:2]
    assert plot._clear(q["tail"], q["head"], hot) > 1.5 * plot.RING / 4.0 and plot._clear(q["tail"], np.array([x, y]), hot) > 1.5 * plot.RING / 4.0
    assert (x < ext[0] or x > ext[1]) and q["leader"] and (lim2[0] < lim[0] or lim2[1] > lim[1])

def test_plastic_that_lifted_off_a_wall_is_checked():
    """Issue 43: beside a push-only wall only the cells touching bearing nodes are skipped. The old rule (2.5 mm beside the
    whole face) hid the back of a screwed bracket above its screw and read far higher."""
    import json as J, os
    from layerwise import case as C
    base = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket")
    if not os.path.exists(os.path.join(base, "l_bracket.stl")): pytest.skip("example mesh not generated")
    c = J.load(open(os.path.join(base, "case.json"))); c.update(h=1.0, build_axis="z")
    new = C.run(c, base, log=lambda *x: None)[0]; old = C.run(dict(c, exclude_bearing_only=False), base, log=lambda *x: None)[0]
    assert new["elements_checked"] > old["elements_checked"] and new["first_failure_N"] < 0.8 * old["first_failure_N"]
    assert C.run(dict(c, exclude_bearing_only=True), base, log=lambda *x: None)[0]["first_failure_N"] == new["first_failure_N"]

def test_push_only_support_can_opt_out_of_exclusion():
    from layerwise import case as C
    base = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket")
    if not os.path.exists(os.path.join(base, "l_bracket.stl")): pytest.skip("example mesh not generated")
    c = json.load(open(os.path.join(base, "case.json"))); c.update(h=1.0, build_axis="z")
    checked = C.run(c, base, log=lambda *a: None)[0]["elements_checked"]
    wall = next(q for q in c["supports"] if q["type"] == "push_only")
    wall["exclude"] = False
    result = C.run(c, base, log=lambda *a: None)[0]
    assert result["elements_checked"] > checked

def test_weakest_spot_sees_a_notch_the_headline_cannot(tmp_path):
    """Issue 74: a notch a few cells across is too small to move the 99.8th percentile, but it sets the weakest spot."""
    import trimesh
    from layerwise import case as C
    def bar(notch):
        m = trimesh.creation.box((60, 12, 12)); m.apply_translation((30, 6, 6))
        if notch: m = m.difference(trimesh.creation.cylinder(3.0, 30, transform=trimesh.transformations.rotation_matrix(np.pi / 2, (1, 0, 0), (0, 0, 0)) @ np.eye(4)).apply_translation((12, 6, 12)))
        m.export(tmp_path / ("n.stl" if notch else "p.stl")); return "n.stl" if notch else "p.stl"
    def run(mesh): return C.run(dict(mesh=mesh, h=1.0, build_axis="y", material="PETG", supports=[{"type": "fixed", "where": {"plane": {"axis": "x", "at": "min"}}}],
                                     loads=[{"force": [0, 0, -20], "where": {"plane": {"axis": "x", "at": "max"}}}]), str(tmp_path), log=lambda *a: None)[0]
    try: a, b = run(bar(False)), run(bar(True))
    except Exception as e: pytest.skip(f"no mesh boolean engine here: {e}")
    assert b["weakest_spot_N"] < 0.85 * a["weakest_spot_N"] and b["first_failure_at"] and all("spot_N" in q and "sets_headline" in q for q in b["hot_spots"])
    assert abs(b["weakest_spot_at_mm"][0] - 12) < 4 and b["weakest_spot_at_mm"][2] > 8                     # at the notch, on the stretched side


OWN = dict(Ep=1790.0, Ez=1580.0, nu=0.38, Gz_factor=0.85, Xt=48.0, Zt=23.0, S=20.0)
def test_a_material_dict_takes_density_in_g_per_cm3(tmp_path):
    """Issue #78: a printed dict took g/mm3 and an isotropic one g/cm3, so a copied figure was out by 1000 in mass."""
    from layerwise import case as C
    def run(m): said = []; r = C.run(_box_case(tmp_path, material=m), str(tmp_path), log=lambda *x: said.append(" ".join(map(str, x))))[0]; return r, [x for x in said if "rho" in x]
    (new, n1), (old, n2), (petg, n3) = run(dict(OWN, rho=1.25)), run(dict(OWN, rho=1.25e-3)), run("PETG")
    assert new["mass_g"] == old["mass_g"] == petg["mass_g"] > 0 and not n1 and not n3 and len(n2) == 1 and "read as g/mm3" in n2[0] and "1.25 g/cm3" in n2[0]
    assert new["material_source"] == "the case's own figures" and fea.resolve_material(dict(OWN, rho=1.25))["rho"] == pytest.approx(1.25e-3)
    show = materials.describe(materials.material("PETG")); row = lambda k: next(x.split()[1:3] for x in show.splitlines() if x.split()[0] == k)
    assert row("rho") == ["1.25", "g/cm3"] and row("Xt") == ["48", "MPa"] and materials.material("PETG")["rho"] == 1.25e-3           # shown in the case file's unit, kept in the solver's

@pytest.mark.parametrize("material, says", [
    (dict(OWN, rho=1.25, rhy="typo"), "unknown key.*rhy"),
    (dict(OWN, rho=1.25, source="not internally resolved", typo=1), "unknown key.*source.*typo"),
    (dict(OWN, rho=1.25, family="PETG", level="median", anchor="test", source="test", provenance={}, warnings=[]), "copied resolved-material.*g/mm3"),
    ({k: v for k, v in dict(materials.material("PETG"), rho=0.00125).items() if k != "Xt"}, "resolved-material dict lacks.*Xt"),
    (dict(isotropic=True, E=1000, nu=0.3, rho=1.2, strengh=10), "unknown key.*strengh"),
])
def test_custom_material_unknown_keys_stop(tmp_path, material, says):
    from layerwise import case as C
    with pytest.raises(ValueError, match=says): C.run(_box_case(tmp_path, material=material), str(tmp_path), log=lambda *a: None)

def test_base_overrides_figures_of_a_family(tmp_path):
    """Issue #78: a datasheet gives two or three figures; the rest come from the family named in "base"."""
    from layerwise import case as C
    petg = materials.material("PETG"); m = fea.resolve_material({"base": "petg", "Xt": 50, "Zt": 30, "rho": 1.27})
    assert (m["Xt"], m["Zt"], m["Yt"], m["rho"]) == (50, 30, 30, pytest.approx(1.27e-3)) and all(m[k] == petg[k] for k in ("Ep", "Ez", "nu", "Gz_factor", "S", "Sy", "Ey"))
    assert m["source"] == petg["source"] + ", with the case's own Xt, Zt, rho" and m["provenance"]["Xt"] == "the case's own figure" and petg["Xt"] == 48.0 and fea.resolve_material({"base": "PETG"}) == petg
    a = C.run(_box_case(tmp_path), str(tmp_path), log=lambda *x: None)[0]; b = C.run(_box_case(tmp_path, material={"base": "PETG", "Xt": 24}), str(tmp_path), log=lambda *x: None)[0]
    assert b["material_source"].endswith("with the case's own Xt") and b["material"] == "PETG" and b["mass_g"] == a["mass_g"] and a["strength"]["median"]["governs"] == "in-layer"
    assert all(b["strength"][l]["first_failure_N"] == pytest.approx(a["strength"][l]["first_failure_N"] / 2, rel=2e-3) for l in ("p25", "median", "p75", "tds"))     # the figure given holds at every level

@pytest.mark.parametrize("mat, says", [
    ({"Xt": 50, "Ep": 2000}, 'material: the dict lacks "Ez", "nu", "Gz_factor", "Zt", "S", "rho". .* add "base": "PETG"'),
    ({"base": "PETG", "xt": 50}, 'material: "xt" cannot be put over "base": "PETG". The figures that can: "Ep"'),
    ({"base": "UNOBTAINIUM", "Xt": 50}, "no data for 'UNOBTAINIUM'.*\"material\": {\"base\": \"PETG\""),
    ("UNOBTAINIUM", "no data for 'UNOBTAINIUM'.*\"material\": {\"base\": \"PETG\""),
    ({"isotropic": True, "nu": 0.3}, 'the "isotropic" dict lacks "E"')])
def test_material_errors_name_case_file_keys(tmp_path, mat, says):
    """Issue #78: the messages pointed at materials.material() and anchor=, which a case file cannot say."""
    from layerwise import case as C
    with pytest.raises(ValueError, match=says) as e: C.run(_box_case(tmp_path, material=mat), str(tmp_path), log=lambda *x: None)
    assert "materials.material" not in str(e.value) and "anchor=" not in str(e.value) and "level=" not in str(e.value)

def test_inspect_finds_the_slot_and_the_bend():
    """Issue 76: the coordinates the two hook load cases ask for come from inspect, not from sectioning the mesh by hand."""
    import os, trimesh
    from layerwise.profile import profile
    ex = os.path.join(os.path.dirname(__file__), "..", "examples")
    s = profile(trimesh.load(os.path.join(ex, "shower_hook", "shower_hook.stl")))["slots"][0]                 # the case file's own figures: panel [3.5, 14.1], seat 53.0
    assert s["across"] == "x" and s["faces"] == pytest.approx([3.5, 14.1], abs=0.05) and s["seat"] == pytest.approx(53.0, abs=0.05) and s["opens"] == "-y"
    b = profile(trimesh.load(os.path.join(ex, "bungee_hook", "bungee_hook.stl")))["bends"][0]
    assert b["axis"] == "z" and b["center"] == pytest.approx([10.1, 60.9], abs=0.1) and b["radius"] == pytest.approx(11.69, abs=0.1) and b["opens"] == "-y"
    box = trimesh.creation.box((20, 10, 5)); assert profile(box)["slots"] == [] and profile(box)["bends"] == []

def test_sliced_cells_blend_by_wall_share():
    """Issue 93: a sliced cell's stiffness is its wall share of solid plus infill for the rest, and the wall plastic in a
    part-wall cell is checked at the stress it takes at full stiffness."""
    s = np.ones((3, 5, 40), bool)
    def tip(d):
        M = fea.Model(s, (0, 0, 0), 1.0, 2, sym_y=False, log=lambda *a: None, dense=np.full(s.shape, d)); z = M.X[:, 2]
        base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]; F = np.zeros(3 * M.nn); F[3 * top] = 1.0 / len(top)
        u = M.solve(np.concatenate([3 * base + d for d in range(3)]), F); r = M.indices(u); return u[3 * top].mean(), r["fi_in"].max()
    (u1, f1), (uh, fh), (u0, _) = tip(1.0), tip(0.5), tip(0.0)
    assert u1 < uh < u0                                                       # stiffness falls with the wall share
    assert fh == pytest.approx(f1 * uh / u1, rel=0.05)                       # same strain shape: wall stress scales with the strain


def test_sliced_is_the_default(monkeypatch):
    """With no "slice" in the case a run slices when it can, and says how to turn it off when it cannot."""
    from layerwise import case as C
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); c = json.load(open(os.path.join(here, "case.json")))
    c.pop("slice", None); c["build_axis"] = "z"; said = []
    monkeypatch.setenv("LAYERWISE_SLICER", "off"); r = C.run(dict(c, h=3.0), here, log=said.append)[0]
    assert "gcode" not in r and any('"slice": false' in x for x in said)


def test_compare_rechecks_geometry(tmp_path):
    import trimesh
    from layerwise import compare
    p = _l_bracket(tmp_path)
    original = compare.results(p, log=None)[0]
    assert "sustained_load_N" not in original
    mesh = tmp_path / "l_bracket.stl"
    before = mesh.stat()
    part = trimesh.load(mesh)
    part.apply_scale([1, 1.1, 1])
    part.export(mesh)
    os.utime(mesh, ns=(before.st_atime_ns, before.st_mtime_ns))
    assert compare.results(p, log=None)[0]["mass_g"] != original["mass_g"]
    mesh.unlink()
    with pytest.raises(ValueError, match="l_bracket.stl"):
        compare.results(p, log=None)


def test_compare_tracks_nested_inputs(tmp_path):
    from layerwise import compare
    case = {"parts": [{"mesh": "body.stl"}], "load_cases": [{"gcode": "print.gcode"}]}
    path = tmp_path / "case.json"
    path.write_text(json.dumps(case))
    files = [tmp_path / name for name in ("body.stl", "print.gcode")]
    for file in files:
        file.write_text("a")
    for file in files:
        previous = compare._inputs(path, case)
        file.write_text("b")
        assert compare._inputs(path, case) != previous


def test_compare_does_not_extrapolate_through_a_gap():
    from layerwise import compare
    a = _res(scaling_warning="gap", grid_shift={"sag_mm": 0.01, "first_failure_N": 0.01})
    b = _res(sag_mm=3, applied_load_N=200, strength={"median": {"first_failure_N": 400}})
    report = compare.compare([a], [b])
    assert "not judged: extrapolation across a gap" in report
    assert "not judged: use the same load" in report
    assert "A is better on sag" in compare.compare([a], [dict(b, applied_load_N=100)])

def _screw_plate(mod):
    """The screw plate example at a coarse grid, with or without its modifier."""
    import subprocess, sys
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "screw_plate")
    if not os.path.exists(os.path.join(here, "plate.stl")): subprocess.run([sys.executable, os.path.join(here, "make_stl.py")], check=True, capture_output=True)
    c = json.load(open(os.path.join(here, "case_modifier.json" if mod else "case.json"))); c["h"] = 1.0
    return c, here

def test_a_modifier_adds_walls_and_infill_on_the_estimate():
    """A modifier round the screw hole makes the plastic there solid on the estimate: heavier, stiffer, stronger."""
    from layerwise import case as C
    plain = C.run(*_screw_plate(False), log=lambda *a: None)[0]; mod = C.run(*_screw_plate(True), log=lambda *a: None)[0]
    assert mod["modifiers"][0]["cells"] > 0 and mod["modifiers"][0]["applied"] == "on the estimate"
    assert mod["mass_g"] > plain["mass_g"] and mod["sag_mm"] < plain["sag_mm"] and mod["first_failure_N"] > plain["first_failure_N"]

def test_a_bad_modifier_is_named():
    from layerwise import case as C
    c, here = _screw_plate(True)
    for bad, says in (({"cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7}}, '"print"'), ({"box": {"min": [0, 0, 0], "max": [1, 1, 1]}, "cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7}, "print": {"walls": 6}}, "one shape"),
                      ({"cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7}, "print": {"infill": 100}}, "fraction"), ({"part": "nope", "cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7}, "print": {"walls": 6}}, "no part"),
                      ({"cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7}, "print": {"wals": 6}}, "did you mean")):
        with pytest.raises(ValueError, match=says): C.run(dict(c, modifiers=[bad]), here, log=lambda *a: None, dry_run=True)

@pytest.mark.slicer
def test_a_modifier_reaches_the_slicer():
    """Sliced, the modifier goes to the slicer as a modifier volume: the G-code has more plastic round the hole."""
    from layerwise import slicer, gcode as G, modifiers as MOD
    import trimesh
    if not slicer.find() or "prusa" in os.path.basename(slicer.find()).lower(): pytest.skip("needs Bambu Studio, Orca or Snapmaker Orca")
    c, here = _screw_plate(True); m = trimesh.load(os.path.join(here, "plate.stl")); q = c["modifiers"][0]
    pr = dict(walls=3, line=0.45, top=4, bottom=4, layer=0.2, infill=0.15); ring = []
    for mods in ([], [(MOD.mesh(q, m.bounds), q["print"])]):
        g = G.read(slicer.gcode(m, "z", pr, 1.27, "PETG", modifiers=mods), 0.5); lo = np.array(g["lo"]); n = g["wall"].shape
        xy = lo[:2] + (np.indices(n[:2]).reshape(2, -1).T + 0.5) * 0.5; r = np.linalg.norm(xy - xy.mean(0), axis=1).reshape(n[:2])   # the plate is square, so its middle is the hole
        ring.append(float((g["wall"] + g["skin"])[(r > 2.6) & (r < 6.4)].sum()))
    assert ring[1] > 1.5 * ring[0]

def test_infill_is_read_cell_by_cell():
    """Issues 136 and 138: each cell takes the density round it, a zone keeps its own up to its edge, a solid zone the slicer calls sparse
    infill is found, and a strand crossing that fills one cell is not."""
    from layerwise import gcode as G
    part = np.ones((60, 24, 24), bool); own = np.zeros(part.shape); own[:, ::5] = 0.75; own[::10, ::5] = 1.3; w = np.zeros(part.shape); zones = np.zeros(part.shape, int)
    f, solid = G.local_fill(w, own, part, 1.0); even = own.mean()
    assert not solid.any() and abs(f[10:-10, 8:-8] - even).max() < 0.2 * even and f.mean() == pytest.approx(even, rel=0.1)
    zones[:20] = 1; own[:20] = 0.4; f, solid = G.local_fill(w, own, part, 1.0, zones)
    assert np.allclose(f[:20], 0.4) and not solid.any(); rest = f[20:]
    own[:20] = 0.97; f, solid = G.local_fill(w, own, part, 1.0, zones); assert solid[:20].all() and not solid[20:].any() and (f[:20] == 1).all() and np.allclose(f[20:], rest)   # nothing leaks across
    own[:] = 0.02; own[:, :, 20:] = 0.2; f, _ = G.local_fill(w, own, part, 1.0); assert f[30, 12, 23] > 1.5 * f[30, 12, 2]      # denser towards the skin, as adaptive cubic is
    w[:] = 0.5; own[:] = 0.05; assert np.allclose(G.local_fill(w, own, part, 1.0)[0], 0.1)                                 # over the room the walls leave

def test_local_infill_has_stiffness_steps_of_its_own():
    """Issue 136: the same density everywhere gives the answer one figure gives, sparse infill is not checked as if it were wall, infill filled
    solid is, and a part with every density and bead direction still fits the core's class limit."""
    s = np.ones((5, 7, 40), bool); w = np.zeros(s.shape); w[0] = w[-1] = 0.6
    def tip(pr, **kw):
        M = fea.Model(s, (0, 0, 0), 1.0, 2, pr=pr, sym_y=False, log=lambda *a: None, dense=w, **kw); z = M.X[:, 2]
        base = np.nonzero(z < 1e-9)[0]; top = np.nonzero(z > z.max() - 1e-9)[0]; F = np.zeros(3 * M.nn); F[3 * top] = 1.0 / len(top)
        return M, M.solve(np.concatenate([3 * base + d for d in range(3)]), F)[3 * top].mean()
    pr = lambda f: dict(fea.PRINT, infill=f, infill_E=float(fea.infill_stiffness(f)))
    for f in (0.1, 0.15, 0.3):
        M, u = tip(pr(f), fill=np.full(s.shape, f)); assert u == pytest.approx(tip(pr(f))[1], rel=1e-6)
        assert not M.isshell[M.eijk[0] == 2].any() and M.part_mass == pytest.approx(tip(pr(f))[0].part_mass)      # walls weigh as solid whatever the infill round them
    fill = np.full(s.shape, 0.15); fill[:, :, :12] = 0.4; M, zoned = tip(pr(0.15), fill=fill); near = (M.eijk[0] == 2) & (M.eijk[2] < 12); far = (M.eijk[0] == 2) & (M.eijk[2] >= 12)
    assert np.allclose(M.scale[near], fea.infill_stiffness(0.4)) and np.allclose(M.scale[far], fea.infill_stiffness(0.15)) and zoned < tip(pr(0.15))[1]
    fill[:, :, :12] = 1.0; M, _ = tip(pr(0.15), fill=fill); assert (M.scale[near] == 1).all() and M.isshell[near].all() and not M.isshell[far].any()
    rng = np.random.default_rng(1); w = rng.uniform(0, 1, s.shape); M, _ = tip(pr(0.15), fill=rng.uniform(0.02, 1, s.shape), bead=rng.integers(0, 9, s.shape))
    assert len(M.classes) <= 255

def test_a_zone_gets_a_pattern_that_keeps_its_density():
    """Issue 137: adaptive cubic is laid out for the whole part, so a zone of another density gets cubic, or zig-zag when it is solid."""
    from layerwise import modifiers as MOD
    got = lambda over, pat="adaptivecubic": MOD.bambu_settings(over, dict(sparse_infill_pattern=pat, sparse_infill_density="15%")).get("sparse_infill_pattern")
    assert got(dict(infill=0.4)) == "cubic" and got(dict(infill=1.0)) == "zig-zag" and got(dict(infill=1.0), "lightning") == "zig-zag"
    assert got(dict(infill=0.4), "gyroid") is None and got(dict(walls=5)) is None and got(dict(infill=0.15)) is None      # nothing to put right
    assert got(dict(infill=0.4, pattern="gyroid")) == "gyroid" and got(dict(pattern="honeycomb"), "cubic") == "honeycomb"  # what the case asks for wins

@pytest.mark.slicer
@pytest.mark.parametrize("pattern", ["cubic", "adaptivecubic"])
def test_zones_come_through_a_real_slice_with_their_own_infill(tmp_path, pattern):
    """Issues 136, 137 and 138 end to end: a 40% and a solid zone in a 15% bar each have their own infill in the G-code and in the model."""
    from layerwise import case as C, slicer
    import trimesh
    if not slicer.find() or "prusa" in os.path.basename(slicer.find()).lower(): pytest.skip("needs Bambu Studio, Orca or Snapmaker Orca")
    m = trimesh.creation.box([120, 30, 24]); m.apply_translation([60, 15, 12]); m.export(tmp_path / "bar.stl"); seen = {}; init = fea.Model.__init__
    zone = lambda a, b, f: dict(box=dict(min=[a, -1, -1], max=[b, 31, 25]), print=dict(infill=f))
    c = dict(mesh="bar.stl", material="PETG", build_axis="z", h=1.5, slice=dict(sparse_infill_pattern=pattern), print=dict(walls=2, top=3, bottom=3, infill=0.15), modifiers=[zone(-1, 36, 1.0), zone(36, 72, 0.4)],
             supports=[dict(name="root", type="fixed", where=dict(plane=dict(axis="x", at="min")))], loads=[dict(where=dict(plane=dict(axis="x", at="max")), force=[0, 0, -100])])
    def spy(self, *a, **k): init(self, *a, **k); seen["M"] = self
    with pytest.MonkeyPatch.context() as mp: mp.setattr(fea.Model, "__init__", spy); r = C.run(c, str(tmp_path), log=lambda *a: None)[0]
    M = seen["M"]; mid = (abs(M.ec[:, 1] - 15) < 8) & (abs(M.ec[:, 2] - 12) < 5); at = lambda a, b: float(np.median(M.fill[M.eijk][mid & (M.ec[:, 0] > a) & (M.ec[:, 0] < b)]))
    assert at(8, 30) == 1 and at(42, 66) == pytest.approx(0.4, abs=0.05) and at(80, 110) < 0.2
    assert r["local_infill"]["highest"] == 1 and r["print"]["infill"] < 0.2

def _resting(tmp_path, E, hold, force):
    """A PETG block resting on a stiff block, the pair stuck together, pressed down and pushed sideways."""
    import trimesh
    top = trimesh.creation.box([20, 10, 10]); top.apply_translation([10, 5, 15]); top.export(tmp_path / "top.stl")
    bot = trimesh.creation.box([30, 20, 10]); bot.apply_translation([10, 5, 5]); bot.export(tmp_path / "bot.stl")
    return dict(parts=[dict(name="top", mesh="top.stl"), dict(name="bot", mesh="bot.stl", material=dict(isotropic=True, E=E, nu=0.22, rho=2.5), fixture=True)], h=2.0, build_axis="z",
                contact=dict(clearance=0.0, friction="stick"), supports=[dict(name="glass", type="fixed", where=hold)],
                loads=[dict(force=force, where=dict(all=[dict(part="top"), dict(plane=dict(axis="z", at="max"))]))])

@needs_core
def test_contact_onto_held_nodes_reaches_the_reactions(tmp_path):
    """Issue 91: a fixture held on every node takes the load through contact straight onto held nodes. The supports still carry all of it."""
    from layerwise import case as C
    res = C.run(_resting(tmp_path, 70000.0, dict(part="bot"), [30, 0, -100]), str(tmp_path), log=lambda *a: None)[0]
    assert res["reactions_N"]["glass"] == pytest.approx([-30, 0, 100], abs=0.2) and res["reactions_N"]["balance_check"] == pytest.approx([0, 0, 0], abs=0.05)
    assert res["contact"]["force_N"] == pytest.approx(100, abs=0.5)

@needs_core
def test_sideways_tie_does_not_grow_with_a_stiff_fixture(tmp_path):
    """Issue 92: a sliding pair is tied sideways by a small share of the softest part's stiffness, so a steel fixture and one ten times
    stiffer give the same answer, and a wall the part also bears on does not lose load to the tie."""
    from layerwise import case as C
    def run(E):
        c = _resting(tmp_path, E, dict(all=[dict(part="bot"), dict(plane=dict(axis="z", at="min"))]), [0, 0, -100]); c["contact"] = dict(clearance=0.0)
        c["supports"].append(dict(name="stop", type="push_only", where=dict(all=[dict(part="top"), dict(plane=dict(axis="x", at=0))]), pushes="+x")); c["loads"][0]["force"] = [-20, 0, -100]
        return C.run(c, str(tmp_path), log=lambda *a: None)[0]
    a, b = run(2e5), run(2e6)
    assert a["reactions_N"]["balance_check"] == pytest.approx([0, 0, 0], abs=0.05) and a["reactions_N"]["stop"][0] == pytest.approx(20, abs=0.5)
    assert b["sag_mm"] == pytest.approx(a["sag_mm"], rel=0.02) and b["reactions_N"]["stop"][0] == pytest.approx(a["reactions_N"]["stop"][0], abs=0.2)

def test_compare_writes_the_two_runs_side_by_side(tmp_path, capsys):
    """Issue 97: compare also writes one page per shared orientation holding both runs' 3D views, and says so when a view is missing."""
    from layerwise import cli
    for n, f in (("a", -10), ("b", -12)):
        d = tmp_path / n; d.mkdir(); json.dump(_box_case(d, loads=[dict(force=[0, 0, f], where=dict(plane=dict(axis="x", at="max")))]), open(d / "case.json", "w"))
        assert cli.main(["run", str(d / "case.json"), "--out", str(d / "out"), "--quiet", "--no-summary", "--no-slice"]) == 0
    capsys.readouterr(); assert cli.main(["compare", str(tmp_path / "a" / "out" / "results.json"), str(tmp_path / "b" / "out" / "results.json"), "--out", str(tmp_path / "side")]) == 0
    page = (tmp_path / "side" / "compare_build_z.html").read_text(); out = capsys.readouterr().out
    assert "compare_build_z.html" in out and page.count("10 N applied") == 1 and page.count("12 N applied") == 1 and "first failure, N" in page and "/*DATA*/null" not in page
    (tmp_path / "a" / "out" / "view_build_z.html").unlink()
    assert cli.main(["compare", str(tmp_path / "a" / "out" / "results.json"), str(tmp_path / "b" / "out" / "results.json"), "--out", str(tmp_path / "side2")]) == 0
    assert "No side-by-side view, build z" in capsys.readouterr().out and not (tmp_path / "side2").exists()

def test_pictures_are_drawn_with_the_load_pointing_down():
    """Issue 113: a part whose load points along a plus axis was drawn upside down. The flat view is turned half a turn
    (both axes reversed, so it is still the view from the side named) and its title says so."""
    from layerwise import plot
    up = [dict(kind="force", force_N=[0, 100, 0])]; down = [dict(kind="force", force_N=[0, -100, 0])]
    assert plot._turned(up, 2) and not plot._turned(down, 2) and not plot._turned(up, 0) and not plot._turned(up, 1) and not plot._turned([], 2)
    assert plot._turned([dict(kind="force", force_N=[0, 5, 0]), dict(kind="force", force_N=[0, 0, 100])], 0)       # the largest load decides
    fig, ax = plot.plt.subplots(); plot._fit(ax, [0, 10, 0, 5], True); assert ax.get_xlim() == (10, 0) and ax.get_ylim() == (5, 0)
    plot._fit(ax, [0, 12, 0, 6]); assert ax.get_xlim() == (12, 0); plot.plt.close(fig)                               # a later fit keeps the turn

def test_service_temperature_warns_near_the_heat_limit(tmp_path):
    """Issue 116: a service temperature is held against the family's heat limit, or the datasheet's when none was measured. Nothing else in the result moves."""
    from layerwise import case as C, cli
    petg, pla = materials.material("PETG"), materials._datasheet("PLA", "median", None); W = materials.heat_warning
    assert petg["heat_limit_C"] == 66.0 and W(petg, 56 - 0.1) is None and "within 10 C" in W(petg, 56) and "at or above" in W(petg, 66)
    assert pla["heat_limit_C"] is None and materials.heat_limit(pla)[0] == 54.0 and "datasheet" in W(pla, 60) and W(pla, 20) is None
    assert "not checked" in W(dict(nu=0.38), 20) and "not checked" in W(materials._datasheet("PC", "median", None), 20)
    run = lambda **k: C.run(_box_case(tmp_path, **k), str(tmp_path), log=lambda *a: None)[0]; a, b, c = run(), run(service_temp_C=20), run(service_temp_C=60)
    assert "service_temp_C" not in a and b["service_temp_C"] == 20 and "heat_warning" not in b and "PETG" in c["heat_warning"] and c["first_failure_N"] == a["first_failure_N"] and c["sag_mm"] == a["sag_mm"]
    assert c["heat_warning"] in cli.tail(c) and "WARNING" not in cli.tail(b)
    with pytest.raises(ValueError, match="service_temp_C"): run(service_temp_C="hot")

def test_service_temperature_of_any_load_case_reaches_the_summary(tmp_path, capsys):
    """Issue 116: the hot load case need not be the one that governs."""
    from layerwise import cli
    where = dict(plane=dict(axis="x", at="max")); c = _box_case(tmp_path); c.pop("loads")
    c["load_cases"] = [dict(name="hot", service_temp_C=70, loads=[dict(force=[0, 0, -5], where=where)]), dict(name="heavy", service_temp_C=20, loads=[dict(force=[0, 0, -50], where=where)])]
    json.dump(c, open(tmp_path / "case.json", "w")); assert cli.main(["run", str(tmp_path / "case.json"), "--quiet", "--no-slice"]) == 0
    r = json.load(open(tmp_path / "results" / "results.json"))[0]; out = capsys.readouterr().out
    assert r["governing_load_case"] == "heavy" and "at or above the heat limit" in r["heat_warning"] and r["heat_warning"] in out

@needs_core
def test_solid_bending_bar_against_the_beam_formula(tmp_path):
    """Issue 116: MyTechFun's 80 x 10 x 4 mm bar on a 64 mm span (validation/mytechfun_check.py). The sag gives the card's modulus back, less
    the little that shear takes, and first failure is the load that puts Xt at the outer fibre, read high because stress is taken at cell centres."""
    import importlib.util
    s = importlib.util.spec_from_file_location("mytechfun_check", os.path.join(os.path.dirname(__file__), "..", "validation", "mytechfun_check.py")); v = importlib.util.module_from_spec(s); s.loader.exec_module(v)
    r = v.bar(0.5, 64, 100.0, str(tmp_path)); m = materials.material("PETG"); hand = 2 * m["Xt"] * 10 * 16 / (3 * 64)
    assert 100.0 * 64 ** 3 / (4 * 10 * 64 * r["sag_mm"]) == pytest.approx(m["Ep"], rel=0.02) and r["governs"] == "in-layer" and hand < r["first_failure_N"] < 1.25 * hand

def _slab(lo, hi):
    import trimesh
    m = trimesh.creation.box(np.subtract(hi, lo)); m.apply_translation((np.array(lo) + hi) / 2.0); return m

def test_thinnest_section_is_the_one_that_carries_load():
    """Issue 121: a throat, a plate and a round bar give their real thickness; slanted edges, a pointed tip, small raised
    detail and the inside of overlapping bodies do not."""
    import trimesh
    from layerwise.sections import thinnest
    s = thinnest(_slab((5, 0, 0), (65, 20, 7))); assert s["mm"] == 7.0 and s["across"] == "z" and s["at_mm"][2] == 3.5 and "detail" not in s
    bone = trimesh.boolean.union([_slab((0, 0, 0), (30, 30, 20)), _slab((25, 5, 8), (55, 25, 11)), _slab((50, 0, 0), (80, 30, 20))]); s = thinnest(bone)        # a 3 mm throat between two blocks
    assert s["mm"] == 3.0 and s["across"] == "z" and 30 < s["at_mm"][0] < 50 and s["at_mm"][2] == 9.5
    s = thinnest(trimesh.creation.cylinder(4, 60, sections=64)); assert s["mm"] == pytest.approx(8, abs=0.05)
    wedge = trimesh.convex.convex_hull(np.array([[x, y, z] for y in (0, 20) for x, z in ((0, 0), (50, 0), (50, 8), (12, 8))], float)); assert thinnest(wedge)["mm"] == 8.0      # comes to a sharp edge at x = 0
    text = trimesh.boolean.union([_slab((0, 0, 0), (60, 40, 8))] + [_slab((10 + 6 * i, 15, 7), (10.8 + 6 * i, 21, 8.8)) for i in range(5)]); assert thinnest(text)["mm"] == 8.0          # raised strokes 0.8 mm wide
    lap = trimesh.util.concatenate([_slab((0, 0, 0), (40, 20, 10)), _slab((0, 0, 9), (40, 20, 20))]); assert thinnest(lap)["mm"] == 20.0                                               # not the 1 mm the two bodies share
    tab = trimesh.boolean.union([_slab((0, 0, 0), (100, 100, 8)), _slab((99, 45, 3), (125, 55, 5))]); s = thinnest(tab); assert s["mm"] == 8.0 and s["detail"]["mm"] == 2.0 and s["detail"]["at_mm"][0] > 100      # under 5% of the surface: given as a detail

def test_inspect_suggests_h_from_the_thinnest_section(tmp_path):
    """Issue 121: six cells across the section where that is affordable; where it is not, both figures and a plain warning."""
    from layerwise.inspect import inspect
    ex = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")
    r = inspect(os.path.join(ex, "l_bracket", "l_bracket.stl")); assert r["thinnest_section"]["mm"] == 6.0 and r["suggested_h"] == 1.0 and r["suggested_h_gives"]["cells_across_thinnest"] == 6.0 and "h_warning" not in r
    assert r["suggested_h_gives"]["elements"] == pytest.approx(20100, rel=0.02) and r["h_for_six_cells"]["h"] == 1.0
    r = inspect(os.path.join(ex, "handle", "handle.stl")); assert r["thinnest_section"]["mm"] == pytest.approx(2.92, abs=0.02) and r["suggested_h_gives"]["cells_across_thinnest"] == 3.0 and r["suggested_h_gives"]["elements"] <= 100000
    assert r["h_for_six_cells"]["elements"] > 400000 and "gets 3.0 cells" in r["h_warning"] and "0.487" in r["h_warning"]
    _slab((0, 0, 0), (200, 200, 1)).export(tmp_path / "sheet.stl"); r = inspect(str(tmp_path / "sheet.stl")); assert 0.7 < r["suggested_h"] < 0.8 and r["suggested_h_gives"]["elements"] <= 100000 and "h_warning" in r      # under two cells: as fine as is affordable

def test_a_run_warns_when_the_thinnest_section_is_three_cells(tmp_path):
    """Issue 121: three cells or fewer, and the result says how many."""
    from layerwise import case as C
    def said(h):
        out = []; C.run(_box_case(tmp_path, h=h), str(tmp_path), log=lambda x: out.append(x), dry_run=True); return [x for x in out if "thinnest section" in x]
    t = C.run(_box_case(tmp_path), str(tmp_path), log=lambda *a: None)[0]["thinnest_section"]; assert set(t) == {"part", "mm", "at_mm", "cells"} and t["part"] == "part"
    assert not said(t["mm"] / 4) and "3.0 cells across" in said(t["mm"] / 3)[0]

def test_large_deflection_is_measured_and_said(tmp_path):
    """Issue 122: a run scales to the failure load as if the part never moved. It now measures how far the part turns, says so
    past the limit, and tells a sag that is already in doubt from one that is fine at the working load."""
    from layerwise import case as C
    run = lambda f, **kw: C.run(_box_case(tmp_path, (80, 10, 10), loads=[dict(force=[0, 0, -f], where=dict(plane=dict(axis="x", at="max")))], **kw), str(tmp_path), log=lambda *a: None)[0]
    a = run(1.0); per = a["rotation_deg_at_failure"] / a["first_failure_N"]
    b = run(1.05 * C.TURN / per); assert b["rotation_deg"] == pytest.approx(1.05 * C.TURN, rel=0.02) and "at the applied load" in b["large_deflection"] and "sag" in b["large_deflection"].split(", so ")[1]
    assert b["rotation_deg_at_failure"] == pytest.approx(b["rotation_deg"] * b["first_failure_N"] / b["applied_load_N"], rel=0.01)
    assert np.degrees(1.5 * b["sag_mm"] / 80) == pytest.approx(b["rotation_deg"], rel=0.15)                          # an end-loaded cantilever's end turns 1.5 sag / length
    assert C.large(3, 19.9) is None and C.large(13.4, 30.1).endswith("so the failure load is rough.") and C.large(21, 39).endswith("so sag and failure load are rough.") and C.large(24, 15).endswith("so the sag is rough.")

def test_rotation_sees_a_small_arm_and_not_a_fixture():
    """The furthest-turning place counts even when it is a sliver of the part, and a fixture's own swing does not."""
    from layerwise import case as C
    s = np.zeros((40, 40, 20), int); s[:, :, :14] = 1; s[:4, :4, 14:] = 2; M = fea.Model(s, (0, 0, 0), 1.0, 2, parts=[dict(build=2, mat=materials.material("PETG"), pr=fea.PRINT)] * 2, sym_y=False, log=lambda *a: None)
    u = np.zeros((M.nn, 3)); m = M.node_body == 1; u[m] = np.cross([0, np.radians(12.0), 0], M.X[m]); assert (M.ebody == 1).mean() < 0.01
    assert C.turned(M, u.ravel()) == pytest.approx(12.0, rel=1e-6) and C.turned(M, u.ravel(), skip=[1]) == 0
    M = fea.Model(s > 0, (0, 0, 0), 1.0, 2, sym_y=False, log=lambda *a: None); u = np.zeros((M.nn, 3)); m = M.X[:, 2] > 14; u[m] = np.cross([0, np.radians(12.0), 0], M.X[m] - [0, 0, 14])
    assert C.turned(M, u.ravel()) > 10                                                                               # the same arm as part of one body

def test_the_large_deflection_limit_against_the_exact_curve():
    """At the limit the linear answer is within 15% of the elastica, straight arm or bracket, and the elastica is right."""
    import importlib.util
    from layerwise import case as C
    sp = importlib.util.spec_from_file_location("ld", os.path.join(os.path.dirname(__file__), "..", "validation", "large_deflection_check.py")); ld = importlib.util.module_from_spec(sp); sp.loader.exec_module(ld)
    assert ld.elastica(1.0, 0)[:2] == pytest.approx(ld.closed_form(1.0), rel=1e-5)
    for leg in (0, 1, 1.5): assert all(abs(v - 1) < 0.15 for v in ld.off(C.TURN, leg))
    assert ld.off(30, 1.5)[1] < 0.9 and ld.off(30, 0)[1] > 1.05

def test_compare_notes_large_deflection_and_still_judges():
    from layerwise import compare
    a = _res(large_deflection="bends 21 degrees at the applied load.", grid_shift={"sag_mm": 0.01, "first_failure_N": 0.01}); b = _res(sag_mm=0.5 * a["sag_mm"])
    text = compare.compare([a], [b]); assert "note: A bends 21 degrees" in text and "note: B" not in text and "B is better on sag" in text and "extrapolation" not in text

def test_load_cases_give_one_large_deflection_line(tmp_path, capsys):
    """Several load cases, one line per orientation: the case that bends most, the others by name."""
    from layerwise import cli
    case = _box_case(tmp_path, (80, 10, 10)); where = dict(plane=dict(axis="x", at="max")); case.pop("loads")
    case["load_cases"] = [dict(name=n, loads=[dict(force=f, where=where)]) for n, f in (("pull", [1, 0, 0]), ("down", [0, 0, -240]), ("up", [0, 0, 200]))]
    json.dump(case, open(tmp_path / "case.json", "w")); assert cli.main(["run", str(tmp_path / "case.json"), "--out", str(tmp_path / "o"), "--quiet", "--no-slice"]) == 0
    r = json.load(open(tmp_path / "o" / "results.json"))[0]; out = capsys.readouterr().out
    assert out.count("WARNING: load case down bends") == 1 and "Also: up." in out and "pull" not in r["large_deflection"] and r["load_cases"]["pull"]["rotation_deg"] < 1

# ---- issue 123: compare says what differs in the setup before the table

def _arm(shift=0.0, h=1.0, turn=np.eye(3), at=(0, 0, 0), **over):
    """The L-bracket example's setup as a run records it (dry run, so the patches are real), turned and moved as a whole."""
    from layerwise import case as C, compare as X
    here = os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket"); c = json.load(open(os.path.join(here, "case.json"))); c.update(h=h, build_axis="y", **over)
    r = C.run(c, here, log=lambda *a: None, dry_run=True, shift=shift)[0]; gs = []
    for g in r["groups"]:
        q = X._seat(g, np.array(turn, float), np.array(at, float)); gs.append(dict(g, box_mm=q["box"].tolist(), centre_mm=q["at"].tolist(), on_faces=sorted(q["faces"]), **({"force_N": q["vec"].tolist()} if "force_N" in g else {}), **({"pushes": q["pushes"]} if "pushes" in g else {})))
    box = np.sort(np.array([[0, 0, 0], [60, 30, 60]], float) @ np.asarray(turn).T, 0) + at
    return _res(grid_mm=h, groups=gs, mesh=dict(volume_cm3=10.0, bounds=box.tolist()), print=dict(walls=4, line=0.45, top=5, bottom=4, layer=0.2, infill=0.15, infill_E=0.11), material="PETG")

def _load(at=18, force=(0, 0, -100), z="max"): return [dict(force=list(force), where=dict(all=[dict(plane=dict(axis="z", at=z)), dict(cylinder=dict(axis="z", center=[at, 15, 0], radius=6.5))]))]

def test_compare_is_quiet_about_a_setup_that_only_looks_different():
    """Grid placement, grid size, the mesh's own origin or a quarter turn, and swapped names are not a changed setup."""
    from layerwise import compare as X
    a = _arm(); assert X.setup(a, a) == [] and all(X.setup(a, _arm(s)) == [] for s in (0.25, 0.5, 0.75)) and X.setup(a, _arm(h=1.25)) == []
    moved = X.setup(a, _arm(0.5, at=(100, -40, 7))); assert len(moved) == 1 and "B's mesh sits +100 mm in x, -40 mm in y, +7.0 mm in z" in moved[0]
    about_y = [[0, 0, 1], [0, 1, 0], [-1, 0, 0]]; turned = X.setup(a, _arm(0.5, turn=about_y)); assert len(turned) == 1 and "turned 90 degrees about y" in turned[0]     # about the build axis: still the same print
    both = X.setup(a, _arm(turn=about_y, at=(0, 0, 50))); assert "WARNING" in both[1] and "all of this fits if B's mesh was turned 90 degrees about y" in both[-1]   # as deep as it is tall, turned and moved: its bounds cannot tell
    over = X.setup(a, _arm(turn=[[1, 0, 0], [0, 0, -1], [0, 1, 0]])); assert "WARNING" in over[1] and "A's build y is B's build z" in over[2]                         # about another axis: build y is now another way up
    b = json.loads(json.dumps(a)); b["groups"][0]["name"], b["groups"][1]["name"] = "x", "wall screw"; assert X.setup(a, b) == []                                    # issue 115 swapped two names
    b = json.loads(json.dumps(a)); b["groups"][0]["box_mm"][0][0] -= 4; b["groups"][0]["centre_mm"][0] -= 2; assert X.setup(a, b) == []                              # a wall 4 mm thicker: the screw's patch grew with it

def test_compare_lists_what_changed_without_warning():
    from layerwise import compare as X
    a = _arm(); part = dict(mass_g=1.0, material="PETG", build_axis="z")
    b = dict(a, print=dict(a["print"], walls=6, infill=0.3, infill_E=0.29), material="PLA", mass_source="gcode", modifiers=[dict(name="ring", print=dict(walls=6))]); t = X.setup(a, b)
    assert len(t) == 1 and all(w in t[0] for w in ("walls 4 to 6", "infill 0.15 to 0.3", "material PETG to PLA", "modifier added: ring", "B is sliced")) and "infill_E" not in t[0]
    assert X.setup(dict(a, parts=dict(arm=part)), dict(a, parts=dict(arm=part, strut=part))) == ["What changed from A to B: part added: strut."] and "A is one part" in X.setup(a, dict(a, parts=dict(arm=part)))[0]
    heavy = _arm(loads=_load(force=(0, 0, -200))); assert X.setup(a, heavy) == ["What changed from A to B: load 1: 100 to 200 N (sag below is scaled to A's load)."]
    assert "WARNING" in X.setup(dict(a, scaling_warning="gap"), heavy)[0] and "solve both at one load" in X.setup(dict(a, scaling_warning="gap"), heavy)[1]          # nothing can be scaled through a gap
    sliced = lambda f: dict(a, gcode={}, print=dict(a["print"], infill=f)); assert X.setup(sliced(0.15), sliced(0.17)) == [] and "infill" in X.setup(sliced(0.15), sliced(0.3))[0]   # the fill read back from G-code follows the shape

def test_compare_warns_when_the_runs_answer_two_questions():
    from layerwise import compare as X
    a = _arm(); said = lambda **k: "\n".join(X.setup(a, _arm(**k))).partition("WARNING: A and B are not held and loaded the same way")[2]
    assert "lever about the supports is 50 mm against 40 mm" in said(loads=_load(8)) and said(loads=_load(8), at=(100, 0, 0)) and "acts another way" in said(loads=_load(force=(0, 0, 100)))
    assert "on another face (z max in A, no outer face in B)" in said(loads=_load(z=54)) and "load 2" in said(loads=_load() + _load(40))
    c = json.load(open(os.path.join(os.path.dirname(__file__), "..", "examples", "l_bracket", "case.json"))); screw, wall = c["supports"]
    assert "support 'wall' (push_only) is only in A" in said(supports=[screw]) and "holds xyz in A and xz in B" in said(supports=[dict(screw, dofs="xz"), wall, dict(screw, name="side", dofs="y")])
    assert "support 'wall' is push_only in A and fixed in B" in said(supports=[screw, dict(name="wall", type="fixed", where=wall["where"])])
    wide = json.loads(json.dumps(screw)); wide["where"]["all"][0]["cylinder"]["radius"] = 14; assert "covers" in said(supports=[wide, wall])
    two = lambda g: dict(a, governing_load_case=g, load_cases=dict(down=dict(applied_load_N=100.0), tug=dict(applied_load_N=50.0))); assert X.setup(two("down"), two("down")) == [] and "'down' governs A and 'tug' governs B" in X.setup(two("down"), two("tug"))[1]

def test_compare_setup_skips_what_an_older_file_lacks():
    from layerwise import compare as X
    a = dict(_arm(), parts=dict(arm=dict(material="PETG")), modifiers=[dict(name="ring", print=dict(walls=6))])
    for k in ("groups", "mesh", "print", "material", "mass_source", "parts", "modifiers"): b = {q: v for q, v in a.items() if q != k}; X.setup(a, b); X.setup(b, a)
    assert X.setup(a, {k: v for k, v in a.items() if k != "groups"})[0].startswith("note: supports and loads not checked")
    for i in range(3):
        for k in a["groups"][i]: b = json.loads(json.dumps(a)); del b["groups"][i][k]; assert not any(l.startswith("WARNING") for l in X.setup(a, b) + X.setup(b, a)), k

def test_compare_page_carries_the_setup_warning(tmp_path, capsys):
    """The page takes each build's block out of the printed text, setup lines and all."""
    from layerwise import cli
    for n, f in (("a", [0, 0, -10]), ("b", [0, 10, 0])):
        d = tmp_path / n; d.mkdir(); json.dump(_box_case(d, build_axis="all", loads=[dict(force=f, where=dict(plane=dict(axis="x", at="max")))]), open(d / "case.json", "w"))
        assert cli.main(["run", str(d / "case.json"), "--out", str(d / "out"), "--quiet", "--no-summary", "--no-slice"]) == 0
    capsys.readouterr(); assert cli.main(["compare", str(tmp_path / "a" / "out" / "results.json"), str(tmp_path / "b" / "out" / "results.json"), "--out", str(tmp_path / "side")]) == 0
    out = capsys.readouterr().out; assert out.count("acts another way") == 3 and out.index("acts another way") < out.index("build x")
    for ax in "xyz": page = (tmp_path / "side" / f"compare_build_{ax}.html").read_text(); assert "acts another way" in page and f"build {ax}  " in page and "first failure, N" in page

def _sheared(mat, a, b, g=0.01):
    """A solid cube, z up, its outside moved so that the stress is one in-layer component: shear for a != b, a plain pull or squeeze along a for a == b."""
    M = fea.Model(np.ones((6, 6, 6), int), (0, 0, 0), 1.0, 2, mat=mat, sym_y=False, solid_print=True, log=lambda *a: None); X = M.X
    out = np.any((X < 1e-9) | (X > 6 - 1e-9), 1); ub = np.zeros(3 * M.nn); ub[a::3] = np.where(out, g * X[:, b], 0); n = np.nonzero(out)[0]
    u = M.solve(np.concatenate([3 * n + d for d in range(3)]), np.zeros(3 * M.nn), ubar=ub, tol=1e-10); return M, M.indices(u)

def test_shear_within_a_layer_fails_at_the_shear_strength(tmp_path):
    """Issue 125: in pure in-layer shear the largest tension equals the shear, so the check passed it up to the tensile strength, 1.7 times too far."""
    for mat, Sp in (("PETG", 48 / 3 ** 0.5), (dict(base="PETG", Xt=60), 60 / 3 ** 0.5), (dict(base="PETG", Sp=20), 20), (dict(OWN, rho=1.25), OWN["Xt"] / 3 ** 0.5)):
        for g in (0.01, -0.01): M, r = _sheared(mat, 0, 1, g); assert np.abs(r["sig"][:, 3]) / r["fi_in"] == pytest.approx(Sp, rel=1e-6)          # either way round
    M, r = _sheared("PETG", 0, 0); assert r["s2"].min() > 0 and r["fi_in"] == pytest.approx(r["s1"] / M.mat["Xt"], rel=1e-9)              # a plain pull is still held against Xt alone
    M, r = _sheared("PETG", 0, 0, -0.01); assert r["fi_in"].max() == 0                                                               # squeezing is not checked, as between layers

def test_no_density_leaves_the_mass_out(tmp_path, capsys):
    """Issue #135: a material without a density printed "nan g" and wrote NaN, which is not JSON."""
    from layerwise import cli
    strict = lambda p: json.loads(p.read_text(), parse_constant=lambda c: pytest.fail(f"{c} in {p.name}"))
    own = dict(Ep=1790, Ez=1580, nu=0.38, Gz_factor=0.85, Xt=48, Zt=23, S=22, rho=None); got = {}
    for name, mat in (("none", own), ("given", dict(own, rho=1.24))):
        f = tmp_path / f"{name}.json"; f.write_text(json.dumps(_box_case(tmp_path, material=mat))); out = tmp_path / name
        assert cli.main(["run", str(f), "--no-slice", "--out", str(out)]) == 0; got[name] = (strict(out / "results.json")[0], capsys.readouterr().out); [strict(q) for q in out.glob("*.json")]
    (a, said), (b, _) = got["none"], got["given"]
    assert a["mass_g"] is None and a["strength_to_weight_N_per_g"] is None and "rho" in a["mass_note"] and "mass not known" in said and "nan" not in said and "N/g" not in said
    assert b["mass_g"] > 0 and "mass_note" not in b and a["strength"] == b["strength"] and a["sag_mm"] == b["sag_mm"]
    assert cli.main(["compare", str(tmp_path / "none" / "results.json"), str(tmp_path / "given" / "results.json")]) == 0
    said = capsys.readouterr().out; assert "mass not compared, since A has no density" in said and "nan" not in said

def test_every_filament_family_on_file_has_a_sourced_density():
    for fam, (rho, src) in materials.RHO.items(): assert 0.9e-3 < rho < 1.7e-3 and "." in src and fam not in materials.DEFAULT_TDS

def test_importing_a_workbook(tmp_path, monkeypatch):
    """A made-up workbook laid out as MyTechFun's is. The summary carries the workbook's own date (issue #135)."""
    pd = pytest.importorskip("pandas"); pytest.importorskip("openpyxl"); from layerwise import mytechfun_import as imp
    need = ["Brand", "Filament type", "Base", "Fibers", *imp.COLS, *(f'{w} {t}"' for w in ("1,25kg", "5kg", "10kg") for t in (1, 60)), "Creep Day0", "Creep Day5"]; need = list(dict.fromkeys(need))
    row = lambda i: [f"Maker {i}", "PPA-CF", "PPA", "cf", *[0.5 if c == "Layer/Tensile %" else 10.0 + i for c in need[4:]]]
    top = [None, "All results, last update: 2031-05-06"] + [None] * (len(need) - 2); book = tmp_path / "book.xlsx"
    pd.DataFrame([top, need, *[row(i) for i in range(4)]]).to_excel(book, sheet_name="Filaments", header=False, index=False)
    monkeypatch.setattr(imp, "OUT", str(tmp_path / "home")); imp.main(str(book))
    assert "updated 2031-05-06" in (tmp_path / "home" / "mytechfun_families.md").read_text()
    monkeypatch.setattr(materials, "AGG", str(tmp_path / "home" / "mytechfun_families.csv")); monkeypatch.setattr(materials, "_rows", None)
    m = materials.material("PPA-CF"); assert m["rho"] == 1.25e-3 and "Bambu PPA-CF" in m["provenance"]["rho"]
