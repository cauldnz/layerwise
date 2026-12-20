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
