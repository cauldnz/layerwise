"""The example L-bracket with two stop blocks and a loose diagonal strut that sits between them: two parts, held
together only by bearing on each other. Writes bracket.stl and strut.stl in their assembled positions."""
import os, numpy as np, trimesh
from shapely.geometry import Polygon
here = os.path.dirname(os.path.abspath(__file__)); box = trimesh.creation.box
def b(lo, hi): m = box(np.subtract(hi, lo)); m.apply_translation(np.add(lo, hi) / 2); return m
h1 = trimesh.creation.cylinder(3.1, 20); h1.apply_transform(trimesh.transformations.rotation_matrix(np.pi / 2, [0, 1, 0])); h1.apply_translation([57, 15, 8])
h2 = trimesh.creation.cylinder(3.1, 20); h2.apply_translation([8, 15, 57])
body = trimesh.boolean.union([b([54, 0, 0], [60, 30, 60]), b([0, 0, 54], [60, 30, 60]), b([12, 10, 48], [18, 20, 54]), b([48, 10, 12], [54, 20, 18])])
trimesh.boolean.difference([body, h1, h2]).export(os.path.join(here, "bracket.stl"))
strut = trimesh.creation.extrude_polygon(Polygon([(18, 54), (26, 54), (54, 26), (54, 18), (48, 18), (18, 48)]), 10)       # drawn in x-z, 10 mm deep
strut.apply_transform([[1, 0, 0, 0], [0, 0, 1, 10], [0, 1, 0, 0], [0, 0, 0, 1]]); strut.fix_normals(); strut.export(os.path.join(here, "strut.stl"))
print(strut.bounds.tolist(), strut.is_watertight, round(strut.volume / 1000, 2))
