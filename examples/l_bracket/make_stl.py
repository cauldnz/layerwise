"""A plain 60 x 60 x 30 mm L-bracket, 6 mm legs, one 6 mm hole per leg, no brace: the example part. Writes l_bracket.stl."""
import trimesh, numpy as np
box = trimesh.creation.box
wall = box([6, 30, 60]); wall.apply_translation([57, 15, 30])       # wall leg: outer face at x = 60
shelf = box([60, 30, 6]); shelf.apply_translation([30, 15, 57])     # shelf leg: outer face at z = 60
h1 = trimesh.creation.cylinder(3.1, 20); h1.apply_transform(trimesh.transformations.rotation_matrix(np.pi / 2, [0, 1, 0])); h1.apply_translation([57, 15, 18])
h2 = trimesh.creation.cylinder(3.1, 20); h2.apply_translation([18, 15, 57])
m = trimesh.boolean.difference([trimesh.boolean.union([wall, shelf]), h1, h2]); m.export(__file__.replace("make_stl.py", "l_bracket.stl")); print(m.bounds, m.is_watertight)
