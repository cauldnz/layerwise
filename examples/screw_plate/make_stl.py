"""A pull plate screwed to a wall through one M4 hole, and the screw. The plate is 40 x 40 x 4 mm with two posts that
take the pull; the screw is a plain pan head, 8 mm across, on a 4 mm shank fixed in the wall. Writes plate.stl and
screw.stl in their assembled positions: the wall is the plane z = 0, the plate sits on it, the head sits on the plate."""
import os, numpy as np, trimesh
here = os.path.dirname(os.path.abspath(__file__))

def cyl(r, z0, z1, x=0.0, y=0.0, n=64):
    c = trimesh.creation.cylinder(r, z1 - z0, sections=n); c.apply_translation([x, y, (z0 + z1) / 2]); return c

def rounded_plate(w, d, t, r):
    """A w x d plate, t thick, corners rounded to r, sitting on z = 0."""
    from shapely.geometry import box
    outline = box(-w / 2 + r, -d / 2 + r, w / 2 - r, d / 2 - r).buffer(r, 32)
    return trimesh.creation.extrude_polygon(outline, t)

plate = trimesh.boolean.union([rounded_plate(40, 40, 4, 5), cyl(5, 3.99, 14, x=-13), cyl(5, 3.99, 14, x=13)])
plate = trimesh.boolean.difference([plate, cyl(2.25, -1, 5)])                # 4.5 mm clearance hole for M4
screw = trimesh.boolean.union([cyl(4, 4, 6.8), cyl(2, -8, 4.01)])          # pan head 8 mm across, 2.8 mm tall; shank into the wall
for m, name in ((plate, "plate.stl"), (screw, "screw.stl")):
    m.fix_normals(); m.export(os.path.join(here, name)); print(name, m.is_watertight, m.bounds.round(2).tolist(), round(m.volume / 1000, 2), "cm3")
