"""Mesh (STL, 3MF, OBJ) to a voxel grid in the mesh's own coordinates (mm)."""
import numpy as np, trimesh

def voxelise(path, h):
    """Returns (solid[i, j, k] bool, lo[3]) where voxel (i, j, k) spans lo + h * (i, j, k) .. + h."""
    mesh = trimesh.load(path, force="mesh")
    if not mesh.is_watertight: trimesh.repair.fill_holes(mesh)
    vox = mesh.voxelized(h).fill()
    return np.asarray(vox.matrix, bool), np.asarray(vox.transform[:3, 3], float) - h / 2
