"""
debug_axes.py - figure out which axis the cord runs along
"""
import sys, numpy as np, nibabel as nib

path = sys.argv[1]
img  = nib.load(path)
data = np.asarray(img.dataobj, dtype=np.int16)
vox  = np.abs(img.header.get_zooms())

cord_mask  = (data == 77)
canal_mask = (data == 91)

print(f"Shape: {data.shape}  Voxel: {vox}")
print(f"Cord voxels: {cord_mask.sum()}  Canal voxels: {canal_mask.sum()}")
print()

# Try all 3 axes as the "through" axis and count co-located slices
for axis in range(3):
    n = data.shape[axis]
    co_located = 0
    max_ratio = 0
    for i in range(n):
        c = np.take(cord_mask,  i, axis=axis).sum()
        k = np.take(canal_mask, i, axis=axis).sum()
        if c > 0 and k > 0:
            co_located += 1
            ratio = c / (c + k)
            if ratio > max_ratio:
                max_ratio = ratio
    print(f"Axis {axis} ({n} slices, {vox[axis]:.2f}mm): "
          f"co-located={co_located}/{n}  max_ratio={max_ratio:.3f}")

print()
# Also check where cord and canal voxels live spatially
for axis in range(3):
    cord_proj  = cord_mask.any(axis=tuple(a for a in range(3) if a!=axis))
    canal_proj = canal_mask.any(axis=tuple(a for a in range(3) if a!=axis))
    cord_range  = (np.where(cord_proj)[0].min(), np.where(cord_proj)[0].max()) if cord_proj.any() else (None,None)
    canal_range = (np.where(canal_proj)[0].min(), np.where(canal_proj)[0].max()) if canal_proj.any() else (None,None)
    print(f"Axis {axis}: cord spans {cord_range}, canal spans {canal_range}")
