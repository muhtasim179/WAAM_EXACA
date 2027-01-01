"""Grains of the plate before welding, as a file that ExaCA can read.

  python3 make_plate.py runs/plate_seed0.vtk --window 2.25 4.25 -3.7 4.2 -1.7 3.1 --cell 10 --grain 80 --seed 0

Grain centres are placed at random. Every cell belongs to the nearest centre (Voronoi).
ExaCA can make plate grains itself, but by default it also fills the space above the plate
with powder grains. A weld has no powder.
Above the plate (z > 0) the grain number is 0, which means gas: no grain can start there.
"""
import argparse

import numpy as np
from scipy.spatial import cKDTree

p = argparse.ArgumentParser()
p.add_argument("output")
p.add_argument("--window", nargs=6, type=float, required=True, help="x0 x1 y0 y1 z0 z1 in mm")
p.add_argument("--cell", type=float, required=True, help="cell size in um")
p.add_argument("--grain", type=float, required=True, help="mean grain size in um")
p.add_argument("--seed", type=int, default=0)
a = p.parse_args()

window = np.array(a.window).reshape(3, 2) * 1e-3
cell = a.cell * 1e-6
start = window[:, 0] - 2 * cell                                     # two extra cells on every side
nx, ny, nz = np.ceil((window[:, 1] - window[:, 0]) / cell).astype(int) + 5

# random grain centres inside the plate
size = np.array([(nx - 1) * cell, (ny - 1) * cell, -start[2] + 2 * cell])
number = round(size.prod() / (a.grain * 1e-6) ** 3)
centres = start + size * np.random.default_rng(a.seed).random((number, 3))
nearest = cKDTree(centres)

x, y = np.meshgrid(start[0] + cell * np.arange(nx), start[1] + cell * np.arange(ny))
with open(a.output, "wb") as f:
    f.write(f"""# vtk DataFile Version 3.0
Plate grains
BINARY
DATASET STRUCTURED_POINTS
DIMENSIONS {nx} {ny} {nz}
ORIGIN {start[0]:.9e} {start[1]:.9e} {start[2]:.9e}
SPACING {cell:.9e} {cell:.9e} {cell:.9e}
POINT_DATA {nx * ny * nz}
SCALARS GrainID int 1
LOOKUP_TABLE default
""".encode())
    for k in range(nz):
        z = start[2] + k * cell
        if z > 1e-12:
            grain = np.zeros(nx * ny)
        else:
            points = np.column_stack([x.ravel(), y.ravel(), np.full(nx * ny, z)])
            grain = nearest.query(points, workers=-1)[1] + 1
        f.write(grain.astype(">i4").tobytes())

print(f"{number:,} plate grains, {nx} x {ny} x {nz} cells")
