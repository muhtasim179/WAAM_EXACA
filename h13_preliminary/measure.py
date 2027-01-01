"""Measure bead shape and grains in the 12 runs -> results/runs.csv

Only the part between 40 % and 95 % of the length is used. At the start of the piece there is no
metal behind it, so grains can grow only from the plate. The last part is close to the cut end.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
from exaca_files import read_field, read_grid

COLUMNS = ["sideways shift (mm)", "melted depth (mm)", "melted area below plate (mm2)",
           "new grains (% of volume)", "mean grain diameter (um)"]


def measure(vtk):
    (nx, ny, nz), origin, cell = read_grid(vtk)
    part = slice(int(0.40 * nx), int(0.95 * nx))
    grain_id = read_field(vtk, "GrainID")[:, :, part]
    melted = read_field(vtk, "LayerID")[:, :, part] >= 0

    # shape: how much of the length is melted at every (z, y)
    mm = cell * 1e3
    y = origin[1] * 1e3 + (np.arange(ny) + 0.5) * mm
    z = origin[2] * 1e3 + (np.arange(nz) + 0.5) * mm
    share = melted.mean(axis=2)
    shift = (share * y).sum() / share.sum()
    depth = -(z[(share >= 0.5).any(axis=1)].min() - mm / 2)
    area_below = share[z < 0].sum() * mm**2

    # ExaCA gives new grains a negative number
    new = 100 * (grain_id[melted] < 0).mean()

    # mean diameter in five cuts across the bead
    diameters = []
    for i in np.linspace(0, melted.shape[2] - 1, 5).round().astype(int):
        _, cells = np.unique(grain_id[:, :, i][melted[:, :, i]], return_counts=True)
        diameters.append(np.sqrt(4 * cells / np.pi).mean() * cell * 1e6)

    return [round(v, 4) for v in (shift, depth, area_below, new, np.mean(diameters))]


if __name__ == "__main__":
    with open(os.path.join(HERE, "results", "runs.csv"), "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["field", "undercooling_K", "seed"] + COLUMNS)
        for field in ("B0", "Bz50"):
            for undercooling in (5, 10):
                for seed in (0, 1, 2):
                    vtk = os.path.join(HERE, "runs", f"{field}_{undercooling}K_seed{seed}.vtk")
                    writer.writerow([field, undercooling, seed] + measure(vtk))
                    print(os.path.basename(vtk))
