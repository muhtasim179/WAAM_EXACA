"""Put a coarse CFD temperature record on the ExaCA grid, for the time-step check only.

  python3 make_slab.py coarse.csv runs/slab_25um.catemp

The CFD file has one line per melting event: x, y, z, tm, tl, cr on a 0.5 mm grid.
Each 0.5 mm cube is divided into 20 x 20 x 20 cubes of 25 um that all get its values.
This makes the front move in steps, so the grains themselves are not realistic. It does
not matter here, because both runs use the same file and only the time step differs.
"""
import sys

import numpy as np

COARSE, FINE = 500e-6, 25e-6

coarse = np.loadtxt(sys.argv[1], delimiter=",", skiprows=1)
n = round(COARSE / FINE)
offset = (np.arange(n) + 0.5) * FINE - COARSE / 2
shift = np.stack(np.meshgrid(offset, offset, offset, indexing="ij"), axis=-1).reshape(-1, 3)

fine = np.repeat(coarse, len(shift), axis=0)
fine[:, :3] += np.tile(shift, (len(coarse), 1))
fine.astype("<f8").tofile(sys.argv[2])
print(f"{len(coarse)} records -> {len(fine):,} records")
