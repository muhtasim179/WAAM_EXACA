"""3b. Measure the grains on 25 cross-sections of an ExaCA result.

  python3 measure_exaca.py runs/cell_1.25um.vtk results/exaca_1.25um.json

The sections are 10 um apart, between 30 % and 80 % of the track, where the pool is steady.
"""
import json
import os
import sys

import numpy as np
from scipy.ndimage import label

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from exaca_files import read_field, read_grid
from section_statistics import NAMES, section_statistics


def split_separate_pieces(grain_id, melted):
    """In a cut one grain can appear as separate pieces. A microscope sees each piece as
    its own grain, so they get different numbers here too."""
    grain = np.full(grain_id.shape, -1)
    count = 0
    for g in np.unique(grain_id[melted]):
        pieces, n = label(grain_id == g)
        grain[pieces > 0] = pieces[pieces > 0] + count - 1
        count += n
    return grain


vtk, output = sys.argv[1:3]
grain_id = read_field(vtk, "GrainID")
melted = read_field(vtk, "LayerID") >= 0
(nx, _, _), _, cell = read_grid(vtk)
cell *= 1e6     # um

sections = []
for i in range(int(0.3 * nx), int(0.8 * nx), round(10 / cell)):
    cut, pool = grain_id[::-1, :, i], melted[::-1, :, i]    # turned over: row 0 = plate surface
    sections.append(section_statistics(split_separate_pieces(cut, pool), pool, cell))

result = {}
print(f"{len(sections)} sections         {'mean':>24} {'5 %':>8} {'95 %':>8}")
for name in NAMES:
    values = [s[name] for s in sections]
    low, high = np.percentile(values, [5, 95])
    result[name] = {"mean": round(np.mean(values), 4), "low": round(low, 4), "high": round(high, 4)}
    print(f"{name:32} {np.mean(values):8.3f} {low:8.3f} {high:8.3f}")
with open(output, "w") as f:
    json.dump(result, f, indent=2)
