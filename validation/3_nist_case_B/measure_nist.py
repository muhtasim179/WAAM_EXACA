"""3a. Measure the grains on NIST's EBSD map -> results/nist.json

  python3 measure_nist.py "High resolution Map Data 3.ctf"
"""
import json
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from nist_map import HERE, find_pool, read_ctf
from orientations import misorientation
from section_statistics import section_statistics

GRAIN_BOUNDARY = 5.0    # deg


def find_grains(q, measured):
    """Neighbouring points that differ by less than 5 degrees belong to the same grain."""
    index = np.arange(measured.size).reshape(measured.shape)
    pairs = []
    for a, b in ((np.s_[:, :-1], np.s_[:, 1:]), (np.s_[:-1], np.s_[1:])):
        same = measured[a] & measured[b] & (misorientation(q[a], q[b]) < GRAIN_BOUNDARY)
        pairs.append((index[a][same], index[b][same]))
    i, j = np.concatenate(pairs, axis=1)
    links = coo_matrix((np.ones(len(i)), (i, j)), shape=(measured.size, measured.size))
    grain = connected_components(links, directed=False)[1].reshape(measured.shape)
    grain[~measured] = -1
    return grain


step, measured, q = read_ctf(sys.argv[1])
x, plate, boundary, pool = find_pool(step, measured)
grain = find_grains(q, measured)

# leave out the bead above the plate surface
bead = np.arange(len(grain))[:, None] * step < plate
grain[bead & ~pool] = -1

result = section_statistics(grain, pool, step)
for name, value in result.items():
    print(f"{name:32} {value:8.3f}")
with open(os.path.join(HERE, "results", "nist.json"), "w") as f:
    json.dump({name: round(value, 4) for name, value in result.items()}, f, indent=2)
