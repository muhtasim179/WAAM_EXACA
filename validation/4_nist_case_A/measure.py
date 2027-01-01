"""4a. Misorientation angles between neighbouring grains -> results/exaca_5_seeds.csv

Every pair of touching cells that belong to two different grains gives one angle.
All cross-sections between 30 % and 80 % of the track are used. Angles below 5 degrees
are left out. The histogram is divided by a uniform distribution from 0 to 62.8 degrees,
the largest angle possible in a cubic crystal, as in Yuan et al. (2024).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from exaca_files import read_field
from orientations import exaca_orientations, misorientation, orientation_of

LARGEST_ANGLE = 62.8
BINS = np.arange(0, 65.1, 2.5)


def boundary_angles(vtk, orientations):
    grain_id = read_field(vtk, "GrainID")
    melted = read_field(vtk, "LayerID") >= 0
    nx = grain_id.shape[2]
    steady = slice(int(0.3 * nx), int(0.8 * nx))
    grain_id, melted = grain_id[:, :, steady], melted[:, :, steady]

    angles = []
    for a, b in ((np.s_[:, :-1], np.s_[:, 1:]),     # neighbours side by side
                 (np.s_[:-1], np.s_[1:])):          # neighbours above each other
        boundary = melted[a] & melted[b] & (grain_id[a] != grain_id[b])
        angles.append(misorientation(orientation_of(grain_id[a][boundary], orientations),
                                     orientation_of(grain_id[b][boundary], orientations)))
    return np.concatenate(angles)


def distribution(angles):
    angles = angles[angles >= 5]
    return np.histogram(angles, bins=BINS, density=True)[0] * LARGEST_ANGLE


if __name__ == "__main__":
    orientations = exaca_orientations()
    curves = [(BINS[1:] + BINS[:-1]) / 2]
    for seed in range(5):
        curves.append(distribution(boundary_angles(os.path.join(HERE, "runs", f"seed_{seed}.vtk"),
                                                   orientations)))
        print(f"seed {seed}: peak {curves[-1].max():.2f}")
    np.savetxt(os.path.join(HERE, "results", "exaca_5_seeds.csv"), np.column_stack(curves),
               delimiter=",", fmt=["%.2f"] + ["%.4f"] * 5, comments="",
               header="angle_deg,seed_0,seed_1,seed_2,seed_3,seed_4")
