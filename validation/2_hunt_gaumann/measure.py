"""2. Measure the fraction of round (equiaxed) grains in every run -> results/round_grains.csv

A grain is called round when its height is less than twice its width.
Only the upper half of the column is used, where growth is steady.
"""
import csv
import glob
import json
import os
import sys

import numpy as np
from scipy.ndimage import find_objects

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from exaca_files import read_field


def round_fraction(vtk):
    grain_id = read_field(vtk, "GrainID")
    height = grain_id.shape[0]
    grain_id = grain_id[height // 2:height - 14, 2:-2, 2:-2]

    _, label = np.unique(grain_id, return_inverse=True)
    label = label.reshape(grain_id.shape) + 1           # grains numbered 1, 2, 3, ...
    volume = np.bincount(label.ravel())[1:]

    # find_objects gives the box around each grain
    boxes = np.array([[s.stop - s.start for s in box] for box in find_objects(label)])
    aspect = boxes[:, 0] / boxes[:, 1:].mean(axis=1)    # height / mean width
    return volume[aspect < 2].sum() / volume.sum()


if __name__ == "__main__":
    rows = []
    for path in glob.glob(os.path.join(HERE, "inputs", "G*.json")):
        run = json.load(open(path))
        name = run["Printing"]["OutputFile"]
        fraction = round_fraction(os.path.join(HERE, "runs", name + ".vtk"))
        print(f"{name}: {100 * fraction:.1f} % round")
        rows.append((float(run["TemperatureData"]["G"]), run["RandomSeed"], round(fraction, 6)))

    with open(os.path.join(HERE, "results", "round_grains.csv"), "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["G_K_per_m", "seed", "round_fraction"])
        writer.writerows(sorted(rows))
