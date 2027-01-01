"""4b. Compare the average of the five runs with experiment and random grains.

The graphs results/misorientation_*.png show these curves.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from measure import BINS, LARGEST_ANGLE
from orientations import random_misorientations


def load(*path):
    return np.loadtxt(os.path.join(HERE, *path), delimiter=",", skiprows=1).T


angle, *runs = load("results", "exaca_5_seeds.csv")
exaca = np.mean(runs, axis=0)
random = np.histogram(random_misorientations(), bins=BINS, density=True)[0] * LARGEST_ANGLE

curves = [("ExaCA, average of 5 runs", angle, exaca),
          ("Experiment, Yuan et al. 2024", *load("published", "yuan_2024_experiment.csv")),
          ("Random grains, theory", angle, random)]

print("peaks of the single runs:", ", ".join(f"{r.max():.2f}" for r in runs))
for name, x, y in curves:
    peak = y.argmax()
    print(f"{name:32} peak {y[peak]:.2f} at {x[peak]:.1f} deg")

# average distance from the measured curve, 5 to 62.5 degrees
_, x, y = curves[1]
fine = np.arange(0.05, 65, 0.1)
measured = np.interp(fine, np.r_[0, x, LARGEST_ANGLE], np.r_[0, y, 0]).reshape(-1, 25).mean(axis=1)
used = (angle > 5) & (angle < 62.5)
for name, curve in (("ExaCA", exaca), ("random grains", random)):
    print(f"RMS difference from experiment, {name}: {np.sqrt(np.mean((curve - measured)[used]**2)):.3f}")
