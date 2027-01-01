"""1.3 Is the undercooling at the dendrite tips the one the growth law asks for?

With a gradient G and a cooling rate R the front moves at V = R / G. The growth law then
gives the undercooling the tips must have. ExaCA writes the undercooling at which each
layer of cells froze; the steady part of the column (50-90 % of its height) is used.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from growth_law import GrowthLaw

law = GrowthLaw("Inconel625.json")

print(f"{'V (m/s)':>8} {'growth law dT (K)':>18} {'ExaCA dT (K)':>13} {'difference':>11}")
for run in ("V0.06", "V0.2", "V0.6"):
    temperature = json.load(open(os.path.join(HERE, "inputs", run + ".json")))["TemperatureData"]
    V = temperature["R"] / temperature["G"]
    expected = law.undercooling(V)

    table = np.genfromtxt(os.path.join(HERE, "results", run + ".csv"), delimiter=",", skip_header=1)
    z, tip_undercooling = table[:, 0], table[:, 2]
    steady = (z >= 0.5 * z.max()) & (z <= 0.9 * z.max())
    found = np.median(tip_undercooling[steady])

    print(f"{V:8.2f} {expected:18.2f} {found:13.2f} {100 * (found - expected) / expected:+10.1f}%")
