"""2. Compare the fraction of round grains with the Hunt-Gaumann equation."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from growth_law import GrowthLaw

V = 0.2         # front speed (m/s)
N0 = 1e15       # nucleation density (1/m3)
DT_N = 5.0      # nucleation undercooling (K)

law = GrowthLaw("Inconel625.json")
tip = law.undercooling(V)
n = law.exponent(tip)


def hunt_gaumann(G):
    """Round (equiaxed) volume fraction at gradient G (Hunt 1984, Gaumann et al. 2001)."""
    size = tip / ((n + 1) * G) * (1 - (DT_N / tip) ** (n + 1))
    return 1 - np.exp(-4 * np.pi * N0 / 3 * size**3)


data = np.genfromtxt(os.path.join(HERE, "results", "round_grains.csv"), delimiter=",", names=True)
gradients = np.unique(data["G_K_per_m"])
exaca = np.array([data["round_fraction"][data["G_K_per_m"] == G].mean() for G in gradients])

print(f"V = {V} m/s: tip undercooling {tip:.2f} K, exponent n = {n:.2f}")
print(f"{'G (K/m)':>9} {'theory':>8} {'ExaCA (mean of 3 seeds)':>25}")
for G, phi in zip(gradients, exaca):
    print(f"{G:9.1e} {100 * hunt_gaumann(G):7.1f}% {100 * phi:24.1f}%")

# gradient at which half of the volume is round
x = np.log(gradients)
half_exaca = np.exp(np.interp(-0.5, -exaca, x))
fine = np.geomspace(gradients[0], gradients[-1], 2000)
half_theory = np.exp(np.interp(-0.5, -hunt_gaumann(fine), np.log(fine)))
print(f"half round at G = {half_exaca:.2e} K/m (ExaCA), {half_theory:.2e} K/m (theory)")
