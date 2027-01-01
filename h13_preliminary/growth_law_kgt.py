"""Growth law of H13 -> H13.json

ExaCA has no growth law for H13, so it is calculated with the KGT model of a dendrite tip
(Kurz, Giovanola, Trivedi 1986) for several alloying elements (Hariharan et al. 2023).
It has not been checked against an experiment.

For a tip with speed V and radius R, every element adds its own undercooling. The radius
follows from the stability condition. A cubic V = A dT^3 + B dT^2 + C dT is fitted to the result.
"""
import json
import os

import numpy as np
from scipy.optimize import brentq, curve_fit
from scipy.special import exp1

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA = 1.0e-7      # Gibbs-Thomson coefficient (K m), Hariharan et al. 2023

# content (wt%), liquidus slope m (K/wt%), partition coefficient k, diffusivity in the liquid (m2/s)
ELEMENTS = {
    "C":  (0.40, -85.82,  0.1901, 2e-8),    # m and k from Thermo-Calc
    "Cr": (5.00, -1.718,  0.9021, 5e-9),    # m and k from Thermo-Calc
    "Mo": (1.30, -2.6126, 0.723,  5e-9),    # Hariharan et al. 2023
    "Si": (1.00, -12.563, 0.672,  5e-9),    # Hariharan et al. 2023
    "Mn": (0.35, -5.2131, 0.718,  5e-9),    # Hariharan et al. 2023
    "V":  (1.00, -2.0,    0.95,   5e-9),    # assumed; changes the result by 0.02 K
}


def ivantsov(P):
    """Supersaturation at a paraboloid tip with Peclet number P."""
    return P * np.exp(P) * exp1(P) if P < 50 else 1 - 1 / P + 2 / P**2


def tip_undercooling(V):
    """Undercooling (K) of a dendrite tip that grows at V (m/s)."""

    def liquid_at_tip(content, k, P):
        return content / (1 - (1 - k) * ivantsov(P))

    def stability(log_R):
        R = np.exp(log_R)
        total = 4 * np.pi**2 * GAMMA / R**2
        for content, m, k, diffusivity in ELEMENTS.values():
            P = V * R / (2 * diffusivity)
            xi = 1 - 2 * k / (2 * k - 1 + np.sqrt(1 + (2 * np.pi / P)**2))
            total += 2 * m * P * (1 - k) * liquid_at_tip(content, k, P) * xi / R
        return total

    R = np.exp(brentq(stability, np.log(1e-10), np.log(1e-4)))
    solute = sum(-m * (liquid_at_tip(content, k, V * R / (2 * diffusivity)) - content)
                 for content, m, k, diffusivity in ELEMENTS.values())
    return solute + 2 * GAMMA / R


speeds = np.logspace(-5, np.log10(0.5), 300)
speeds = speeds[speeds <= 0.1]                      # range needed for WAAM
undercoolings = np.array([tip_undercooling(V) for V in speeds])
(A, B, C), _ = curve_fit(lambda dT, A, B, C: A * dT**3 + B * dT**2 + C * dT,
                         undercoolings, speeds, p0=[1e-7, 1e-5, 1e-4], sigma=speeds)

print(f"undercooling at the welding speed (8.3 mm/s): {tip_undercooling(8.3e-3):.2f} K")
print(f"A = {A:.5e}, B = {B:.5e}, C = {C:.5e}")
law = {"function": "cubic",
       "coefficients": {"A": float(f"{A:.5e}"), "B": float(f"{B:.5e}"), "C": float(f"{C:.5e}"), "D": 0},
       "freezing_range": 140}
with open(os.path.join(HERE, "H13.json"), "w") as f:
    json.dump(law, f, indent=2)
    f.write("\n")
