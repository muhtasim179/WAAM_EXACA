"""The growth law (interfacial response function, IRF) that ExaCA uses for IN625.

    V = A dT^3 + B dT^2 + C dT + D        V in m/s, dT = undercooling below the liquidus in K
"""
import json

from scipy.optimize import brentq

from exaca_files import exaca_data


class GrowthLaw:
    def __init__(self, material="Inconel625.json"):
        c = json.load(open(exaca_data(material)))["coefficients"]
        self.A, self.B, self.C, self.D = c["A"], c["B"], c["C"], c["D"]

    def speed(self, dT):
        return self.A * dT**3 + self.B * dT**2 + self.C * dT + self.D

    def undercooling(self, V):
        """Undercooling at which a dendrite tip grows at speed V."""
        return brentq(lambda dT: self.speed(dT) - V, 0.0, 300.0)

    def exponent(self, dT):
        """Local n in V ~ dT^n, needed by the Hunt-Gaumann equation."""
        slope = 3 * self.A * dT**2 + 2 * self.B * dT + self.C
        return dT * slope / self.speed(dT)
