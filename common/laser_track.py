#!/usr/bin/env python3
"""Temperature history of one laser track on a bare IN625 plate, in the format ExaCA reads.

ExaCA needs three numbers for every cell that melts:
    tm   time when the cell heats up through the liquidus (s)
    tl   time when it cools down through the liquidus (s)
    cr   cooling rate at that moment (K/s)

The temperature comes from the Eagar-Tsai (1983) solution: a Gaussian heat source moving
at constant speed over a thick plate, heat conduction only. Seen from the laser this field
does not change with time, so it is calculated once and then shifted along the track.

The real pool also has liquid flow, which this solution leaves out. To make up for it, the
absorptivity and the beam radius are fitted until the pool has the width and depth that
NIST measured (Lane et al., 2020).

  python3 laser_track.py fit    track.json
  python3 laser_track.py write  track.json OUTPUT.catemp --cell 1.25
"""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

# IN625 at the solidus temperature, Gan et al. (2019), Table 1
CONDUCTIVITY = 30.06        # W/m/K
DENSITY = 8440.0            # kg/m3
SPECIFIC_HEAT = 719.9       # J/kg/K
LIQUIDUS = 1623.0           # K
PLATE_TEMPERATURE = 295.0   # K
DIFFUSIVITY = CONDUCTIVITY / (DENSITY * SPECIFIC_HEAT)


class LaserTrack:
    def __init__(self, power, speed, absorptivity, radius):
        self.power = power                  # W
        self.speed = speed                  # m/s
        self.absorptivity = absorptivity
        self.sigma = radius / 2             # radius is the 1/e2 radius of the beam (m)

        # The solution is an integral over past time t. With t = s^2 it is smooth at t = 0.
        t_end = 400 * DIFFUSIVITY / speed**2 + 50 * self.sigma**2 / DIFFUSIVITY
        u = np.linspace(0, 1, 1201)
        self.s = np.sqrt(t_end) * u**2
        weight = np.gradient(self.s, u, edge_order=2) * (u[1] - u[0])
        weight[[0, -1]] /= 2                # trapezoidal rule
        self.weight = weight

    def temperature(self, xi, y, z):
        """Temperature (K) at a point; xi = distance ahead of the laser."""
        xi, y, z = np.broadcast_arrays(*(np.asarray(v, float) for v in (xi, y, z)))
        rise = np.empty(xi.size)
        t = self.s**2
        for i in range(0, xi.size, 4000):           # in pieces, to save memory
            X, Y, Z = (v.ravel()[i:i + 4000, None] for v in (xi, y, z))
            spread = 4 * DIFFUSIVITY * t + 2 * self.sigma**2
            with np.errstate(divide="ignore", invalid="ignore"):
                depth_term = np.where(Z == 0, 0.0, Z**2 / (4 * DIFFUSIVITY * t))
            f = np.exp(-((X + self.speed * t)**2 + Y**2) / spread - depth_term) * 4 / spread
            rise[i:i + 4000] = f @ self.weight
        rise *= self.absorptivity * self.power / (
            np.pi * DENSITY * SPECIFIC_HEAT * np.sqrt(4 * np.pi * DIFFUSIVITY))
        return PLATE_TEMPERATURE + rise.reshape(xi.shape)

    def ends_of_pool(self):
        """Rear and front end of the melt pool on the surface centre line, with a margin."""
        xi = np.arange(-2000e-6, 300e-6, 2e-6)
        melted = xi[self.temperature(xi, 0, 0) >= LIQUIDUS]
        if melted.size == 0:
            raise SystemExit("the plate does not melt: absorptivity too low")
        return melted[0] - 22e-6, melted[-1] + 22e-6

    def pool_size(self, step=1e-6):
        """Width and depth (m) of the melt pool."""
        rear, front = self.ends_of_pool()
        xi = np.arange(rear, front, 2 * step)
        half_width = depth = 0.0
        while self.temperature(xi, half_width + step, 0).max() >= LIQUIDUS:
            half_width += step
        while self.temperature(xi, 0, -(depth + step)).max() >= LIQUIDUS:
            depth += step
        return 2 * half_width, depth

    def melting_and_freezing(self, y, z, step):
        """For one line parallel to the track: where it melts (ahead of the laser), where
        it freezes (behind it) and the temperature slope there. None if it stays solid."""
        rear, front = self.ends
        xi = np.arange(front, rear, -step)
        T = self.temperature(xi, y, z)
        hot = np.nonzero(T >= LIQUIDUS)[0]
        if hot.size == 0:
            return None
        a, b = hot[0], hot[-1]
        melts = xi[a - 1] - step * (LIQUIDUS - T[a - 1]) / (T[a] - T[a - 1])
        freezes = xi[b] - step * (T[b] - LIQUIDUS) / (T[b] - T[b + 1])
        slope = (T[b] - T[b + 1]) / step
        return melts, freezes, slope


def fit(track):
    """Find the absorptivity and beam radius that give the measured width and depth."""
    width, depth = track["pool_width_um"], track["pool_depth_um"]

    def absorptivity_for(radius):
        def error(a):
            w, _ = LaserTrack(track["power_W"], track["speed_m_s"], a, radius * 1e-6).pool_size(0.5e-6)
            return w * 1e6 - width
        return brentq(error, 0.25, 0.9, xtol=1e-4)

    def depth_error(radius):
        a = absorptivity_for(radius)
        _, d = LaserTrack(track["power_W"], track["speed_m_s"], a, radius * 1e-6).pool_size(0.5e-6)
        print(f"  beam radius {radius:5.1f} um, absorptivity {a:.3f}: depth {d * 1e6:.1f} um")
        return d * 1e6 - depth

    radius = brentq(depth_error, 50, 110, xtol=0.5)
    print(f"fitted: absorptivity {absorptivity_for(radius):.3f}, beam radius {radius:.1f} um")
    print("small differences from track.json are normal: the pool is measured in 0.5 um steps")


def write(track, output, cell_um):
    """Write one line (x, y, z, tm, tl, cr) for every cell that melts."""
    laser = LaserTrack(track["power_W"], track["speed_m_s"],
                       track["absorptivity"], track["beam_radius_um"] * 1e-6)
    laser.ends = laser.ends_of_pool()
    width, depth = laser.pool_size()
    print(f"melt pool: {width * 1e6:.0f} um wide, {depth * 1e6:.0f} um deep "
          f"(NIST: {track['pool_width_um']} x {track['pool_depth_um']} um)")

    # one cross-section; the pool is symmetric, so y and -y are equal
    cell = cell_um * 1e-6
    section = []
    for j in range(int(np.ceil(width / 2 / cell)) + 3):
        for k in range(int(np.ceil(depth / cell)) + 3):
            found = laser.melting_and_freezing(j * cell, -k * cell, cell)
            if found:
                for side in ([j] if j == 0 else [j, -j]):
                    section.append((side * cell, -k * cell, *found))
    y, z, melts, freezes, slope = np.array(section).T

    # repeat the section along the track, shifted in time
    first_x = (np.ceil(melts.max() / cell) + 1) * cell      # so that no time is negative
    x = first_x + cell * np.arange(round(track["length_um"] / cell_um))
    X = np.repeat(x, len(y))
    n = len(x)
    rows = np.column_stack([X, np.tile(y, n), np.tile(z, n),
                            (X - np.tile(melts, n)) / laser.speed,
                            (X - np.tile(freezes, n)) / laser.speed,
                            laser.speed * np.tile(slope, n)])
    rows.astype("<f8").tofile(output)
    print(f"wrote {output}: {len(rows):,} cells, "
          f"median cooling rate {np.median(rows[:, 5]):.2e} K/s")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("job", choices=["fit", "write"])
    p.add_argument("track", help="file with laser power, speed and measured pool size")
    p.add_argument("output", nargs="?")
    p.add_argument("--cell", type=float, default=1.25, help="ExaCA cell size in um")
    a = p.parse_args()
    track = json.load(open(a.track))
    if a.job == "fit":
        fit(track)
    else:
        write(track, a.output, a.cell)
