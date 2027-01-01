"""Crystal orientations: misorientation angles and map colours.

Orientations are unit quaternions (w, x, y, z).
"""
import numpy as np

from exaca_files import exaca_data


def from_euler(angles_deg):
    """Bunge Euler angles (phi1, Phi, phi2) in degrees -> quaternions."""
    phi1, Phi, phi2 = np.moveaxis(np.radians(angles_deg), -1, 0)
    c, s = np.cos(Phi / 2), np.sin(Phi / 2)
    return np.stack([c * np.cos((phi1 + phi2) / 2), s * np.cos((phi1 - phi2) / 2),
                     s * np.sin((phi1 - phi2) / 2), c * np.sin((phi1 + phi2) / 2)], axis=-1)


def exaca_orientations():
    """The list of 10,000 orientations that ExaCA gives to its grains."""
    table = np.loadtxt(exaca_data("GrainOrientationEulerAnglesBungeZXZ.csv"),
                       delimiter=",", skiprows=1)
    return from_euler(table)


def orientation_of(grain_id, table):
    """ExaCA rule: grain number -> row of the orientation list."""
    return table[(np.abs(grain_id) - 1) % len(table)]


def misorientation(a, b):
    """Smallest rotation angle (deg) between orientations a and b, for cubic crystals."""
    aw, ax, ay, az = np.moveaxis(a, -1, 0)
    bw, bx, by, bz = np.moveaxis(b, -1, 0)
    # difference rotation a^-1 b
    q = np.stack([aw * bw + ax * bx + ay * by + az * bz,
                  aw * bx - ax * bw - ay * bz + az * by,
                  aw * by + ax * bz - ay * bw - az * bx,
                  aw * bz - ax * by + ay * bx - az * bw], axis=-1)
    # the 24 cubic symmetries reduce to three candidates once |q| is sorted
    q = np.sort(np.abs(q), axis=-1)[..., ::-1]
    w = np.maximum.reduce([q[..., 0], (q[..., 0] + q[..., 1]) / np.sqrt(2), q.sum(axis=-1) / 2])
    return np.degrees(2 * np.arccos(np.clip(w, 0, 1)))


def random_misorientations(n=1_000_000, seed=0):
    """Angles between pairs of random grains (Mackenzie, 1958)."""
    rng = np.random.default_rng(seed)
    a, b = rng.normal(size=(2, n, 4))
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    b /= np.linalg.norm(b, axis=1, keepdims=True)
    return misorientation(a, b)


def ipf_colour(q, direction):
    """Inverse-pole-figure colour: which crystal direction points along `direction`.
    Red = <001>, green = <101>, blue = <111>."""
    w, x, y, z = np.moveaxis(q, -1, 0)
    rows = [[1 - 2 * (y*y + z*z), 2 * (x*y + w*z), 2 * (x*z - w*y)],
            [2 * (x*y - w*z), 1 - 2 * (x*x + z*z), 2 * (y*z + w*x)],
            [2 * (x*z + w*y), 2 * (y*z - w*x), 1 - 2 * (x*x + y*y)]]
    h = np.stack([sum(r[i] * direction[i] for i in range(3)) for r in rows], axis=-1)
    h = np.sort(np.abs(h), axis=-1)[..., ::-1]
    rgb = np.stack([h[..., 0] - h[..., 1], h[..., 1] - h[..., 2], np.sqrt(3) * h[..., 2]], axis=-1)
    rgb /= rgb.max(axis=-1, keepdims=True)
    return rgb**0.6
