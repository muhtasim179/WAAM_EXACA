"""Put the CFD temperature record (0.5 mm grid) on the fine ExaCA grid.

  python3 cfd_to_grid.py cfd/B0.csv runs/B0.catemp --window 2.25 4.25 -3.7 4.2 -1.7 3.1 --cell 10

The CFD file has one line per melting event: x, y, z, tm, tl, cr (metres, seconds, K/s).

1. Keep only the last event of every CFD cell. It leaves the final grains.
2. Give each CFD cell a flag: 1 = melted, 0 = never melted.
3. Fill two layers of cells around the melted region with the mean of their neighbours,
   so that there is something to interpolate to at the edge.
4. Interpolate flag, tm, tl and log(cr) linearly in x, y and z to every ExaCA cell.
   A cell melts where the interpolated flag is at least 0.5.
"""
import argparse

import numpy as np
from scipy.interpolate import RegularGridInterpolator

COARSE = 0.5e-3     # CFD cell size (m)


def last_events(events):
    """Last freezing event of every CFD cell."""
    events = events[np.argsort(events[:, 4])]           # in order of freezing time
    cell = np.round(events[:, :3] / COARSE * 2).astype(int)
    _, last = np.unique(cell[::-1], axis=0, return_index=True)
    return events[::-1][last]


def fill_one_layer(values):
    """Give empty cells (NaN) the mean of their neighbours that have a value."""
    padded = np.pad(values, 1, constant_values=np.nan)
    total, count = np.zeros(values.shape), np.zeros(values.shape)
    for shift in np.ndindex(3, 3, 3):
        neighbour = padded[tuple(slice(s, s + n) for s, n in zip(shift, values.shape))]
        known = np.isfinite(neighbour)
        total[known] += neighbour[known]
        count[known] += 1
    empty = np.isnan(values) & (count > 0)
    filled = values.copy()
    filled[empty] = total[empty] / count[empty]
    return filled


p = argparse.ArgumentParser()
p.add_argument("cfd")
p.add_argument("output")
p.add_argument("--window", nargs=6, type=float, required=True, help="x0 x1 y0 y1 z0 z1 in mm")
p.add_argument("--cell", type=float, required=True, help="ExaCA cell size in um")
a = p.parse_args()
window = np.array(a.window).reshape(3, 2) * 1e-3
cell = a.cell * 1e-6

# CFD events in the window, with a margin of two cells
events = np.loadtxt(a.cfd, delimiter=",", skiprows=1)
margin = 2.5 * COARSE
near = ((events[:, :3] > window[:, 0] - margin) & (events[:, :3] < window[:, 1] + margin)).all(axis=1)
events = last_events(events[near])

# put them on a regular grid with two empty layers around it
start = events[:, :3].min(axis=0) - 2 * COARSE
index = np.round((events[:, :3] - start) / COARSE).astype(int)
shape = index.max(axis=0) + 3
axes = [start[i] + COARSE * np.arange(shape[i]) for i in range(3)]


def on_grid(values, empty):
    grid = np.full(shape, empty)
    grid[tuple(index.T)] = values
    return grid


def interpolator(values):
    grid = fill_one_layer(fill_one_layer(on_grid(values, np.nan)))
    return RegularGridInterpolator(axes, np.nan_to_num(grid), bounds_error=False, fill_value=None)


melted = RegularGridInterpolator(axes, on_grid(1.0, 0.0), bounds_error=False, fill_value=None)
tm, tl, log_cr = (interpolator(v) for v in (events[:, 3], events[:, 4], np.log10(events[:, 5])))

# ExaCA cell centres, one slice in x at a time to save memory
x, y, z = (np.arange(lo + cell / 2, hi, cell) for lo, hi in window)
slice_yz = np.stack(np.meshgrid(y, z, indexing="ij"), axis=-1).reshape(-1, 2)
written = 0
with open(a.output, "wb") as f:
    for xi in x:
        points = np.column_stack([np.full(len(slice_yz), xi), slice_yz])
        points = points[melted(points) >= 0.5]
        if len(points) == 0:
            continue
        melts = tm(points)
        freezes = np.maximum(tl(points), melts + 1e-6)
        np.column_stack([points, melts, freezes, 10 ** log_cr(points)]).astype("<f8").tofile(f)
        written += len(points)

print(f"{len(events)} CFD cells -> {written:,} ExaCA cells of {a.cell:g} um")
