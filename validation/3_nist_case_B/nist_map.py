"""Read NIST's EBSD map of Case B and find the plate surface and the melt pool on it."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from orientations import from_euler


def read_ctf(path):
    """Oxford .ctf file -> step (um), measured (True/False per point), orientations."""
    header = {}
    with open(path, errors="replace") as f:
        for line_number, line in enumerate(f, start=1):
            word = line.split("\t")
            if word[0] in ("XCells", "YCells", "XStep"):
                header[word[0]] = float(word[1])
            if word[:2] == ["Phase", "X"]:          # last header line
                break
    table = np.loadtxt(path, skiprows=line_number)
    shape = int(header["YCells"]), int(header["XCells"])
    measured = (table[:, 0] > 0).reshape(shape)
    return header["XStep"], measured, from_euler(table[:, 5:8]).reshape(*shape, 4)


def find_pool(step, measured):
    """Plate surface, melt pool boundary (both as depth in um for every column) and pool mask.

    The boundary is the line NIST drew on the map. The plate surface is a straight line
    through the top of the map on both sides of the pool. The bead above it is left out,
    because the simulation has a flat plate.
    """
    ny, nx = measured.shape
    x = np.arange(nx) * step
    top = np.argmax(measured, axis=0) * step

    line = np.loadtxt(os.path.join(HERE, "nist_pool_boundary.csv"), delimiter=",")
    line = line[np.argsort(line[:, 0])]
    outside = (x < line[0, 0] - 1) | (x > line[-1, 0] + 1)
    plate = np.polyval(np.polyfit(x[outside], top[outside], 1), x)
    boundary = np.interp(x, line[:, 0], line[:, 1], left=-1, right=-1)

    depth = np.arange(ny)[:, None] * step
    pool = measured & (depth >= np.maximum(top, plate)) & (depth < boundary)
    return x, plate, boundary, pool
