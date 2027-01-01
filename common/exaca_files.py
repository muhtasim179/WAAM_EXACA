"""Read the files that ExaCA uses and writes."""
import os
import re

import numpy as np


def exaca_data(name):
    """Full path of a data file that is installed with ExaCA."""
    prefix = os.environ.get("EXACA_PREFIX", os.path.expanduser("~/exaca-install"))
    path = os.path.join(prefix, "share", "ExaCA", name)
    if not os.path.isfile(path):
        raise SystemExit(f"{name} not found in {os.path.dirname(path)}. Set EXACA_PREFIX.")
    return path


def read_grid(vtk):
    """Number of cells (nx, ny, nz), origin (m) and cell size (m) of a result file."""
    with open(vtk, "rb") as f:
        header = f.read(2000).decode(errors="replace")
    cells = [int(v) for v in re.search(r"DIMENSIONS (\S+) (\S+) (\S+)", header).groups()]
    origin = [float(v) for v in re.search(r"ORIGIN (\S+) (\S+) (\S+)", header).groups()]
    size = float(re.search(r"SPACING (\S+)", header).group(1))
    return cells, origin, size


def read_field(vtk, name):
    """One field (GrainID or LayerID) as an array indexed [z, y, x].

    LayerID is -1 in cells that never melted.
    GrainID is positive for grains that started from the plate and negative for
    grains that nucleated in the liquid.
    """
    (nx, ny, nz), _, _ = read_grid(vtk)
    with open(vtk, "rb") as f:
        raw = f.read()
    title = re.search(rb"SCALARS " + name.encode() + rb" (\w+).*\nLOOKUP_TABLE default\n", raw)
    if title is None:
        raise SystemExit(f"{vtk} has no field {name}")
    start = title.end()

    if b"\nBINARY\n" in raw[:200]:
        number_type = {b"int": ">i4", b"short": ">i2", b"float": ">f4"}[title.group(1)]
        values = np.frombuffer(raw, number_type, nx * ny * nz, start).astype(np.int64)
    else:
        end = raw.find(b"SCALARS", start)
        values = np.array(raw[start:end if end > 0 else None].split(), dtype=np.int64)
    return values.reshape(nz, ny, nx)


def read_analysis_log(path):
    """Numbers printed by ExaCA-GrainAnalysis for one region."""
    text = open(path).read()
    patterns = {
        "grains": r"There are (\d+) grains",
        "mean grain volume (um3)": r"mean grain volume is ([\d.]+)",
        "mean misorientation to Z (deg)": r"relative to the Z direction \(in degrees\): ([\d.]+)",
        "nucleated fraction": r"\n-- The volume fraction of the region consisting of nucleated grains is ([\d.]+)",
    }
    return {name: float(re.search(p, text).group(1)) for name, p in patterns.items()}
