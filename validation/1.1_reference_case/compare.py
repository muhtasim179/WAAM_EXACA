"""1.1 Compare grain number and grain area with the developers' reference sections.

Every line of a section file is one cell: three Euler angles, phase, x, y.
Cells with the same three angles belong to the same grain.
"""
import os
from math import sqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REFERENCE = os.path.join(HERE, "ExaCA-Data", "MTEX_Input")


def count_grains(path):
    """Number of grains and mean grain area (in cells)."""
    angles = np.loadtxt(path, usecols=(0, 1, 2)).round(4)
    grains = len(np.unique(angles, axis=0))
    return grains, len(angles) / grains


if not os.path.isdir(REFERENCE):
    raise SystemExit("Reference data missing. Run this first, in the folder 1.1_reference_case:\n"
                     "  git clone https://github.com/LLNL/ExaCA-Data.git")

print(f"{'section':8} {'quantity':18} {'this work':>10} {'reference':>10} {'difference':>11} {'noise':>6}")
for section, reference_file in (("XY", "TestProblemDirS_XY198_IPFCrossSectionData.txt"),
                                ("XZ", "TestProblemDirS_XZ100_IPFCrossSectionData.txt")):
    grains, area = count_grains(os.path.join(HERE, "results", f"section_{section}.txt.gz"))
    ref_grains, ref_area = count_grains(os.path.join(REFERENCE, reference_file))
    noise = 100 / sqrt(ref_grains)          # counting N grains has a random error of about sqrt(N)
    for name, a, b in (("grains", grains, ref_grains), ("mean area (cells)", area, ref_area)):
        print(f"{section:8} {name:18} {a:10.0f} {b:10.0f} {100 * (a - b) / b:+10.1f}% {noise:5.0f}%")
