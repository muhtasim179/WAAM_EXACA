"""Grain statistics of one cross-section. The same function is used for NIST and for ExaCA."""
import numpy as np

MIN_AREA = 25.0     # um2; smaller grains are not counted

NAMES = ["grains per 1000 um2", "mean grain area (um2)", "area grown from the plate",
         "area of round grains", "grain length / width", "grain tilt from vertical (deg)"]


def section_statistics(grain, pool, pixel):
    """grain  grain number of every pixel (row 0 = top, -1 = no data)
    pool   True for the pixels inside the melt pool
    pixel  pixel size (um)
    """
    pool = pool & (grain >= 0)
    pool_area = pool.sum() * pixel**2

    # A grain "grew from the plate" when it also has pixels outside the pool in this section.
    plate_grains = np.unique(grain[~pool & (grain >= 0)])
    from_plate = np.isin(grain[pool], plate_grains).mean()

    row, col = np.nonzero(pool)
    number = grain[pool]
    area, ratio, tilt = [], [], []
    for g, pixels in zip(*np.unique(number, return_counts=True)):
        if pixels * pixel**2 < MIN_AREA:
            continue
        # fit an ellipse: long axis = direction in which the pixels are spread most
        here = number == g
        spread, axis = np.linalg.eigh(np.cov(col[here], row[here]))
        area.append(pixels * pixel**2)
        ratio.append(np.sqrt(spread[1] / max(spread[0], 1e-12)))
        tilt.append(np.degrees(np.arccos(min(1, abs(axis[1, 1])))))
    area, ratio = np.array(area), np.array(ratio)

    return dict(zip(NAMES, [1000 * len(area) / pool_area, area.mean(), from_plate,
                            area[ratio < 2].sum() / area.sum(), np.median(ratio), np.median(tilt)]))
