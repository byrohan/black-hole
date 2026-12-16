"""Locate the fast and slow hydrogen along the slit and compare with the red dot."""

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.optimize import least_squares
from common import C, DEC, GALAXY, RA, WAVE, path, save, sets


def toward_dot(slits):
    """Project the companion-to-dot direction onto increasing detector rows.

    Between nods the telescope moves and the source shifts along the detector. The
    recorded pointings and trace positions fix which way the rows run on the sky.
    """
    first, second = slits[0], slits[1]
    scale = np.cos(np.radians(DEC)) * 3600
    east = -(second["ra_v1"] - first["ra_v1"]) * scale
    north = -(second["dec_v1"] - first["dec_v1"]) * 3600
    rows = second["trace_c2"] - first["trace_c2"]
    unit = np.array([east, north]) / np.hypot(east, north) * np.sign(rows)
    dot = np.array([(RA - GALAXY[0]) * scale, (DEC - GALAXY[1]) * 3600])
    return unit @ dot, np.hypot(*dot)


def center(y, f, e):
    def residual(p):
        return (p[0] * np.exp(-0.5 * ((y - p[1]) / p[2]) ** 2) - f) / e

    bounds = ([-np.inf, -4, 0.5], [np.inf, 4, 3.5])
    return least_squares(residual, [f.max(), 0, 1.0], bounds=bounds).x[1]


def offsets():
    rng = np.random.default_rng(1)
    rows = []
    for source, zline in sets.items():
        with fits.open(path(source)) as h:
            wave = np.array(h["SPEC1D"].data["wave"], float)
            image, weight = h["SCI"].data.astype(float), h["WHT"].data.astype(float)
            slits = Table(h["SLITS"].data)
        along, total = toward_dot(slits)
        scale = float(slits["slit_pixel_scale"][0])
        y = np.arange(len(image)) - (len(image) - 1) / 2
        v = (wave / (WAVE["Ha"] * (1 + zline)) - 1) * C
        good = np.isfinite(weight) & (weight > 0) & np.isfinite(image)
        variance = np.where(good, 1 / np.where(good, weight, 1), 0)
        near = abs(y) <= 4

        def profile(columns):
            n = np.maximum(good[:, columns].sum(1), 1)
            f = np.where(good, image, 0)[:, columns].sum(1) / n
            return f, np.sqrt(variance[:, columns].sum(1)) / n

        sky, esky = profile((abs(v) > 3500) & (abs(v) < 9000))
        fast = (abs(v) > 350) & (abs(v) < 1900)
        # Leave out the two nitrogen lines on either side of hydrogen.
        fast &= (abs(v - 944) > 170) & (abs(v + 674) > 170)
        row = dict(source=source)
        for name, columns in (("fast", fast), ("slow", abs(v) < 120)):
            f, e = profile(columns)
            f, e = (f - sky)[near], np.hypot(e, esky)[near]
            draws = [
                center(y[near], f + rng.normal(size=len(f)) * e, e) for _ in range(120)
            ]
            row[name + "_center_arcsec"] = center(y[near], f, e) * scale
            row[name + "_error_arcsec"] = np.std(draws) * scale
        row["offset_toward_dot_arcsec"] = np.sign(along) * (
            row["fast_center_arcsec"] - row["slow_center_arcsec"]
        )
        row["offset_error_arcsec"] = np.hypot(
            row["fast_error_arcsec"], row["slow_error_arcsec"]
        )
        row["dot_separation_along_slit_arcsec"] = abs(along)
        row["dot_separation_arcsec"] = total
        rows.append(row)
    t = save("offsets", rows)
    print(t.T.to_string())
    assert (t.offset_toward_dot_arcsec > 3 * t.offset_error_arcsec).all()
