"""Separate the red dot from its companion galaxy in each Webb and Hubble filter."""

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import gaussian_filter, shift
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from common import raw, res, save, z

# Central wavelength in microns.
FILTERS = dict(
    F606W=0.592,
    F814W=0.806,
    F090W=0.902,
    F115W=1.154,
    F150W=1.501,
    F200W=1.989,
    F210M=2.093,
    F277W=2.776,
    F356W=3.565,
    F410M=4.084,
    F444W=4.402,
)
FITTED = ("F444W", "F150W", "F200W", "F277W", "F356W", "F410M")
# Filters that admit strong lines: bandwidth in microns and share of slow [O III].
LINES = dict(
    F277W=(0.672, ("slow_Hb",), 1 / 2.98),
    F356W=(0.787, (), 1),
    F410M=(0.436, ("slow_Ha", "fast_Ha"), 0),
    F444W=(1.024, ("slow_Ha", "fast_Ha"), 0),
)
PIXEL = 0.05
STAR = (35, 104)
MIDDLE = 100
yy, xx = np.mgrid[MIDDLE - 12 : MIDDLE + 13, MIDDLE - 12 : MIDDLE + 13]
inside = np.hypot(xx - MIDDLE, yy - MIDDLE) < 9.5


def cutouts():
    """Return each image in nJy per pixel."""
    with fits.open(raw / "nircam_cutouts.fits") as h:
        return {
            (x.header.get("FILTER") or x.name).replace("-CLEAR", ""): x.data.astype(
                float
            )
            * 10
            for x in h
        }


def star(image):
    """Use a nearby star as the point-source image, centered to a fraction of a pixel."""
    x, y, n = *STAR, 7
    s = image[y - n - 3 : y + n + 4, x - n - 3 : x + n + 4].copy()
    s -= np.median(np.r_[s[0], s[-1], s[:, 0], s[:, -1]])
    s = s / s[3:-3, 3:-3].sum()
    j, i = np.indices(s.shape)
    c = len(s) // 2
    q = np.clip(s, 0, None) * (np.hypot(j - c, i - c) < 3.5)
    offset = -((q * j).sum() / q.sum() - c), -((q * i).sum() / q.sum() - c)
    return shift(s, offset, order=3)


def blur(image, size, axis=1, angle=0):
    if size <= 0.05:
        return image
    if axis == 1:
        return gaussian_filter(image, size)
    v, u = np.mgrid[-9:10, -9:10]
    a = u * np.cos(angle) + v * np.sin(angle)
    b = -u * np.sin(angle) + v * np.cos(angle)
    kernel = np.exp(-0.5 * ((a / size) ** 2 + (b / (size * axis)) ** 2))
    return fftconvolve(image, kernel / kernel.sum(), mode="same")


def place(point, x, y, size=0, axis=1, angle=0):
    half = len(point) // 2
    iy, ix = int(round(y)) - MIDDLE + 22, int(round(x)) - MIDDLE + 22
    pad = np.zeros((45, 45))
    pad[iy - half : iy + half + 1, ix - half : ix + half + 1] = point
    pad = shift(pad, (y - round(y), x - round(x)), order=3)
    return blur(pad, size, axis, angle)[10:35, 10:35]


class Scene:
    """A red point, an elliptical companion and a flat background in one filter."""

    def __init__(self, image):
        self.point = star(image)
        stamp = image[MIDDLE - 12 : MIDDLE + 13, MIDDLE - 12 : MIDDLE + 13]
        blank = image[20:80, 60:130]
        blank = blank[np.isfinite(blank) & (blank != 0)]
        noise = 1.4826 * np.median(abs(blank - np.median(blank)))
        # Add 6% of the local brightness for the imperfect point-source image.
        model = 0.06 * np.clip(gaussian_filter(stamp, 0.7), 0, None)
        self.error = np.hypot(noise, model)[inside]
        self.data = stamp[inside]

    def solve(self, p):
        dot = place(self.point, p[0], p[1], abs(p[7]) if len(p) > 7 else 0)
        companion = place(self.point, *p[2:7])
        design = np.array([dot[inside], companion[inside], np.ones(inside.sum())]).T
        design = design / self.error[:, None]
        flux = np.linalg.lstsq(design, self.data / self.error, rcond=None)[0]
        return flux, design, design @ flux - self.data / self.error

    def fit(self):
        lo, hi = [94, 95, 100, 100, 0.3, 0.15, -4], [98, 99, 106, 106, 6, 1, 4]
        fits_ = [
            least_squares(
                lambda p: self.solve(p)[2],
                [96, 97, 103, 103, 2.0, 0.5, angle],
                bounds=(lo, hi),
            )
            for angle in (0.5, 1.2, 2.2)
        ]
        point = min(fits_, key=lambda r: r.cost)
        wide = least_squares(
            lambda p: self.solve(p)[2],
            list(point.x) + [0.5],
            bounds=(lo + [0.0], hi + [4]),
        )
        return point, wide


def line_light(name):
    """Largest contribution from emission lines, if all of their light is in the dot."""
    if name not in LINES:
        return 0.0
    width, hydrogen, oxygen = LINES[name]
    t = pd.read_csv(res / "lines.csv").pivot(
        index="source", columns="quantity", values="value"
    )
    wind = pd.read_csv(res / "wind.csv").set_index("source")
    flux = t[list(hydrogen)].sum(axis=1) + t.slow_OIII * oxygen
    if "slow_Hb" in hydrogen:
        flux = flux + wind.fast_Hb
    # 1e-18 erg/s/cm2 spread over the filter, converted to nJy.
    return flux.max() * 1e-18 * FILTERS[name] ** 2 / (2.99792458e14 * width) * 1e32


def photometry():
    images = cutouts()
    shapes, sizes, rows = {}, [], []
    for name in FITTED:
        scene = Scene(images[name])
        point, wide = scene.fit()
        shapes[name] = point.x
        sizes.append(
            dict(
                filter=name,
                pixels=inside.sum(),
                chi2_point=2 * point.cost,
                chi2_resolved=2 * wide.cost,
                best_radius_arcsec=abs(wide.x[7]) * PIXEL,
                separation_arcsec=np.hypot(
                    point.x[0] - point.x[2], point.x[1] - point.x[3]
                )
                * PIXEL,
            )
        )
    for name, wave in FILTERS.items():
        scene = Scene(images[name])
        flux, design, _ = scene.solve(shapes.get(name, shapes["F444W"]))
        error = 1.5 * np.sqrt(np.diag(np.linalg.inv(design.T @ design)))
        rows.append(
            dict(
                filter=name,
                wavelength_um=wave,
                emitted_angstrom=wave * 1e4 / (1 + z),
                dot_njy=flux[0],
                dot_error_njy=error[0],
                companion_njy=flux[1],
                companion_error_njy=error[1],
                line_light_maximum_njy=line_light(name),
            )
        )
    t = save("sizes", sizes)
    print(t.to_string())
    assert (t.best_radius_arcsec < 0.03).all()
    t = save("photometry", rows)
    print(t.round(3).to_string())
    t = t.set_index("filter")
    jump = t.dot_njy.F277W / t.dot_njy.F210M
    least = (t.dot_njy.F277W - t.line_light_maximum_njy.F277W) / t.dot_njy.F210M
    print(f"Rise from F210M to F277W {jump:.2f}, at least {least:.2f} without lines")
