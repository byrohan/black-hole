"""Fit the VLASS Quick Look maps at the fixed Legacy Surveys DR10 position. Units are mJy per beam."""

from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.cosmology import Planck18
from astropy.time import Time
from astropy.wcs import FITSFixedWarning
from pathlib import Path
from scipy.optimize import least_squares
import pandas as pd, numpy as np, warnings

warnings.filterwarnings("ignore", category=FITSFixedWarning)
root = Path("raw")


def load(epoch):
    image, h = fits.getdata(root / f"hs_radio{epoch}.fits", header=True)
    assert h["BUNIT"] == "Jy/beam" and h["CRVAL3"] == 3e9
    data = image.squeeze().astype(float) * 1000
    x0, y0 = WCS(h).celestial.world_to_pixel(pos)
    y, x = np.indices(data.shape)
    west = (x - x0) * abs(h["CDELT1"]) * 3600
    north = (y - y0) * h["CDELT2"] * 3600
    return h, data, west, north


def measure(epoch):
    h, data, west, north = load(epoch)
    major = h["BMAJ"] * 3600
    minor = h["BMIN"] * 3600
    t = np.deg2rad(h["BPA"])

    # Position angle measured east of north. Peak-normalized Gaussian synthesized beam.
    def beam(x, y):
        u = (y * np.cos(t) - x * np.sin(t)) / major
        v = (x * np.cos(t) + y * np.sin(t)) / minor
        return np.exp(-4 * np.log(2) * (u * u + v * v))

    def fit(x0, y0, refine=False):
        p = ((west - x0) ** 2 + (north - y0) ** 2 <= 6.5**2) & np.isfinite(data)
        x, y, z = west[p] - x0, north[p] - y0, data[p]
        a = beam(x, y)
        a = a - a.mean()
        amp = z @ a / (a @ a)
        if not refine:
            return amp
        r = least_squares(
            lambda p: p[2] * beam(x - p[0], y - p[1]) + p[3] - z,
            [0, 0, amp, np.median(z)],
            bounds=([-1.5, -1.5, -10, -5], [1.5, 1.5, 10, 5]),
        )
        return amp, *r.x[:3]

    forced, dx, dy, peak = fit(0, 0, True)
    offsets = np.arange(-30, 31, 10)
    sky = np.array(
        [fit(u, v) for u in offsets for v in offsets if np.hypot(u, v) >= 15]
    )
    rms = sky.std(ddof=1)
    mad = np.median(abs(sky - np.median(sky))) * 1.4826
    nu = 3 * (1 + z)
    Lnu = (
        4
        * np.pi
        * Planck18.luminosity_distance(z).to_value("m") ** 2
        * forced
        * 1e-29
        / (1 + z)
    )
    fraction = forced / rms
    return dict(
        epoch=epoch,
        utc=h["DATE-OBS"],
        mjd=Time(h["DATE-OBS"]).mjd,
        beam_major=major,
        beam_minor=minor,
        pa=h["BPA"],
        mJy_forced=forced,
        mJy_blank_std=rms,
        mJy_blank_robust=mad,
        snr=fraction,
        n_blank=len(sky),
        max_blank=sky.max(),
        min_blank=sky.min(),
        west_arcsec=dx,
        north_arcsec=dy,
        offset=np.hypot(dx, dy),
        mJy_recentered=peak,
        rest_GHz=nu,
        Lnu_W_per_Hz=Lnu,
    )


from common import gal as pos, z, save


def radio():
    t = save("radio", pd.DataFrame([measure(i) for i in range(4)]).sort_values("mjd"))
    print(
        t[
            [
                "utc",
                "mJy_forced",
                "mJy_blank_std",
                "snr",
                "west_arcsec",
                "north_arcsec",
                "offset",
                "Lnu_W_per_Hz",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    w = 1 / t.mJy_blank_std**2
    print("weighted mJy", np.average(t.mJy_forced, weights=w), 1 / np.sqrt(w.sum()))


if __name__ == "__main__":
    radio()
