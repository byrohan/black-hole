"""Spectra, constants and the shared emission-line model for J061547."""

from pathlib import Path
import numpy as np
import pandas as pd
from astropy.cosmology import Planck18
from astropy.io import fits
from scipy.optimize import least_squares, nnls

raw = Path("raw")
match = Path("match")
res = Path("res")
res.mkdir(exist_ok=True)
C = 299792.458
FWHM = 2.3548
RA, DEC = 93.946292, -57.752049
GALAXY = (93.946111, -57.751966)
z = 5.2765
# Redshift of the slow gas in each exposure set, keyed by archive source number.
sets = {3571: 5.2764, 3572: 5.2766}
# Vacuum wavelengths in microns. N2 and O3 carry their weaker doublet partners.
WAVE = dict(
    Hb=0.486271,
    O3=0.500824,
    Ha=0.656461,
    N2=0.658527,
    S2a=0.671829,
    S2b=0.673267,
)
PARTNER = dict(O3=(0.496030, 2.98), N2=(0.654986, 3.05))
REGIONS = (
    (("Ha", "N2", "S2a", "S2b"), 0.654986, 0.673267),
    (("Hb", "O3"), 0.486271, 0.500824),
)
PERMITTED = ("Ha", "Hb")
# Converts a fitted amplitude to 1e-18 erg/s/cm2.
UNIT = 2.998e3


def save(name, t):
    t = pd.DataFrame(t)
    t.to_csv(res / (name + ".csv"), index=False)
    return t


def path(source):
    return raw / f"spt0615-v4_g395h-f290lp_4212_{source}.spec.fits"


def resolution(wave):
    """Instrument width for G395H as a Gaussian sigma in km/s."""
    return C / (2700 * wave / 3.985 * 1.3) / FWHM


def gaussian(wave, center, sigma):
    v = (wave / center - 1) * C
    return np.exp(-0.5 * (v / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi) / C * center)


def profile(wave, line, zline, shift, sigma, extra=0):
    """One emission line, including its fixed-ratio partner where there is one."""

    def part(rest):
        center = rest * (1 + zline) * (1 + shift / C)
        width = np.hypot(np.hypot(sigma, resolution(center)), extra)
        return gaussian(wave, center, width)

    y = part(WAVE[line])
    if line in PARTNER:
        rest, ratio = PARTNER[line]
        y = y + part(rest) / ratio
    return y


def load(source):
    """Cut the hydrogen and oxygen regions from a one-dimensional spectrum."""
    with fits.open(path(source)) as h:
        d = h["SPEC1D"].data
        wave = np.array(d["wave"], float)
        flux = np.array(d["flux"], float) / wave**2
        error = np.array(d["err"], float) / wave**2
    good = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    wave, flux, error = wave[good], flux[good], error[good]
    regions = []
    for lines, first, last in REGIONS:
        m = (wave > first * (1 + sets[source]) * (1 - 7000 / C)) & (
            wave < last * (1 + sets[source]) * (1 + 7000 / C)
        )
        regions.append((wave[m], flux[m], error[m], lines))
    return regions


class Model:
    """Slow gas in every line, with optional fast gas.

    The `balmer` component adds fast gas to the hydrogen lines alone, as expected close
    to a black hole. The `wind` component adds it to every line, including oxygen.
    Line strengths are non-negative. Each region has a free linear continuum.
    """

    def __init__(self, regions, zline, balmer=False, wind=False):
        self.regions, self.z = regions, zline
        self.balmer, self.wind = balmer, wind

    def components(self, p):
        parts = {"slow": (p[0], np.exp(p[1]))}
        i = 2
        if self.balmer:
            parts["balmer"] = (p[i], np.exp(p[i + 1]))
            i += 2
        if self.wind:
            parts["wind"] = (p[i], np.exp(p[i + 1]))
        return parts

    def solve(self, p):
        out, residuals = [], []
        for wave, flux, error, lines in self.regions:
            names, columns = [], []
            for kind, (shift, sigma) in self.components(p).items():
                for line in lines:
                    if kind == "balmer" and line not in PERMITTED:
                        continue
                    names.append((kind, line))
                    columns.append(profile(wave, line, self.z, shift, sigma))
            x = (wave - wave.mean()) / np.ptp(wave)
            one = np.ones_like(wave)
            design = np.array(columns + [one, -one, x, -x]).T / error[:, None]
            norm = np.sqrt((design**2).sum(0))
            norm[norm == 0] = 1
            amplitude = nnls(design / norm, flux / error, maxiter=500)[0] / norm
            residuals.append(design @ amplitude - flux / error)
            out.append((names, amplitude))
        return out, np.concatenate(residuals)

    def fit(self, starts=(1800,)):
        best = None
        for start in starts:
            p, lo, hi, scale = (
                [0, np.log(100)],
                [-500, np.log(15)],
                [500, np.log(450)],
                [50, 0.3],
            )
            if self.balmer:
                p += [0, np.log(start)]
                lo += [-1500, np.log(425)]
                hi += [1500, np.log(4000)]
                scale += [100, 0.2]
            if self.wind:
                p += [-150, np.log(450)]
                lo += [-1500, np.log(150)]
                hi += [800, np.log(1500)]
                scale += [100, 0.2]
            r = least_squares(
                lambda q: self.solve(q)[1],
                p,
                bounds=(lo, hi),
                diff_step=1e-3,
                x_scale=scale,
            )
            if best is None or r.cost < best.cost:
                best = r
        self.p = best.x
        self.chi2 = 2 * best.cost
        self.out, r = self.solve(self.p)
        self.n = len(r)
        self.k = len(self.p) + sum(len(names) + 2 for names, _ in self.out)
        self.bic = self.chi2 + self.k * np.log(self.n)
        return self

    def strengths(self):
        return {
            key: value * UNIT
            for names, amplitude in self.out
            for key, value in zip(names, amplitude)
        }


distance_cm = Planck18.luminosity_distance(z).to("cm").value
