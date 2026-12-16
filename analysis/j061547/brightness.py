"""Compare the red dot in 2023 and 2026 images, using a neighboring galaxy as a ruler."""

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from scipy.optimize import minimize
from common import DEC, GALAXY, RA, raw, save, z

GX = -(GALAXY[0] - RA) * np.cos(np.radians(DEC)) * 3600
GY = (GALAXY[1] - DEC) * 3600
# Neighboring galaxy, arcseconds west and north of the dot.
RULER = (1.78, 0.23)


def exposures():
    epochs = {}
    with fits.open(raw / "f150w_exposures.fits.gz") as h:
        for x in h[1:]:
            sci, err, good, west, north = x.data.astype(float)
            epochs.setdefault(x.header["ASSOC"], []).append(
                dict(
                    sci=sci,
                    good=good > 0.5,
                    west=west,
                    north=north,
                    mjd=x.header["MJD"],
                    file=x.header["FILE"],
                )
            )
    return sorted(epochs.values(), key=lambda e: e[0]["mjd"])


def ellipse(x, y, x0, y0, a, b, angle):
    c, s = np.cos(angle), np.sin(angle)
    u, v = (x - x0) * c + (y - y0) * s, -(x - x0) * s + (y - y0) * c
    return np.exp(-0.5 * ((u / a) ** 2 + (v / b) ** 2)) / (2 * np.pi * a * b) * 0.031**2


def point(x, y, x0, y0):
    core = ellipse(x, y, x0, y0, 0.024, 0.024, 0)
    return 0.72 * core + 0.28 * ellipse(x, y, x0, y0, 0.09, 0.09, 0)


def ring(e, x0=0, y0=0, inner=0.9, outer=2.2):
    r = np.hypot(e["west"] - x0, e["north"] - y0)
    return (r > inner) & (r < outer) & e["good"]


def solve(epoch, p):
    """Fit the dot and its companion to every exposure in one epoch."""
    normal, vector, parts = np.zeros((3, 3)), np.zeros(3), []
    for e in epoch:
        west, north = e["west"], e["north"]
        m = (np.hypot(west - GX / 2, north - GY / 2) < 0.75) & e["good"]
        _, sky, noise = sigma_clipped_stats(e["sci"][ring(e)])
        dot = point(west, north, p[0], p[1])[m]
        galaxy = ellipse(west, north, GX + p[0] + p[5], GY + p[1] + p[6], *p[2:5])[m]
        design = np.array([dot, galaxy, np.ones(m.sum())]).T
        y = e["sci"][m] - sky
        keep = abs(y - np.median(y)) < 12 * noise
        design, y = design[keep] / noise, y[keep] / noise
        normal += design.T @ design
        vector += design.T @ y
        parts.append((design, y))
    flux = np.linalg.solve(normal, vector)
    chi2 = sum(((y - design @ flux) ** 2).sum() for design, y in parts)
    return chi2, flux, np.sqrt(np.diag(np.linalg.inv(normal)))


def aperture(epoch, radius=0.3):
    """Measure the neighboring galaxy in a circle with a surrounding sky ring."""
    total, variance = [], []
    for e in epoch:
        m = np.hypot(e["west"] - RULER[0], e["north"] - RULER[1]) < radius
        g = m & e["good"]
        _, sky, noise = sigma_clipped_stats(e["sci"][ring(e, *RULER, 0.6, 1.2)])
        total.append(np.mean(e["sci"][g] - sky) * m.sum())
        variance.append(noise**2 * m.sum())
    return np.mean(total), np.sqrt(np.sum(variance)) / len(epoch)


def compare():
    first, second = exposures()

    def penalty(p):
        size = np.array(p[2:4])
        return 1e3 * (
            np.clip(np.abs(p[:2]) - 0.06, 0, 1).sum()
            + np.clip(0.03 - size, 0, 1).sum()
            + np.clip(size - 0.3, 0, 1).sum()
        )

    # The deeper first epoch sets the companion's shape for both.
    shape = minimize(
        lambda p: solve(first, p)[0] + penalty(p),
        [0, 0, 0.10, 0.07, 0.8, 0, 0],
        method="Nelder-Mead",
        options=dict(maxiter=3000, xatol=1e-4, fatol=1e-2),
    ).x
    rows = []
    for epoch in (first, second):
        pointing = minimize(
            lambda q: solve(epoch, [*q, *shape[2:]])[0]
            + 1e4 * np.clip(np.abs(q - shape[:2]) - 0.04, 0, 1).sum(),
            shape[:2],
            method="Nelder-Mead",
        ).x
        _, flux, error = solve(epoch, [*pointing, *shape[2:]])
        ruler, eruler = aperture(epoch)
        relative = flux[0] / ruler
        rows.append(
            dict(
                mjd=epoch[0]["mjd"],
                exposures=len(epoch),
                files=";".join(e["file"] for e in epoch),
                dot_counts=flux[0],
                dot_error_counts=error[0],
                neighbor_counts=ruler,
                neighbor_error_counts=eruler,
                dot_over_neighbor=relative,
                dot_over_neighbor_error=relative
                * np.hypot(error[0] / flux[0], eruler / ruler),
            )
        )
    t = save("brightness", rows)
    print(t.drop(columns="files").T.to_string())
    a, b = t.dot_over_neighbor
    ratio = b / a
    error = ratio * np.hypot(*(t.dot_over_neighbor_error / t.dot_over_neighbor))
    days = t.mjd[1] - t.mjd[0]
    save(
        "change",
        [
            dict(
                days=days,
                days_at_source=days / (1 + z),
                brightness_2026_over_2023=ratio,
                error=error,
            )
        ],
    )
    print(f"2026 / 2023 = {ratio:.3f} ± {error:.3f} over {days:.1f} days")
