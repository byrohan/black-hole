"""Measure the fast hydrogen and test whether an ordinary wind can explain it."""

import numpy as np
import pandas as pd
from common import FWHM, Model, UNIT, distance_cm, load, profile, save, sets

SULFUR = ("S2a", "S2b")

DRAWS = 200
# Rescales the pipeline errors to the scatter measured around the best fit.
SCATTER = {3571: 1.07, 3572: 1.0}


def models():
    """Compare slow gas alone, a wind, gas near a black hole, and both together.

    The second setup leaves out the undetected sulfur lines, which gives the wind
    model fewer unused parameters and so a smaller penalty.
    """
    rows = []
    for source, setup, name, options in (
        (source, setup, name, options)
        for source in sets
        for setup in ("all lines", "without sulfur")
        for name, options in (
            ("slow gas", {}),
            ("wind", dict(wind=True)),
            ("black hole", dict(balmer=True)),
            ("black hole and wind", dict(balmer=True, wind=True)),
        )
    ):
        regions = load(source)
        if setup == "without sulfur":
            regions = [
                (w, f, e, tuple(x for x in names if x not in SULFUR))
                for w, f, e, names in regions
            ]
        m = Model(regions, sets[source], **options).fit((800, 1500, 2800))
        parts = m.components(m.p)
        row = dict(
            source=source,
            setup=setup,
            model=name,
            chi2=m.chi2,
            points=m.n,
            parameters=m.k,
            bic=m.bic,
        )
        for kind in ("balmer", "wind"):
            row[kind + "_fwhm_km_s"] = (
                parts[kind][1] * FWHM if kind in parts else np.nan
            )
        rows.append(row)
    t = save("models", rows)
    print(t.to_string())
    for key, g in t.groupby(["source", "setup"]):
        assert g.set_index("model").bic.idxmin() == "black hole", key


def fast_oxygen(region, zline, p):
    """Fit oxygen and Hβ with the fast hydrogen profile. Amplitudes may be negative."""
    wave, flux, error, _ = region
    columns = [
        profile(wave, line, zline, shift, np.exp(width))
        for shift, width in (p[:2], p[2:])
        for line in ("Hb", "O3")
    ]
    design = np.array(columns + [np.ones_like(wave), wave - wave.mean()]).T
    design = design / error[:, None]
    cov = np.linalg.inv(design.T @ design)
    amplitude = cov @ design.T @ (flux / error)
    return amplitude[2:4] * UNIT, np.sqrt(np.diag(cov))[2:4] * UNIT


def measure(regions, zline):
    m = Model(regions, zline, balmer=True).fit()
    parts, s = m.components(m.p), m.strengths()
    return m, dict(
        slow_fwhm_km_s=parts["slow"][1] * FWHM,
        fast_fwhm_km_s=parts["balmer"][1] * FWHM,
        fast_shift_km_s=parts["balmer"][0],
        slow_Ha=s["slow", "Ha"],
        fast_Ha=s["balmer", "Ha"],
        slow_NII=s["slow", "N2"],
        slow_Hb=s["slow", "Hb"],
        slow_OIII=s["slow", "O3"],
    )


def lines():
    """Fit both exposure sets, then refit with fresh noise to get the uncertainties."""
    rows, wind = [], []
    for source, zline in sets.items():
        regions = load(source)
        m, best = measure(regions, zline)
        draws = []
        for seed in range(1, DRAWS + 1):
            rng = np.random.default_rng(seed)
            noisy = [
                (w, f + rng.normal(size=len(f)) * e * SCATTER[source], e, names)
                for w, f, e, names in regions
            ]
            draws.append(measure(noisy, zline)[1])
        error = pd.DataFrame(draws).std(ddof=0)
        for name, value in best.items():
            unit = "km/s" if name.endswith("km_s") else "1e-18 erg/s/cm2"
            rows.append(
                dict(
                    source=source,
                    quantity=name,
                    value=value,
                    error=error[name],
                    unit=unit,
                )
            )
        (hb, oxygen), (ehb, eoxygen) = fast_oxygen(regions[1], zline, m.p)
        ratio = best["slow_OIII"] / best["slow_Ha"]
        expected = ratio * best["fast_Ha"]
        spread = np.hypot(eoxygen, ratio * error["fast_Ha"])
        wind.append(
            dict(
                source=source,
                fast_OIII=oxygen,
                fast_OIII_error=eoxygen,
                fast_OIII_if_wind=expected,
                wind_excluded_sigma=(expected - oxygen) / spread,
                fast_Hb=hb,
                fast_Hb_error=ehb,
                fast_Ha_over_Hb_minimum=best["fast_Ha"] / (max(hb, 0) + 2 * ehb),
            )
        )
    t = save("lines", rows)
    print(t.to_string())
    print(save("wind", wind).to_string())
    power(t)


def power(t):
    """Convert the fast hydrogen line into luminosity and a virial black hole mass."""
    t = t.set_index(["source", "quantity"])
    width = np.array([t.value[s, "fast_fwhm_km_s"] for s in sets])
    weight = np.array([t.error[s, "fast_fwhm_km_s"] for s in sets]) ** -2.0
    fwhm, efwhm = (width * weight).sum() / weight.sum(), weight.sum() ** -0.5
    rows = []
    for source in sets:
        flux = t.value[source, "fast_Ha"]
        lum = 4 * np.pi * distance_cm**2 * flux * 1e-18
        rows.append(
            dict(
                source=source,
                fast_Ha_significance=flux / t.error[source, "fast_Ha"],
                combined_fwhm_km_s=fwhm,
                combined_fwhm_error_km_s=efwhm,
                fast_Ha_luminosity_1e42_erg_s=lum / 1e42,
                fast_Ha_luminosity_error_1e42_erg_s=lum
                / 1e42
                * t.error[source, "fast_Ha"]
                / flux,
                log_mass_greene_ho_2005=np.log10(2e6)
                + 0.55 * np.log10(lum / 1e42)
                + 2.06 * np.log10(fwhm / 1e3),
                log_mass_reines_2013=6.57
                + 0.47 * np.log10(lum / 1e42)
                + 2.06 * np.log10(fwhm / 1e3),
                total_power_1e44_erg_s=130 * lum / 1e44,
            )
        )
    print(save("power", rows).T.to_string())
