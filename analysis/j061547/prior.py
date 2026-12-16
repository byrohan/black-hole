"""Check the position against published black hole lists, papers and databases."""

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from common import DEC, RA, match, raw, save

here = SkyCoord(RA, DEC, unit="deg")
LISTS = dict(
    census=("Baccus & Xu 2026", "https://arxiv.org/abs/2512.03281"),
    degraaff=("de Graaff et al.", "https://doi.org/10.5281/zenodo.17665942"),
    zhang=("Zhang et al. 2026", "https://doi.org/10.3847/1538-4365/aebc7f"),
    weibel=("W+26 sample", "https://doi.org/10.5281/zenodo.20611335"),
    barro=("Barro et al.", "https://github.com/guillermobc/Barro25"),
    rubies=("RUBIES", "https://doi.org/10.5281/zenodo.16758549"),
    ji=("Ji et al.", "https://doi.org/10.5281/zenodo.25094889"),
    lrdwatch=("LRD Watch, matched", "https://doi.org/10.5281/zenodo.23062632"),
)
LISTS["lrdwatch-candidates"] = ("LRD Watch, candidates", LISTS["lrdwatch"][1])


def separations(t):
    return here.separation(SkyCoord(t.ra.values, t.dec.values, unit="deg")).arcsec


def lists():
    """Distance from J061547 to the nearest entry of each published list."""
    t = pd.read_csv(match / "published.csv")
    rows = []
    for key, (name, link) in LISTS.items():
        sep = separations(t[t["list"] == key])
        rows.append(
            dict(
                source=name,
                entries=len(sep),
                nearest_arcsec=sep.min(),
                within_3_arcmin=(sep < 180).sum(),
                link=link,
            )
        )
    papers = pd.read_csv(match / "arxiv.csv", dtype={"paper": str})
    sep = separations(papers)
    rows.append(
        dict(
            source="Positions parsed from arXiv papers",
            entries=len(sep),
            nearest_arcsec=sep.min(),
            within_3_arcmin=(sep < 180).sum(),
            link="https://arxiv.org/abs/" + papers.paper[sep.argmin()],
        )
    )
    t = save("published", rows)
    print(t.to_string())
    assert (t.nearest_arcsec > 60).all()


def databases():
    """Count database entries here and at 3C 273, which checks that each query works."""
    rows = []
    for name, radius in (("simbad", 10), ("ned", 5)):
        counts = [
            len(pd.read_csv(raw / f"prior_{name}{tag}.csv")) for tag in ("", "_control")
        ]
        rows.append(
            dict(
                database=name.upper(),
                radius_arcsec=radius,
                entries=counts[0],
                entries_at_3C_273=counts[1],
            )
        )
    t = save("databases", rows)
    print(t.to_string())
    assert (t.entries == 0).all() and (t.entries_at_3C_273 > 0).all()


def selection():
    """Check the search against the published census and the same observation."""
    found = pd.read_csv(match / "search.csv")
    census = pd.read_csv(match / "published.csv").query("list == 'census'")
    a = SkyCoord(found.ra.values, found.dec.values, unit="deg")
    b = SkyCoord(census.ra.values, census.dec.values, unit="deg")
    _, sep, _ = a.match_to_catalog_sky(b)
    known = sep < 1.5 * u.arcsec
    t = pd.read_csv(match / "controls.csv")
    t["fast_hydrogen"] = (t.fwhm_km_s > 1000) & (t.broad_snr > 7) & (t.delta_bic > 15)
    t["J061547"] = t.srcid.isin([3571, 3572])
    save("controls", t)
    others = t[~t.J061547]
    assert t[t.J061547].fast_hydrogen.all()
    save(
        "selection",
        [
            dict(
                census_objects=len(census),
                census_recovered=known.sum(),
                same_observation_spectra=len(others),
                same_observation_without_fast_hydrogen=(~others.fast_hydrogen).sum(),
            )
        ],
    )
    print(known.sum(), "census matches;", np.sum(~others.fast_hydrogen), "controls")


def main():
    lists()
    databases()
    selection()
