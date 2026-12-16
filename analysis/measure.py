"""Recompute all measurements from public FITS event lists, galaxy catalog rows and proposal response."""

from pathlib import Path
import pandas as pd, numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.cosmology import Planck18
from scipy.stats import binom, chi2

raw = Path("raw")
res = Path("res")
sources = {"J130505": (39627631217349126, [29667, 30975])}


def extract(f, coord, radius=250):
    with fits.open(f) as fp:
        d = fp["EVENTS"].data
        h = fp["EVENTS"].header
        w = WCS(naxis=2)
        w.wcs.crpix = [h["TCRPX11"], h["TCRPX12"]]
        w.wcs.crval = [h["TCRVL11"], h["TCRVL12"]]
        w.wcs.ctype = [h["TCTYP11"], h["TCTYP12"]]
        w.wcs.cdelt = [h["TCDLT11"], h["TCDLT12"]]
        x, y = w.world_to_pixel(coord)
        x += 1
        y += 1
        dx = (d["x"].astype(float) - x) * abs(w.wcs.cdelt[0]) * 3600
        dy = (d["y"].astype(float) - y) * abs(w.wcs.cdelt[1]) * 3600
        z = d["energy"].astype(float) / 1e3
        q = (np.hypot(dx, dy) < radius) & (z >= 0.5) & (z <= 7)
        return pd.DataFrame(
            dict(
                obsid=int(h["OBS_ID"]),
                exposure=h["EXPOSURE"],
                mjd=h["MJD-OBS"],
                dt=d["time"][q].astype(float) - h["TSTART"],
                keV=z[q],
                west=dx[q],
                north=dy[q],
                chip=d["ccd_id"][q].astype(int),
                chipx=d["chipx"][q].astype(int),
                chipy=d["chipy"][q].astype(int),
            )
        )


def xrb(z, m, s):
    return 10**29.37 * (1 + z) ** 2.03 * m + 10**39.28 * (1 + z) ** 1.31 * s


def host(k):
    t = pd.read_csv(raw / f"k{k}_agn.csv")
    a = t[t.targetid == k].iloc[0]
    return SkyCoord(a.target_ra, a.target_dec, unit="deg"), a.z


def run(name, k, oids):
    pos, z = host(k)
    D = Planck18.luminosity_distance(z)
    broad = 4 * np.pi * D.to_value("cm") ** 2 * 1.602176634e-9
    primary = pd.read_csv(raw / f"k{k}_photo.csv").iloc[0]
    alt = pd.read_csv(res / f"ci{k}.csv").iloc[0]
    print(
        name,
        pos.to_string("hmsdms", precision=2),
        z,
        D,
        "xrb",
        xrb(z, primary.mass_cg, primary.sfr_cg),
        xrb(z, 10**alt.LOGM, 10**alt.LOGSFR),
        xrb(z, 1e12, 1000),
    )
    allobs = []
    for oid in oids:
        f = next(raw.glob(f"acisf{oid}*evt2.fits.gz"))
        d = extract(f, pos)
        h = fits.getheader(f, 1)
        d["day"] = h["DATE-OBS"][:10]
        d["offaxis_arcmin"] = pos.separation(
            SkyCoord(h["RA_NOM"], h["DEC_NOM"], unit="deg")
        ).arcmin
        allobs.append(d)
    d = pd.concat(allobs, ignore_index=True)
    d["r"] = np.hypot(d.west, d.north)
    d[d.r <= 36].to_csv(res / f"{name}_near.csv", index=False)
    print(
        d[d.r <= 10]
        .groupby(["obsid", "chip"])
        .agg(
            {
                "chipx": ["min", "max"],
                "chipy": ["min", "max"],
                "exposure": ["size", "first"],
            }
        )
    )
    t = fits.getdata(raw / "aciss_aimpt_cy26.arf")
    d["weighted"] = d.keV / np.interp(
        d.keV, (t["ENERG_LO"] + t["ENERG_HI"]) / 2, t["SPECRESP"]
    )
    rows = []
    for oid in oids + ["all"]:
        sel = d if oid == "all" else d[d.obsid == oid]
        exp = sel.groupby("obsid").exposure.first().sum()
        for R, a, b in (
            [(3, 10, 25)]
            if oid != "all"
            else [
                (3, 10, 25),
                (1.5, 10, 25),
                (2, 10, 25),
                (4, 10, 25),
                (5, 10, 25),
                (3, 12, 30),
                (3, 15, 36),
            ]
        ):
            alpha = R**2 / (b * b - a * a)
            for lo, hi in [(0.5, 7), (2, 7), (2, 4.7), (2.3, 4.1)]:
                band = sel[sel.keV.between(lo, hi)]
                on = band[band.r <= R]
                off = band[(band.r > a) & (band.r <= b)]
                n, m = len(on), len(off)
                bg = m * alpha
                L = broad / exp * (on.weighted.sum() - alpha * off.weighted.sum())
                low = (
                    max(
                        0,
                        chi2.ppf(0.025, 2 * n) / 2
                        - alpha * chi2.ppf(0.975, 2 * (m + 1)) / 2,
                    )
                    if n
                    else 0
                )
                rows.append(
                    dict(
                        name=name,
                        obs=oid,
                        day=sel.day.iloc[0] if oid != "all" else "all",
                        ks=exp / 1e3,
                        offaxis_arcmin=(
                            sel.offaxis_arcmin.mean() if oid != "all" else np.nan
                        ),
                        rad=R,
                        inner=a,
                        outer=b,
                        lo=lo,
                        hi=hi,
                        on=n,
                        off=m,
                        bg=bg,
                        p_local=binom.sf(n - 1, n + m, alpha / (1 + alpha)),
                        west=on.west.mean(),
                        north=on.north.mean(),
                        delta=np.hypot(on.west.mean(), on.north.mean()),
                        L=L,
                        stress=broad / exp * lo / 700 * low,
                        median=on.keV.median(),
                    )
                )
    s = pd.DataFrame(rows)
    s.to_csv(res / f"{name}_counts.csv", index=False)
    print(
        s[(s.rad == 3) & (s.inner == 10) & ((s.lo == 0.5) | (s.obs == "all"))]
        .round({"ks": 2, "bg": 3, "west": 2, "north": 2, "delta": 2})
        .to_string(index=False)
    )
