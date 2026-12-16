"""Recover energy, pulse-height channels and detector coordinates from Chandra FITS."""

from measure import extract, fits, WCS, SkyCoord, host, np, pd, raw, res, sources

allgal = {n: t[0] for n, t in sources.items()}


def getpi(f, coord):
    with fits.open(f) as fp:
        d = fp["EVENTS"].data
        h = fp["EVENTS"].header
        cols = [d.names.index(a) + 1 for a in ["x", "y"]]
        w = WCS(naxis=2)
        for attr, pre in [
            ("crpix", "TCRPX"),
            ("crval", "TCRVL"),
            ("ctype", "TCTYP"),
            ("cdelt", "TCDLT"),
        ]:
            setattr(w.wcs, attr, [h[pre + str(i)] for i in cols])
        x, y = w.world_to_pixel(coord)
        x += 1
        y += 1
        dx = (d["x"].astype(float) - x) * abs(w.wcs.cdelt[0]) * 3600
        dy = (d["y"].astype(float) - y) * abs(w.wcs.cdelt[1]) * 3600
        r = np.hypot(dx, dy)
        e = d["energy"].astype(float) / 1e3
        q = (r < 65) & (e >= 0.5) & (e <= 7)
        p = SkyCoord(h["RA_NOM"], h["DEC_NOM"], unit="deg")
        return pd.DataFrame(
            dict(
                obsid=int(h["OBS_ID"]),
                exposure=h["EXPOSURE"],
                mjd=h["MJD-OBS"],
                keV=e[q],
                pi=d["pi"][q].astype(int),
                west=dx[q],
                north=dy[q],
                chip=d["ccd_id"][q].astype(int),
                chipx=d["chipx"][q].astype(int),
                chipy=d["chipy"][q].astype(int),
                r=r[q],
                off=coord.separation(p).arcmin,
            )
        )


def make(name, k):
    p, z = host(k)
    dfs = []
    for o in sources[name][1]:
        f = next(raw.glob(f"acisf{o:05d}*evt2.fits.gz"))
        dfs.append(getpi(f, p))
    v = pd.concat(dfs, ignore_index=True)
    print(
        name,
        len(v),
        v.groupby("obsid")
        .off.first()
        .describe()
        .loc[["min", "mean", "max"]]
        .round(2)
        .to_dict(),
        flush=True,
    )
    v.to_csv(res / f"{name}_pi.csv.gz", index=False)
