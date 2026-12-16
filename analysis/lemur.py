"""Measure the LEMUR count maps independently of our event extraction."""

from astrometry import raw, np, io, gzip, center, WCS, fits, sky, save


def verify():
    rows = []
    for band in ("broad", "soft", "hard"):
        b = (raw / f"NGC4951_{band}_counts.fits.gz").read_bytes()
        with fits.open(io.BytesIO(gzip.decompress(b))) as f:
            u = next(u for u in f if u.data is not None)
            w = WCS(u.header, naxis=2)
            y, x = w.world_to_pixel(center)[::-1]
            i, j = int(round(float(x))), int(round(float(y)))
            field = u.data[j - 60 : j + 61, i - 60 : i + 61].astype(float)
            yy, xx = np.indices(field.shape)
            ww, nn = sky(
                center,
                *w.pixel_to_world_values((xx + i - 60).ravel(), (yy + j - 60).ravel()),
            ).T
            r = np.hypot(ww, nn)
            ct = field.ravel()
            bg = (r > 10) & (r <= 25)
            for h in [2, 3, 4, 5]:
                m = r <= h
                wc, nc = np.average([ww[m], nn[m]], axis=1, weights=ct[m])
                rows.append(
                    dict(
                        band=band,
                        r=h,
                        on=ct[m].sum(),
                        off=ct[bg].sum(),
                        expected=ct[bg].sum() * m.sum() / bg.sum(),
                        west=wc,
                        north=nc,
                        offset=np.hypot(wc, nc),
                    )
                )
    save("lemur", rows)
