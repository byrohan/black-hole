from common import *


def events(o):
    (file,) = raw.glob("acisf" + str(o) + "*evt2.fits.gz")
    with fits.open(file) as f:
        e = f["EVENTS"]
        h = e.header
        assert e.verify_checksum() == e.verify_datasum() == 1 and int(h["OBS_ID"]) == o
        d = e.data
        w = WCS(naxis=2)
        for key, pre in [
            ("crpix", "TCRPX"),
            ("crval", "TCRVL"),
            ("ctype", "TCTYP"),
            ("cdelt", "TCDLT"),
        ]:
            setattr(
                w.wcs, key, [h[pre + str(d.names.index(k) + 1)] for k in ("x", "y")]
            )
        q = (d["energy"] >= 500) & (d["energy"] <= 7000)
        a = d[q]
        pos = w.pixel_to_world(a["x"].astype(float) - 1, a["y"].astype(float) - 1)
        east, north = gal.spherical_offsets_to(pos)
        pnt = SkyCoord(h["RA_PNT"], h["DEC_PNT"], unit="deg")
        rr = gal.separation(pos).arcsec
        x = pd.DataFrame(
            dict(
                obsid=o,
                date=h["DATE-OBS"],
                roll=h["ROLL_NOM"],
                offaxis=gal.separation(pnt).arcmin,
                exposure=h["EXPOSURE"],
                r=rr,
                blind_r=orig.separation(pos).arcsec,
                east=east.arcsec,
                north=north.arcsec,
                keV=a["energy"].astype(float) / 1000,
                pi=a["pi"].astype(int),
                chip=a["ccd_id"].astype(int),
                chipx=a["chipx"].astype(int),
                chipy=a["chipy"].astype(int),
                frame=a["expno"].astype(int),
                badstatus=a["status"].any(axis=1),
                badgrade=~np.isin(a["grade"], [0, 2, 3, 4, 6]),
            )
        )
        return x


def extract():
    full = pd.concat([events(o) for o in obs], ignore_index=True)
    d = save("events", full[full.r <= 65])
    a = []
    for o, t in d.groupby("obsid", sort=False):
        q = t[t.r <= 3]
        b = t[(t.r > 10) & (t.r <= 25)]
        y = t.iloc[0]
        a.append(
            dict(
                obsid=o,
                date=y.date,
                exp=y.exposure,
                roll=y.roll,
                offaxis=y.offaxis,
                on=len(q),
                off=len(b),
                bg=len(b) * 9 / 525,
                inner=(q.r <= 1.5).sum(),
                hard=(q.keV >= 2).sum(),
                hardoff=(b.keV >= 2).sum(),
                east=q.east.mean(),
                north=q.north.mean(),
                chip=",".join(map(str, q.chip.unique())),
                xlo=q.chipx.min(),
                xhi=q.chipx.max(),
                ylo=q.chipy.min(),
                yhi=q.chipy.max(),
                nframe=q.frame.nunique(),
                npixel=len(q.drop_duplicates(["chip", "chipx", "chipy"])),
                badstatus=q.badstatus.sum(),
                badgrade=q.badgrade.sum(),
            )
        )
    a = save("epochs", a)
    print(a.round(3).to_string(index=False))
    print(
        gal.to_string("hmsdms"),
        z,
        orig.separation(gal).arcsec,
        orig.separation(sloan).arcsec,
    )
    print(
        "Exposure",
        a.exp.sum(),
        "blind",
        sum(d.blind_r <= 3),
        sum((d.blind_r > 8) & (d.blind_r <= 14)),
    )
    print(
        "on/off/bkg",
        a.on.sum(),
        a.off.sum(),
        a.bg.sum(),
        "hard",
        a.hard.sum(),
        a.hardoff.sum(),
    )
    print("off exposure positions", d[d.r <= 25].groupby(["obsid", "chip"]).size())
    return full


if __name__ == "__main__":
    extract()
