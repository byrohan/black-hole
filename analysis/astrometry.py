"""Check J130505.73-062625.60 in the Chandra field of NGC 4951. No network."""

from measure import (
    host,
    sources,
    extract,
    np,
    pd,
    Planck18,
    raw,
    res,
    fits,
    WCS,
    SkyCoord,
)
from peaks import peaks
from scipy.optimize import least_squares
from scipy.stats import binomtest, fisher_exact
from scipy.spatial import cKDTree
import gzip, io

k, oids = sources["J130505"]
center, z = host(k)
sga = pd.read_csv(raw / "fp_sga.csv").iloc[0]


def save(name, v, show=True):
    a = pd.DataFrame(v)
    a.to_csv(res / f"fp_{name}.csv", index=False)
    if show:
        print(name, a.round(5).to_string(index=False), flush=True)
    return a


def sky(c, r, d):
    x, y = c.spherical_offsets_to(SkyCoord(r, d, unit="deg"))
    return np.column_stack([-x.arcsec, y.arcsec])


def geometry():
    w, n = sky(SkyCoord(sga.ra, sga.dec, unit="deg"), center.ra.deg, center.dec.deg)[0]
    a = sga.d26 * 30
    rows = []
    for pa, q in [
        (sga.pa, sga.ba),
        (180 - sga.pa, sga.ba),
        (sga.pa - 10, 0.6),
        (sga.pa + 10, 0.6),
    ]:
        p = np.radians(pa)
        # SGA position angle is positive clockwise from up in a north-up, east-left image.
        major = w * np.sin(p) + n * np.cos(p)
        minor = w * np.cos(p) - n * np.sin(p)
        rho = np.hypot(major / a, minor / (a * q))
        rows.append(
            dict(
                pa=pa,
                q=q,
                west=w,
                north=n,
                separation=np.hypot(w, n),
                a=a,
                b=a * q,
                ellipse_radius=rho,
                edge=np.hypot(w, n) / rho,
            )
        )
    save("geometry", rows)
    d = Planck18.luminosity_distance(z).value
    print(
        "lookback",
        Planck18.lookback_time(z),
        "distance",
        d,
        "kpc/arcsec",
        Planck18.kpc_proper_per_arcmin(z).to("kpc/arcsec"),
    )
    for file in [f"k{k}_ls.csv", "fp_dr9.csv"]:
        t = pd.read_csv(raw / file)
        sep = np.sort(np.linalg.norm(sky(center, t.ra, t.dec), axis=1))
        print(file, sep[:2])


def model(g):
    # X-ray peak minus optical, seconds of arc. Linearized rigid rotation about the target.
    xy = g[["x", "y"]].values
    xy = xy[:, ::-1] * [-1.0, 1.0]
    d = g[["dx", "dy"]].values

    def residual(p):
        return d - p[:2] - xy * p[2]

    def f(p):
        r = residual(p)
        return (
            r / np.sqrt((np.sqrt(1 + np.sum(r * r, axis=1) / 0.35**2) + 1)[:, None] / 2)
        ).ravel()

    return least_squares(f, [0, 0, 0]).x


def position():
    t = pd.read_csv(raw / f"local{k}.csv")
    xy = sky(center, t.ra, t.dec)
    tree = cKDTree(xy)
    rho = np.linalg.norm(xy, axis=1)
    j = rho.argmin()
    rows = []
    obs = []
    stack = []
    paired = []
    rob = []
    for o in oids:
        file = next(raw.glob(f"acisf{o}*evt2.fits.gz"))
        with fits.open(io.BytesIO(gzip.decompress(file.read_bytes()))) as ff:
            hdu = ff["EVENTS"]
            h = hdu.header
            assert hdu.verify_checksum() == hdu.verify_datasum() == 1 and h[
                "OBS_ID"
            ] == str(o)
            d = hdu.data
            # Compute spherical distances from sky coordinates of individual events, independent of pixels-to-angle approximation.
            w = WCS(naxis=2)
            for attr, pre in [
                ("crpix", "TCRPX"),
                ("crval", "TCRVL"),
                ("ctype", "TCTYP"),
                ("cdelt", "TCDLT"),
            ]:
                setattr(w.wcs, attr, [h[pre + str(i)] for i in (11, 12)])
            u = w.pixel_to_world(d["x"].astype(float) - 1, d["y"].astype(float) - 1)
            r = u.separation(center).arcsec
            b = (d["energy"] >= 500) & (d["energy"] <= 7000)
            on = (r <= 3) & b
            off = (r > 10) & (r <= 25) & b
            hard = on & (d["energy"] >= 2000)
            v = np.array([(d["chipx"][on]), (d["chipy"][on])]).T
            obs.append(
                dict(
                    obsid=o,
                    roll=h["ROLL_NOM"],
                    on=on.sum(),
                    off=off.sum(),
                    bg=off.sum() * 9 / 525,
                    hard=hard.sum(),
                    soft=on.sum() - hard.sum(),
                    exposure=h["EXPOSURE"],
                    nframe=len(np.unique(d["expno"][on])),
                    pixels=len(np.unique(v, axis=0)),
                    maxpixel=np.max(np.unique(v, axis=0, return_counts=True)[1]),
                    status=np.sum(np.any(d["status"][on], axis=1)),
                    badgrade=np.sum(~np.isin(d["grade"][on], [0, 2, 3, 4, 6])),
                )
            )
        f = extract(file, center, 580)
        A = f[["west", "north"]].values
        p = peaks(A)
        dist, idx = tree.query(p[:, :2], k=2)
        g = pd.DataFrame(p, columns=["x", "y", "n", "top"])
        g[["dx", "dy"]] = p[:, :2] - xy[idx[:, 0]]
        g["r"] = np.linalg.norm(p[:, :2], axis=1)
        g["n1"] = dist[:, 0]
        g["n2"] = dist[:, 1]
        g["id"] = idx[:, 0]
        assert idx[g.r.argmin(), 0] == j
        ref = g[(g.r > 15) & (g.n1 < 1.5) & (g.n2 > 2)].copy()
        target = p[g.r.argmin(), :2]
        x = ref[["dx", "dy"]].median().values
        pars = model(ref)
        held = []
        jack = []
        for i in ref.index:
            sub = ref.drop(i)
            q = model(sub)
            v = ref.loc[i]
            rvec = v[["dx", "dy"]].values - q[:2] - q[2] * np.array([-v.y, v.x])
            held.append(np.linalg.norm(rvec))
            jack.append(np.linalg.norm(target - q[:2]))
            paired.append(
                dict(
                    obs=o,
                    id=int(v.id),
                    n=v.n,
                    west=rvec[0],
                    north=rvec[1],
                    sep=held[-1],
                )
            )
        correct = target - pars[:2]
        r20 = ref[ref.n >= 20]
        for label, u in [
            ("median", x),
            ("rigid", pars[:2]),
            ("bright", model(r20)[:2]),
            ("loose", model(g[(g.r > 15) & (g.n1 < 2) & (g.n2 > 2)])[:2]),
        ]:
            rob.append(
                dict(
                    obs=o,
                    method=label,
                    dx=u[0],
                    dy=u[1],
                    west=target[0] - u[0],
                    north=target[1] - u[1],
                    delta=np.linalg.norm(target - u),
                )
            )
        rows.append(
            dict(
                obs=o,
                n=len(ref),
                n20=len(r20),
                droll=pars[2] * 206265,
                west=correct[0],
                north=correct[1],
                offset=np.linalg.norm(correct),
                held_median=np.median(held),
                held90=np.percentile(held, 90),
                drop_min=min(jack),
                drop_max=max(jack),
            )
        )
        aa = A - pars[:2] - A[:, ::-1] * [-1, 1] * pars[2]
        f["u"], f["v"] = aa.T
        f["rp"] = np.linalg.norm(aa, axis=1)
        stack.append(f[f.rp <= 14])
    obs = save("events", obs)
    save("offsets", rows)
    save("methods", rob)
    save("held", paired, False)
    a = pd.concat(stack, ignore_index=True)
    save("points", a, False)
    print(
        "rate p",
        binomtest(obs.on[0], obs.on.sum(), obs.exposure[0] / obs.exposure.sum()).pvalue,
        "hardness p",
        fisher_exact(obs[["hard", "soft"]].values).pvalue,
    )
    out = []
    for rr in [2, 3, 4, 5]:
        v = a[a.rp <= rr]
        for cut, x in [("all", v), ("soft", v[v.keV < 2]), ("hard", v[v.keV >= 2])]:
            b = x[["u", "v"]].mean().values
            out.append(
                dict(
                    radius=rr,
                    band=cut,
                    n=len(x),
                    west=b[0],
                    north=b[1],
                    delta=np.linalg.norm(b),
                )
            )
    save("bands", out)
    dens = []
    for R in [150, 300, 540]:
        for scope, m in [
            ("all", rho > 5),
            (
                "bright extended",
                (rho > 5)
                & (t.flux_z >= t.loc[j, "flux_z"])
                & (t.type != "PSF")
                & (t.shape_r > 0),
            ),
        ]:
            n = int(((rho < R) & m).sum())
            dens.append(
                dict(
                    radius=R,
                    group=scope,
                    n=n,
                    n05=0.25 * n / (R**2 - 25),
                    n10=n / (R**2 - 25),
                )
            )
    save("density", dens)
