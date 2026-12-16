"""Fit optical and X-ray spectra and compare the soft and hard X-ray centroids."""

from astrometry import k, z, sga, np, pd, raw, res, save
from events import make
from fold import Fit


def optical():
    spec = np.load(res / f"spec{k}.npz")
    g = pd.read_csv(raw / f"k{k}_agn.csv").iloc[0]
    for line in [
        "nev_3426",
        "oii_3726",
        "oiii_5007",
        "heii_4686",
        "hbeta",
        "hbeta_broad",
        "mgii_2796",
    ]:
        a = g[line + "_flux"]
        b = g[line + "_flux_ivar"]
        print("Catalog", line, a, round(a * np.sqrt(b), 2))
    # Predicted center. Gaussian of fixed observed velocity width against local linear continuum. Signed strength.
    out = []
    for src, v, lines in [
        (
            "DESI",
            z,
            [
                ("[Ne V]", 3426.86),
                ("[Ne III]", 3869.86),
                ("H delta", 4102.892),
                ("He II", 4687.02),
                ("H beta", 4862.68),
                ("[O III] a", 4960.295),
                ("[O III] b", 5008.240),
            ],
        ),
        (
            "NGC4951",
            sga.z_leda,
            [
                ("H beta", 4862.68),
                ("[O III]", 5008.240),
                ("H alpha", 6564.61),
                ("[N II]", 6585.27),
            ],
        ),
    ]:
        for line, l in lines:
            x0 = l * (1 + v)
            band = "B" if x0 < 5750 else ("R" if x0 < 7530 else "Z")
            x, y, iv, m = [
                spec[f"{band}_{p}"].astype(float)
                for p in ("WAVELENGTH", "FLUX", "IVAR", "MASK")
            ]
            dx = x - x0
            for w in ([150, 250] if line == "H delta" else [100, 200]):
                sig = x0 * w / 299792.458
                use = (m == 0) & (iv > 0) & np.isfinite(y + iv) & (abs(dx) < 37)
                if src == "NGC4951":
                    for neigh in [6549.86, 6564.61, 6585.27]:
                        if neigh != l:
                            use &= abs(x - neigh * (1 + v)) > 7
                X = np.stack(
                    [
                        np.ones(len(x)),
                        dx,
                        np.exp(-0.5 * (dx / sig) ** 2) / np.sqrt(2 * np.pi) / sig,
                    ],
                    axis=1,
                )[use]
                wt = np.sqrt(iv[use])
                A = X * wt[:, None]
                b = y[use] * wt
                p = np.linalg.lstsq(A, b, rcond=None)[0]
                red = ((b - A @ p) ** 2).sum() / (len(b) - 3)
                err = np.sqrt(max(red, 1) * np.linalg.inv(A.T @ A)[2, 2])
                out.append(
                    dict(
                        src=src,
                        line=line,
                        center=x0,
                        width=w,
                        n=len(b),
                        flux=p[2],
                        err=err,
                        snr=p[2] / err,
                        chi=red,
                    )
                )
    save("lines", out)


def xray():
    make("J130505", k)
    rr = []
    for r, lo, hi, step in [
        (3, 0.8, 6.9, 4),
        (3, 0.8, 6.9, 1),
        (3, 0.8, 6.9, 8),
        (3, 1.2, 6.9, 4),
        (2, 0.8, 6.9, 4),
        (4, 0.8, 6.9, 4),
        (5, 0.8, 6.9, 4),
    ]:
        for zz in [z, sga.z_leda, 0.0]:
            f = Fit("J130505", r=r, lo=lo, hi=hi, step=step, zabs=zz)
            y = f.test(6.4 / (1 + zz))
            rr.append([r, lo, step, zz, y["C0"], y["C1"], y["delta"]])
    save(
        "refit",
        pd.DataFrame(rr, columns=["r", "min", "group", "z", "null", "line", "change"]),
    )


def diff():
    t = pd.read_csv(res / "fp_points.csv")
    rng = np.random.default_rng(555827)
    out = []
    for r in [3, 4, 5]:
        g = t[t.rp <= r]

        def stat(tgroups):
            soft = []
            hard = []
            for v in tgroups:
                y = v[["u", "v"]].values
                i = v.keV.values < 2
                hard.append(y[~i])
                soft.append(y[i])
            return np.linalg.norm(np.vstack(soft).mean(0) - np.vstack(hard).mean(0))

        groups = [v for _, v in g.groupby("obsid")]
        s = stat(groups)

        def generate():
            soft = 0
            hard = 0
            for v in groups:
                a = v[["u", "v"]].values
                m = (v.keV < 2).sum()
                idx = rng.random((1000, len(v))).argsort(1)[:, :m]
                u = a[idx].sum(1)
                soft += u
                hard += a.sum(0) - u
            return np.linalg.norm(
                soft / (g.keV < 2).sum() - hard / (g.keV >= 2).sum(), axis=1
            )

        count = sum((generate() >= s).sum() for _ in range(30))
        out.append(
            dict(radius=r, diff=s, draws=30000, exceed=count, p=(count + 1) / 30001)
        )
    save("hardness", out)
