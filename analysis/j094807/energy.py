from common import *


def energy():
    d = pd.read_csv(res / "events.csv")
    a = pd.read_csv(res / "epochs.csv")
    T = a.exp.sum()
    D = Planck18.luminosity_distance(z)
    factor = 4 * np.pi * D.to_value("cm") ** 2
    print(
        "distance",
        D,
        "lookback",
        Planck18.lookback_time(z),
        "scale kpc per arcsec",
        Planck18.kpc_proper_per_arcmin(z).value / 60,
    )
    rows = []
    alpha = 9 / 525
    for lo, hi in [(0.5, 7), (0.5, 2), (2, 7), (2, 4.7), (2, 5.8), (2, 6.3), (3, 6.3)]:
        v = d[(d.keV >= lo) & (d.keV < hi)]
        on = v[v.r <= 3]
        off = v[(v.r > 10) & (v.r <= 25)]
        n, m = len(on), len(off)
        err = np.sqrt(n + alpha**2 * m)
        conservative = max(
            0, 0.5 * chi2.ppf(0.025, 2 * n) - alpha * 0.5 * chi2.ppf(0.975, 2 * m + 2)
        )
        for tag in ["aciss_2am_cy26", "aciss_aimpt_cy25", "aciss_aimpt_cy24"]:
            arf = fits.getdata(raw / (tag + ".arf"), 1)
            x = (arf["ENERG_LO"] + arf["ENERG_HI"]) * 0.5
            y = arf["SPECRESP"].astype(float)

            def w(t):
                return t.keV.values / np.interp(t.keV.values, x, y) * 1.602176634e-9 / T

            f = w(on).sum() - alpha * w(off).sum()
            df = np.sqrt(np.sum(w(on) ** 2) + alpha**2 * np.sum(w(off) ** 2))
            # At the low-energy end, small effective areas make inverse weighting unreliable.
            if lo < 2:
                f = df = float("nan")
            rows.append(
                dict(
                    lo=lo,
                    hi=hi,
                    tag=tag,
                    n=n,
                    m=m,
                    b=m * alpha,
                    net=n - m * alpha,
                    err=err,
                    lo95=conservative,
                    restlo=lo * (1 + z),
                    resthi=hi * (1 + z),
                    flux=f,
                    fluerr=df,
                    lum=f * factor,
                    lerr=df * factor,
                    stress=(
                        conservative * lo / 1000 * 1.602176634e-9 / T * factor
                        if lo >= 2
                        else np.nan
                    ),
                )
            )
    t = save("energy", rows)
    print(t.iloc[::3].to_string(index=False, float_format=lambda a: f"{a:.4g}"))
    p = t[(t.lo == 2) & (t.hi == 4.7)].iloc[0]

    def xrb(m, s):
        return 10**29.37 * (1 + z) ** 2.03 * m + 10**39.28 * (1 + z) ** 1.31 * s

    u = []
    for m in [1e11, 1e12]:
        for s in [10, 100, 1000]:
            y = xrb(m, s)
            u.append(
                dict(
                    m=m,
                    s=s,
                    pred=y,
                    ratio=p.lum / y,
                    stressratio=p.stress / y,
                    needed=(p.lum - xrb(m, 0)) / xrb(0, 1),
                )
            )
    print(save("binaries", u).round(3).to_string(index=False))
    rng = np.random.default_rng(34754)
    prob = a.exp.values / T
    n = a.on.sum()
    expected = prob * n

    def score(v):
        return (((v - expected) ** 2) / expected).sum(axis=-1)

    stat = score(a.on.to_numpy())
    null = score(rng.multinomial(n, prob, size=200000))
    s = save(
        "rates",
        [
            dict(
                n=n,
                stat=stat,
                ge=(null >= stat).sum(),
                N=len(null),
                p=(1 + (null >= stat).sum()) / (len(null) + 1),
                min_rate=(a.on / a.exp * 1e3).min(),
                max_rate=(a.on / a.exp * 1e3).max(),
                weakest_on_off_p=binom.sf(
                    a.on - 1, a.on + a.off, alpha / (1 + alpha)
                ).max(),
            )
        ],
    )
    print(s.to_string(index=False))


if __name__ == "__main__":
    energy()
