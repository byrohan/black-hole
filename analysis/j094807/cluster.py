"""Test diffuse hot gas and the stellar X-ray budget at the galaxy distance."""

from common import np, pd, res, Planck18, save, z
from identifications import readrow
from fold import response, opacity
from scipy.stats import chi2
from astropy import constants as const, units as u


def spatial(d):
    rows = []
    for lo, hi in [(0, 1.5), (1.5, 3), (0, 3), (3, 5), (5, 10), (3, 10), (10, 25)]:
        a = d[(d.r > lo) & (d.r <= hi)]
        rows.append(
            dict(
                lo=lo,
                hi=hi,
                n=len(a),
                hard=(a.keV >= 2).sum(),
                soft=(a.keV < 2).sum(),
                per_arcsec2=len(a) / (np.pi * (hi * hi - lo * lo)),
            )
        )
    print(save("rings", rows).round(4).to_string(index=False))
    scale = Planck18.kpc_proper_per_arcmin(z).value / 60
    q = []
    for key, t in [("all", d), ("hard", d[d.keV >= 2])]:
        n = sum(t.r <= 3)
        m = sum((t.r > 3) & (t.r <= 10))
        # One-sided upper bound for the mean in the ring treating all events as diffuse emission.
        m95 = chi2.ppf(0.95, 2 * (m + 1)) / 2
        for rc in [1, 3, 5, 10, 20, 50, 100]:
            for beta in [0.6, 2 / 3, 0.8, 1.0]:

                def integral(r):
                    return np.expm1(
                        (1.5 - 3 * beta) * np.log1p((r * scale / rc) ** 2)
                    ) / (1.5 - 3 * beta)

                ratio = (integral(10) - integral(3)) / integral(3)
                q.append(
                    dict(
                        key=key,
                        rc_kpc=rc,
                        beta=beta,
                        n=n,
                        m=m,
                        ratio=ratio,
                        ring_if_all=n * ratio,
                        in95=m95 / ratio,
                        fraction=m95 / ratio / n,
                    )
                )
    a = save("profile", q)
    print(
        a[(a.key == "all") & np.isclose(a.beta, 2 / 3)].round(3).to_string(index=False)
    )


def gas():
    d = pd.read_csv(res / "events.csv")
    spatial(d)
    v = readrow("d94_meta_found_wh.tsv")
    mass = float(v["M500"]) * 1.0e14 * u.Msun
    r500 = float(v["r500"]) * u.Mpc
    kt = (const.G * 0.60 * const.m_p * mass / (2 * r500)).to_value("keV")
    print("T500", kt)
    rows = []
    for tag in ["aciss_2am_cy26", "aciss_aimpt_cy26"]:
        E, dx, mat, A, det = response(tag)
        for lo, hi, a, b in [(1.4, 2.2, 3.2, 5.0), (1.5, 2.0, 3.0, 4.0)]:
            soft = (det >= lo) & (det < hi)
            hard = (det >= a) & (det < b)
            s = soft[d.pi.to_numpy() - 1]
            h = hard[d.pi.to_numpy() - 1]
            inside = d.r <= 3
            ring = (d.r > 10) & (d.r <= 25)
            ns = sum(inside & s)
            nh = sum(inside & h)
            bs = sum(ring & s) * 9 / 525
            bh = sum(ring & h) * 9 / 525
            S = mat[soft].sum(axis=0) * A * dx / E
            H = mat[hard].sum(axis=0) * A * dx / E
            for T in [kt, 3, 5, 10, 20, np.inf]:
                for nh22 in [0.03, 0.1, 0.3, 1.0]:
                    model = np.exp(-(1 + z) * E / T - opacity(E) * nh22)
                    R = (model @ H) / (model @ S)
                    pred = R / (1 + R)
                    obs = (nh - bh) / (ns - bs)
                    rows.append(
                        dict(
                            tag=tag,
                            lo=lo,
                            hi=hi,
                            a=a,
                            b=b,
                            soft=ns,
                            hard=nh,
                            bgs=bs,
                            bgh=bh,
                            observed_ratio=obs,
                            T=T,
                            NH22=nh22,
                            ratio=R,
                            observed_over_model=obs / R,
                            frac_hard=pred,
                        )
                    )
    g = save("thermal", rows)
    bounds = []
    for band, v in g.groupby("lo"):
        n = v.iloc[0]
        p = 0.05 / 3
        low = 0.5 * chi2.ppf(p, 2 * n.hard)
        hi = 0.5 * chi2.ppf(1 - p, 2 * (n.soft + 1))
        bg = 0.5 * chi2.ppf(1 - p, 2 * round(n.bgh * 525 / 9) + 2) * 9 / 525
        b = (low - bg) / hi
        for temp in [kt, 10, np.inf]:
            maxratio = v[(v["T"] <= temp) & (v.NH22 <= 0.3)].ratio.max()
            bounds.append(
                dict(
                    lo=band,
                    upperT=temp,
                    ratio_lower=b,
                    gas_ratio=maxratio,
                    hard_fraction_bound=maxratio / b,
                    soft_suppression=1 - maxratio / n.observed_ratio,
                )
            )
    save("bounds", bounds)
    print(
        g[
            (g.tag == "aciss_2am_cy26")
            & (g["T"].isin([kt, 10, np.inf]))
            & g.NH22.isin([0.03, 0.3])
        ]
        .drop(columns="tag")
        .round(4)
        .to_string(index=False)
    )


def meerkat():
    v = readrow("d94_meta_found_radio.tsv")
    major = 3600 * float(v["Maj"])
    minor = 3600 * float(v["Min"])
    maj0 = 3600 * float(v["DCMaj"])
    min0 = 3600 * float(v["DCMin"])
    beam = np.sqrt(np.square([major, minor]) - np.square([maj0, min0]))
    print("beam", beam, "noise if Jy", float(v["Islrms"]) * 1e6)
    print(
        "position", np.array([float(v[k]) for k in ["e_RAJ2000", "e_DEJ2000"]]) * 3600
    )
    M = 10 ** float(readrow("d94_meta_found_wh.tsv")["logMs"])
    band = (
        pd.read_csv(res / "energy.csv")
        .query("lo==2 and hi==4.7 and tag=='aciss_2am_cy26'")
        .iloc[0]
    )
    L = band.lum
    area = 4 * np.pi * Planck18.luminosity_distance(z).to_value("cm") ** 2
    old = 10**29.37 * (1 + z) ** 2.03 * M
    new = 10**39.28 * (1 + z) ** 1.31
    nu = 1.284 * (1 + z)
    print("mass", M, "L", L, "M/L XRB term", old, "SFR needed", (L - old) / new)
    rows = []
    for k in [0.6, 0.8, 1.0]:
        for nt in [1, 0]:
            per = (
                1.0e27
                * (2.18 * nu ** (-0.1) + nt * 15.1 * nu ** (-k))
                * (1 + z)
                / area
                / 1.0e-26
            )
            # PyBDSF-native unit hypothesis. Preserve original VizieR numbers.
            for sigma in [0, 3]:
                f = (float(v["Ftot"]) + sigma * float(v["e_Ftot"])) * 1000
                rate = f / per
                rows.append(
                    dict(
                        slope=k,
                        nonthermal=nt,
                        sigma=sigma,
                        mjy=f,
                        per=per,
                        required=(L - old) / new,
                        pred_mjy=(L - old) / new * per,
                        sfr=rate,
                        xrb=old + rate * new,
                        ratio=L / (old + rate * new),
                        stress=band.stress / (old + rate * new),
                    )
                )
    print(save("meerkat", rows).round(4).to_string(index=False))
