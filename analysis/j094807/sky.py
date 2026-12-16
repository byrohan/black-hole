"""Local random-offset control. Integrate expected matches over shift area."""

from survey import *


def lens(r, R, d):
    # Area of overlap between the circle of possible offset endpoints and a match circle.
    a = np.zeros(len(d))
    a[d <= R - r] = np.pi * r * r
    use = (d > R - r) & (d < R + r)
    x = d[use]
    v = (x * x + r * r - R * R) / (2 * x * r)
    w = (x * x + R * R - r * r) / (2 * x * R)
    triangle = 0.5 * np.sqrt((-x + r + R) * (x + r - R) * (x - r + R) * (x + r + R))
    a[use] = (
        r * r * np.arccos(np.clip(v, -1, 1))
        + R * R * np.arccos(np.clip(w, -1, 1))
        - triangle
    )
    return np.clip(a, 0, np.pi * r * r)


def test():
    peaks = pd.read_csv(res / "screened.csv")
    rest = raw / "hs_skyrest.csv"
    full = rest.exists() and rest.read_bytes().startswith(b"specobjid")
    assert full and len(peaks) == 132
    p = coord(peaks)
    cats = []
    for start in range(0, 132, 12):
        if start == 120:
            continue
        tab = pd.read_csv(rest if start == 96 else raw / f"hs_sky{start}.csv")
        assert len(tab) < 1000 and "specobjid" in tab
        if len(tab):
            cats.append(tab)
    data = pd.concat(cats, ignore_index=True).drop_duplicates("specobjid")
    i, j, d, _ = coord(data).search_around_sky(p, 123 * u.arcsec)
    pairs = data.iloc[j].reset_index(drop=True)
    pairs["distance"] = d.arcsec
    pairs["uid"] = peaks.uid.values[i]
    pairs["other_clear"] = peaks.other_clear.values[i]
    pairs = save("pairs", pairs.sort_values(["uid", "distance"]))
    q = pairs[pairs.distance < 1]
    print("sdss records < 1 arcsec", len(q), q.groupby("class").size())
    assert set(q.specobjid) == set(
        pd.read_csv(res / "short.csv").query("uid in @peaks.uid").specobjid
    )
    t = []
    for clean in [False, True]:
        for typ in ["any", "galaxy"]:
            g = pairs
            if clean:
                g = g[g.other_clear]
            if typ == "galaxy":
                g = g[g["class"] == "GALAXY"]
            d = g.distance.values
            for lo, hi in [(15, 55), (55, 120)]:
                for r in [0.5, 1.0, 2.0]:
                    mean = (
                        (lens(r, hi, d) - lens(r, lo, d))
                        / (np.pi * (hi * hi - lo * lo))
                    ).sum()
                    t.append(
                        dict(
                            peaks=peaks.other_clear.sum() if clean else len(peaks),
                            kind=typ,
                            lo=lo,
                            hi=hi,
                            r=r,
                            observed=sum(d <= r),
                            in_ring=sum((d > lo) & (d <= hi)),
                            expected=mean,
                        )
                    )
    a = save("sky", t)
    print(a[a.peaks == len(peaks)].round(6).to_string(index=False))


if __name__ == "__main__":
    test()
