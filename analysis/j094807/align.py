from locate import *
from scipy.optimize import least_squares


def model(q, method):
    a = q[["x", "y"]].to_numpy()
    r = a[:, ::-1] * [-1, 1]
    d = q[["dx", "dy"]].to_numpy()
    if method == "median":
        return np.r_[np.median(d, axis=0), 0]

    def f(p):
        return (d - p[:2] - r * p[2]).ravel()

    return least_squares(f, [0.0, 0.0, 0.0], loss="soft_l1", f_scale=0.3).x


def align(full):
    g = refs(full)
    cat = (
        pd.concat([pd.read_csv(raw / f"hs_refs{i}.csv") for i in (0, 18)])
        .drop_duplicates("ls_id")
        .reset_index(drop=True)
    )
    a, b = gal.spherical_offsets_to(SkyCoord(cat.ra, cat.dec, unit="deg"))
    xy = np.stack([a.arcsec, b.arcsec], axis=1)
    tree = cKDTree(xy)
    d, j = tree.query(g[["east", "north"]].values, k=2)
    g["d"] = d[:, 0]
    g["d2"] = d[:, 1]
    g["id"] = j[:, 0]
    g[["x", "y"]] = xy[j[:, 0]]
    g["ls_id"] = cat.ls_id.values[j[:, 0]]
    g["target"] = (g.ls_id == 10995455760532404) & (g.d < 1.5)
    g["ref"] = (g.d < 1.5) & (g.d2 > 2) & (~g.target)
    g["type"] = cat.type.values[j[:, 0]]
    g["dx"] = g.east - g.x
    g["dy"] = g.north - g.y
    # Do not report irrelevant distances beyond the reference query footprint as actual neighbours.
    g.loc[g.d2 > 5.9, "d2"] = np.nan
    save("ties", g)
    print(
        g[["n", "d", "d2", "dx", "dy", "target", "ref", "type"]]
        .round(3)
        .to_string(index=False)
    )
    assert g.target.sum() == 1
    h = g[g.ref | g.target].copy()
    refrows = []
    out = []
    held = []
    for o in [0] + obs:
        q = h.copy()
        if o:
            a = full[full.obsid == o][["east", "north"]].values
            tree = cKDTree(a)
            for i, u in q.iterrows():
                p = np.array([u.east, u.north])
                for _ in range(5):
                    w = tree.query_ball_point(p, 3)
                    if len(w) < 5:
                        break
                    p = a[w].mean(0)
                q.loc[i, ["dx", "dy"]] = p - [u.x, u.y]
                q.loc[i, "n"] = len(w)
            q = q[q.n >= 8]
        q["obsid"] = o
        refrows.append(q)
        r = q[q.ref]
        target = q[q.target].iloc[0]
        t = target[["dx", "dy"]].to_numpy(dtype=float)
        for method in ("median", "rigid"):
            p = model(r, method)
            loo = []
            for i, u in r.iterrows():
                m = model(r.drop(i), method)
                pred = m[:2] + m[2] * np.array([-u.y, u.x])
                dist = np.hypot(u.dx - pred[0], u.dy - pred[1])
                held.append(
                    dict(
                        obsid=o,
                        method=method,
                        id=i,
                        dist=dist,
                        target=np.linalg.norm(t - m[:2]),
                    )
                )
                loo.append(dist)
            east, north = t - p[:2]
            out.append(
                dict(
                    obsid=o,
                    nref=len(r),
                    method=method,
                    raw=np.linalg.norm(t),
                    east=east,
                    north=north,
                    sep=np.hypot(east, north),
                    held50=np.median(loo),
                    held90=np.percentile(loo, 90),
                    rot=p[2] * 206264.8,
                )
            )
    save("centers", pd.concat(refrows))
    save("held", held)
    print(save("alignment", out).round(3).to_string(index=False))


if __name__ == "__main__":
    align(pd.concat([events(o) for o in obs], ignore_index=True))
