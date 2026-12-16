from xray import *
from scipy.spatial import cKDTree


def peaks(xy):
    tree = cKDTree(xy)
    n = tree.query_ball_point(xy, 2.0, return_length=True)
    out = []
    used = np.zeros(len(xy), bool)
    for i in np.argsort(-n):
        if n[i] < 10:
            break
        if used[i]:
            continue
        xy0 = xy[i]
        for j in range(6):
            m = tree.query_ball_point(xy0, 3.0)
            xy0 = xy[m].mean(0)
        if len(m) < 12:
            continue
        used[tree.query_ball_point(xy0, 10)] = True
        out.append([*xy0, len(m), n[i]])
    return np.array(out)


def locate(a):
    pnt = SkyCoord(146.99476, -1.333, unit="deg")
    dx, dy = gal.spherical_offsets_to(pnt)
    xy = a[["east", "north"]].values
    xy = xy[np.hypot(*(xy - np.array([dx.arcsec, dy.arcsec])).T) < 360]
    p = peaks(xy)
    return pd.DataFrame(p, columns=["east", "north", "n", "max"])


def refs(full):
    from astropy import units as u

    g = locate(full)
    g = g[g.n >= 25].reset_index(drop=True)
    co = gal.spherical_offsets_by(g.east.values * u.arcsec, g.north.values * u.arcsec)
    g["ra"] = co.ra.deg
    g["dec"] = co.dec.deg
    return save("peaks", g)


if __name__ == "__main__":
    full = pd.concat([events(o) for o in obs], ignore_index=True)
    print(refs(full).round(5).to_string(index=False)[:1200])
