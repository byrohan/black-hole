"""Construct X-ray peak positions without seeing the counterpart catalog."""

from pathlib import Path
import numpy as np, pandas as pd, warnings
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from scipy.stats import binom

warnings.simplefilter("ignore", FITSFixedWarning)
base = Path("match")
raw = Path("raw")
archives = pd.read_csv(base / "input/visits.csv")


def reference(g):
    r = g.iloc[0]
    W = WCS(naxis=2)
    W.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    W.wcs.crval = [r.ra, r.dec]
    W.wcs.crpix = [1.0, 1.0]
    W.wcs.cdelt = [-1 / 3600, 1 / 3600]
    return W


def read(g):
    # Reproject nonempty pixels exactly, without resampling the counts. Positions are west/north arcsec.
    p = []
    hdrs = []
    ref = reference(g)
    for i, row in enumerate(g.itertuples()):
        d, h = fits.getdata(raw / row.file, header=True)
        assert int(h["OBS_ID"]) == row.obs and d.min() >= 0
        assert any(
            str(h.get("DSVAL" + str(u))) == "500:7000" for u in range(1, 25)
        ), row.obs
        w = WCS(h, naxis=2)
        scale = abs(h["CDELT1"]) * 3600
        assert abs(scale - 0.492) < 1.0e-4
        yy, xx = np.nonzero(d)
        sky = w.all_pix2world(np.c_[xx, yy], 0)
        xy = ref.all_world2pix(sky, 0)
        p.append(np.column_stack([xy, d[yy, xx], np.full(len(xx), i)]))
        hdrs.append((w, d.shape, scale, row.obs, h["EXPOSURE"]))
    return np.vstack(p), hdrs, ref


def find(g):
    idx = g.field.iloc[0]
    points, imgs, W = read(g)
    grid = 420
    sz = 2 * grid + 1
    co = np.rint(points[:, :2] + grid).astype(int)
    ok = ((co >= 0) & (co < sz)).all(1)
    a = np.bincount(
        co[ok, 1] * sz + co[ok, 0], points[ok, 2], minlength=sz * sz
    ).reshape(sz, sz)
    smooth = gaussian_filter(a, 1.25)
    iy, ix = np.where((smooth >= 0.55) & (smooth == maximum_filter(smooth, 5)))
    start = np.column_stack([ix - grid, iy - grid])
    rr = np.linalg.norm(start, axis=1)
    order = np.argsort(-smooth[iy, ix], kind="stable")
    start = start[order[(rr[order] >= 21) & (rr[order] <= 374)]]
    cols = "field id west north ra dec radius visits exposure seed_x seed_y on off bkg other top second first_obs second_obs dist1 dist2 delta12 inner contrast mi_logp".split()
    if not len(start):
        return pd.DataFrame(columns=cols)
    # Use the same set of images for a peak across its aperture and its local background.
    xy = W.all_pix2world(start, 0)
    cover = []
    for w, shape, s, o, t in imgs:
        u = w.all_world2pix(xy, 0)
        margin = 15 / s + 3
        cover.append(((u >= margin) & (u < np.array(shape[::-1]) - 1 - margin)).all(1))
    cover = np.asarray(cover).T
    times = np.array([r[-1] for r in imgs])
    tree = cKDTree(points[:, :2])
    neighborhoods = tree.query_ball_point(start, 17.0)
    saved = []
    confirmed = []
    for seed, have, vs in zip(start, cover, neighborhoods):
        if not have.any() or not vs:
            continue
        p = points[vs]
        p = p[have[p[:, 3].astype(int)]]
        if len(p) == 0:
            continue
        x, y, n, obs = p.T

        def distance(u):
            return (x - u[0]) ** 2 + (y - u[1]) ** 2

        if n[distance(seed) <= 6**2].sum() < 20:
            continue
        center = seed.copy().astype(float)
        for _ in range(20):
            take = distance(center) <= 9
            total = n[take].sum()
            if total == 0:
                break
            q = np.array([x[take] @ n[take], y[take] @ n[take]]) / total
            if np.linalg.norm(q - seed) > 2.9:
                break
            if np.linalg.norm(q - center) < 1e-6:
                break
            center = q
        r = np.linalg.norm(center)
        if not 25 <= r <= 370:
            continue
        d = distance(center)
        take = d <= 9
        total = n[take].sum()
        if total < 20:
            continue
        back = n[(d > 64) & (d <= 196)].sum()
        expected = back * 9 / 132
        if expected > total * 0.35:
            continue
        if any(
            (pos[0] - center[0]) ** 2 + (pos[1] - center[1]) ** 2 < 25
            for pos in confirmed
        ):
            continue
        confirmed.append(center)
        v = obs[take].astype(int)
        counts = np.bincount(v, weights=n[take], minlength=len(imgs))
        top = np.argsort(-counts, kind="stable")[:2]
        pos = []
        for num in top:
            mask = take & (obs == num)
            pos.append(
                np.array([x[mask] @ n[mask], y[mask] @ n[mask]]) / counts[num]
                if counts[num]
                else np.full(2, np.nan)
            )
        if len(top) == 1:
            pos.append(np.full(2, np.nan))
        diff = np.linalg.norm(np.array(pos) - center, axis=1)
        c = W.all_pix2world(center[None, :], 0)[0]
        sec = counts[top[1]] if len(top) == 2 else 0
        obs2 = imgs[top[1]][3] if sec else -1
        saved.append(
            [
                idx,
                len(saved) + 1,
                *center,
                *c,
                r,
                have.sum(),
                times[have].sum(),
                *seed,
                total,
                back,
                expected,
                total - counts[top[0]],
                counts[top[0]],
                sec,
                imgs[top[0]][3],
                obs2,
                *diff,
                np.linalg.norm(pos[0] - pos[1]),
                n[d <= 1.5**2].sum(),
                expected / total,
                -binom.logsf(total - 1, total + back, 9 / 141) / np.log(10),
            ]
        )
    return pd.DataFrame(saved, columns=cols)
