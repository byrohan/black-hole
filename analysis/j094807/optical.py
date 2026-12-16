from common import *
from scipy.optimize import least_squares

C = 299792.458
f = fits.getdata(spec, 1)
lam = 10 ** f["loglam"].astype(float)
rest = lam / (1 + z)
y = f["flux"].astype(float)
weights = np.sqrt(f["ivar"].astype(float))
inst = f["wdisp"].astype(float) * 1.0e-4 * C * np.log(10)


def prof(w, shift, sig):
    center = w * (1 + z) * (1 + shift / C)
    width = np.hypot(sig, np.interp(center, lam, inst)) * center / C
    return np.exp(-0.5 * ((lam - center) / width) ** 2) / (width * np.sqrt(2 * np.pi))


def mask(c, span, strict):
    m = (np.abs(rest - c) < span) & (weights > 0)
    if strict:
        m &= f["and_mask"] == 0
    return m


def oxygen(strict, span, degree, one=0):
    c = {0: 4984, 1: 5008.2397, 2: 4960.2949}[one]
    m = mask(c, span, strict)
    base = [((rest - c) / span) ** i for i in range(degree + 1)]
    lines = [5008.2397, 4960.2949] if one == 0 else [c]

    def fn(p):
        u = np.array([prof(w, *p[:2]) for w in lines] + base).T
        return (y[m] - u[m] @ p[2:]) * weights[m]

    p0 = [0, 160] + [15] * len(lines) + [2] + [0] * degree
    q = least_squares(
        fn,
        p0,
        bounds=(
            [-500, 20] + [-np.inf] * (len(p0) - 2),
            [500, 700] + [np.inf] * (len(p0) - 2),
        ),
    )
    p = q.x
    e = np.sqrt(np.diag(np.linalg.inv(q.jac.T @ q.jac)))
    return dict(
        strict=strict,
        span=span,
        degree=degree,
        only=one,
        vel=p[0],
        dvel=e[0],
        z_line=(1 + z) * (1 + p[0] / C) - 1,
        sig=p[1],
        dsig=e[1],
        flux=p[2],
        err=e[2],
        f4959=p[3] if not one else np.nan,
        e4959=e[3] if not one else np.nan,
        chi2=q.fun @ q.fun,
        dof=len(q.fun) - len(p),
    )


def weak(w, p, absorb=0, span=34, deg=1, sigma=350, strict=False):
    m = mask(w, span, strict)
    # Fixed continuum-normalized rest EW in absorption at the galaxy velocity.
    u = np.array(
        [prof(w, p["vel"], p["sig"]), 1 - absorb * (1 + z) * prof(w, 0, sigma)]
        + [((rest - w) / span) ** i for i in range(1, deg + 1)]
    ).T
    x = u[m] * weights[m, None]
    a = y[m] * weights[m]
    v = np.linalg.inv(x.T @ x)
    b = v @ (x.T @ a)
    return dict(
        wave=w,
        EW=absorb,
        sigma=sigma,
        span=span,
        degree=deg,
        strict=strict,
        flux=b[0],
        err=np.sqrt(v[0, 0]),
        snr=b[0] / np.sqrt(v[0, 0]),
        chi2=np.sum((a - x @ b) ** 2),
        dof=len(a) - len(b),
        O3Hb=p["flux"] / b[0] if abs(w - 4862.683) < 1 and b[0] > 0 else np.nan,
    )


def optical():
    a = [
        oxygen(strict, span, deg)
        for strict in (False, True)
        for span, deg in [(58, 1), (58, 2), (48, 1), (72, 2)]
    ]
    a.extend(oxygen(False, 19, 1, i) for i in (1, 2))
    print(save("oxygen", a).round(4).to_string(index=False))
    p = a[0]
    b = [
        weak(4862.683, p, ew, sigma=sig)
        for sig in [350, 240, 500]
        for ew in (0, 1, 2, 3, 4, 5, 6)
    ]
    b.extend(
        weak(w, p, span=span, strict=st)
        for w in [3426.85, 3346.79, 3869.857, 4686.992]
        for st in [False, True]
        for span in (25, 35)
    )
    t = save("balmer_neon", b)
    print(
        t.iloc[[0, 1, 2, 3, 4, 5, 6, 21, 22, 23, 25, 29, 33]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    optical()
