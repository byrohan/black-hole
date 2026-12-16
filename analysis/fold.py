"""Diagnostic Chandra spectral fits. All response files are public PROPOSAL calibrations. No mass inference."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
from functools import lru_cache
from scipy.optimize import minimize
from scipy.special import xlogy
from scipy.sparse import csr_matrix
from events import allgal, np, pd, res, raw, host, fits


def opacity(E):
    # Optical depth per 10^22 cm^-2. Morrison & McCammon 1983, Table 2. Continue last interval above 10 keV.
    cuts = [
        0.1,
        0.284,
        0.4,
        0.532,
        0.707,
        0.867,
        1.303,
        1.84,
        2.471,
        3.210,
        4.038,
        7.111,
        8.331,
    ]
    c = np.array(
        [
            [17.3, 608.1, -2150],
            [34.6, 267.9, -476.1],
            [78.1, 18.8, 4.3],
            [71.4, 66.8, -51.4],
            [95.5, 145.8, -61.1],
            [308.9, -380.6, 294],
            [120.6, 169.3, -47.7],
            [141.3, 146.8, -31.5],
            [202.7, 104.7, -17],
            [342.7, 18.7, 0],
            [352.2, 18.7, 0],
            [433.9, -2.4, 0.75],
            [629, 30.9, 0],
            [701.2, 25.2, 0],
        ]
    )[np.searchsorted(cuts, E, side="right")]
    return 0.01 * (c[..., 0] + E * (c[..., 1] + E * c[..., 2])) / E**3


@lru_cache(None)
def response(tag):
    a = fits.getdata(raw / f"{tag}.arf", 1)
    with fits.open(raw / f"{tag}.rmf") as f:
        m = f[1].data
        b = f[2].data
        assert np.allclose(m["ENERG_LO"], a["ENERG_LO"]) and np.all(
            b["CHANNEL"] == np.arange(len(b)) + 1
        )
        x = (m["ENERG_LO"] + m["ENERG_HI"]).astype(float) * 0.5
        dx = (m["ENERG_HI"] - m["ENERG_LO"]).astype(float)
        prob = np.zeros((len(b), len(x)))
        for j, t in enumerate(m):
            r = 0
            for o, l in zip(t["F_CHAN"][: t["N_GRP"]], t["N_CHAN"][: t["N_GRP"]]):
                prob[o - 1 : o - 1 + l, j] = t["MATRIX"][r : r + l]
                r += l
        det = (b["E_MIN"] + b["E_MAX"]).astype(float) * 0.5
        return x, dx, prob, a["SPECRESP"].astype(float), det


def profile(n, m, s, alpha):
    c = (1 + alpha) * s - alpha * (n + m)
    return np.maximum(
        1e-23,
        (np.sqrt(c * c + 4 * alpha * (1 + alpha) * m * s) - c)
        / (2 * alpha * (1 + alpha)),
    )


def cash(n, p):
    return 2 * (p - n + xlogy(n, n / np.maximum(p, 1e-25))).sum()


@lru_cache(None)
def read(name):
    return pd.read_csv(res / f"{name}_pi.csv.gz")


class Fit:
    def __init__(
        self,
        name,
        r=None,
        lo=0.8,
        hi=6.9,
        step=4,
        tag=None,
        mode="absorbed",
        data=None,
        ann=None,
        zabs=None,
    ):
        self.name = name
        self.mode = mode
        if r is None:
            r = 3
        if tag is None:
            tag = "aciss_2am_cy26"
        if ann is None:
            ann = (10, 25)
        self.r = r
        self.tag = tag
        self.lo = lo
        self.hi = hi
        self.step = step
        self.z = host(allgal[name])[1]
        self.line = 6.4 / (1 + self.z)
        self.zabs = self.z if zabs is None else zabs
        d = read(name) if data is None else data
        self.exposure = d.groupby("obsid").exposure.first().sum()
        on = d[d.r <= r]
        off = d[(d.r > ann[0]) & (d.r <= ann[1])]
        self.alpha = r * r / (ann[1] ** 2 - ann[0] ** 2)
        x, dx, prob, arf, det = response(tag)
        use = (det >= lo) & (det <= hi)

        def group(t):
            return np.add.reduceat(t[use], np.arange(0, use.sum(), step), axis=0)

        self.E = group(det) / group(np.ones(len(det)))
        self.n, self.m = [
            group(np.bincount(q.pi.to_numpy() - 1, minlength=len(det)).astype(float))
            for q in (on, off)
        ]
        self.x = x
        self.chan = group(prob)
        self.arf = arf
        self.dx = dx
        self.resp = csr_matrix(self.chan * (arf * dx * self.exposure * 1e-6)[None, :])
        self.abs = opacity(x * (1 + self.zabs))
        self.ln = np.log(x / 3.0)
        self.gal = np.ones_like(x)
        self.base = np.log(max(1, len(on)) / (self.resp @ np.ones(len(x))).sum())
        self.k = max(5, np.sqrt(self.n.sum()))

    def parameters(self):
        p = [self.base, 1.7]
        b = [(-9, 9), (-2.0, 4.0)]
        if self.mode == "smooth":
            p += [0.0]
            b += [(-4.0, 4.0)]
        if self.mode in ("absorbed", "leak"):
            p += [0.0]
            b += [(-10, 5)]
        if self.mode == "leak":
            p += [-3.8]
            b += [(-15, -1.2)]
        return p, b

    def model(self, p):
        ln = self.ln
        spec = np.exp(p[0] - ln * p[1]) * self.gal
        jac = [np.ones(len(self.x)), -ln]
        if self.mode == "smooth":
            spec *= np.exp(p[2] * ln**2)
            jac += [ln**2]
        elif self.mode in ("absorbed", "leak"):
            tau = np.exp(p[2]) * self.abs
            trans = np.exp(-tau)
            leak = np.exp(p[3]) if self.mode == "leak" else 0
            spec *= trans + leak
            jac += [-tau * trans / np.maximum(trans + leak, 1e-120)]
            if self.mode == "leak":
                jac += [leak / (trans + leak)]
        return spec, self.resp @ (spec[:, None] * np.array(jac).T)

    def lineprofile(self, e):
        j = np.searchsorted(self.x, e)
        w = (e - self.x[j - 1]) / (self.x[j] - self.x[j - 1])
        raw = self.chan[:, j - 1] * (1 - w) + self.chan[:, j] * w
        return raw

    def fit(self, energy=None, Y=None, M=None, warm=None):
        n = self.n if Y is None else Y
        m = self.m if M is None else M
        p, b = self.parameters()
        line = energy is not None
        if warm is not None:
            p = list(warm[: len(p)])
        if line:
            p += [0.5]
            b += [(0, 50)]
            v = self.lineprofile(energy) * self.k

        def fun(par, detail=False):
            spec, J = self.model(par)
            s = J[:, 0]
            if line:
                s = s + par[-1] * v
            h = profile(n, m, s, self.alpha)
            pred = s + self.alpha * h
            C = cash(n, pred) + cash(m, h)
            if detail:
                return C, s, h, spec
            g = 2 * (1 - n / np.maximum(pred, 1e-25))
            grad = g @ J
            if line:
                grad = np.r_[grad, g @ v]
            return C, grad

        sol = minimize(
            fun,
            p,
            method="L-BFGS-B",
            jac=True,
            bounds=b,
            options={"ftol": 1e-11, "gtol": 1e-6, "maxiter": 220},
        )
        C, s, h, spec = fun(sol.x, True)
        return sol.x, C, s, h, spec

    def test(self, energy=None):
        if energy is None:
            energy = self.line
        p, c, s, b, f = self.fit()
        q, c1, s1, b1, f1 = self.fit(energy, warm=p)
        area = np.interp(energy, self.x, self.arf) * self.exposure * 1e-6
        flux = q[-1] * self.k / area
        ew = flux / np.interp(energy, self.x, f1) * (1 + self.z)
        return dict(
            name=self.name,
            tag=self.tag,
            mode=self.mode,
            R=self.r,
            lo=self.lo,
            hi=self.hi,
            step=self.step,
            n=self.n.sum(),
            m=self.m.sum(),
            zabs=self.zabs,
            E=energy,
            C0=c,
            C1=c1,
            delta=c - c1,
            counts=q[-1] * self.k,
            ew_rest=ew,
            gamma=q[1],
            nh22=np.exp(q[2]) if self.mode in ("leak", "absorbed") else np.nan,
            leak=np.exp(q[3]) if self.mode == "leak" else 0,
        )
