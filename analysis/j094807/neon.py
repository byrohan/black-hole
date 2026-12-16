from optical import *


def neon():
    p = oxygen(False, 58, 1)
    u = []
    a = 3426.85
    b = 3346.79
    for span, deg in [(25, 1), (35, 1), (25, 2), (35, 2), (45, 2), (18, 1)]:
        # Both wavelengths are shifted together. Neighbouring trials overlap. Their frequency is descriptive.
        for off in np.arange(-310, 311):
            x, v = [weak(w + off, p, span=span, deg=deg) for w in [a, b]]
            f1, f2 = x["flux"], v["flux"]
            e1, e2 = x["err"], v["err"]
            r = 2.7
            e = 1 / np.sqrt(e1**-2 + (r * e2) ** -2)
            joint = (f1 / e1**2 + f2 / (r * e2**2)) * e
            u.append(
                dict(
                    off=off,
                    span=span,
                    deg=deg,
                    f1=f1,
                    e1=e1,
                    f2=f2,
                    e2=e2,
                    main=f1 / e1,
                    joint=joint,
                    ok=(x["dof"] > 1.5 * span) & (v["dof"] > 1.5 * span),
                )
            )
    t = save("neon_positions", u)
    out = []
    for (s, d), h in t.groupby(["span", "deg"]):
        y = h.query("off==0").iloc[0]
        g = h[(abs(h.off) > 12) & (abs(abs(h.off) - 80) > 12) & h.ok]
        out.append(
            dict(
                span=s,
                deg=d,
                n=len(g),
                f1=y.f1,
                e1=y.e1,
                f2=y.f2,
                e2=y.e2,
                main=y.main,
                joint=y.joint,
                better=(g.main >= y.main).sum(),
                both=(g.joint >= y.joint).sum(),
                q95=np.quantile(g.main, 0.95),
            )
        )
    print(save("neon", out).round(3).to_string(index=False))


if __name__ == "__main__":
    neon()
