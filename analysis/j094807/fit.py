from fold import *


def test():
    a = []
    for options in (
        {},
        {"mode": "smooth"},
        {"mode": "leak"},
        {"lo": 1.4},
        {"step": 7},
        {"step": 12},
        {"tag": "aciss_aimpt_cy26"},
        {"r": 2},
        {"r": 4.5},
        {"zabs": 0},
    ):
        f = Fit("J094807", **options)
        p, c, s, h, d = f.fit()
        l, c1, *_ = f.fit(f.line, warm=p)
        a.append(
            dict(
                options=str(options),
                counts=f.n.sum(),
                nchan=len(s),
                C0=c,
                C1=c1,
                dC=c - c1,
                slope=p[1],
                NH22=np.exp(p[2]) if f.mode != "smooth" else np.nan,
                extra=l[-1] * f.k * f.lineprofile(f.line).sum(),
                line=f.line,
            )
        )
    print(save("fit", a).round(3).to_string(index=False))


if __name__ == "__main__":
    test()
