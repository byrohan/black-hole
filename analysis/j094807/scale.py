from fold import *


def scale():
    # Compare the hard-band energy-sum estimate to forward folding. Integrate the absorbed model only.
    out = []
    for opts in [
        {},
        {"mode": "smooth"},
        {"mode": "leak"},
        {"mode": "plain"},
        {"lo": 1.4},
        {"step": 7},
        {"tag": "aciss_aimpt_cy26"},
        {"r": 2.0},
        {"r": 4.5},
        {"zabs": 0},
    ]:
        f = Fit("J094807", **opts)
        p, c, s, h, d = f.fit()
        x = f.x
        step = np.clip(
            np.minimum(x + f.dx / 2, 4.7) - np.maximum(x - f.dx / 2, 2.0), 0, f.dx
        )
        flux = np.sum(step * x * d) * 1e-6 * 1.602176634e-9
        lum = flux * 4 * np.pi * Planck18.luminosity_distance(z).to_value("cm") ** 2
        out.append(
            dict(options=str(opts), n=f.n.sum(), cash=c, slope=p[1], flux=flux, lum=lum)
        )
    print(save("folded", out).round({"cash": 2, "slope": 3}).to_string(index=False))


if __name__ == "__main__":
    scale()
