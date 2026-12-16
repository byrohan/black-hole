"""Static scientific figure from Legacy Surveys FITS data and Chandra event coordinates."""

import matplotlib

matplotlib.use("Agg")
from astrometry import k, oids, center, sga, raw, res, WCS, fits, np, pd, SkyCoord
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import gaussian_filter

bg = "#071a27"
light = "#f5f6ed"
sub = "#aac5cd"
amber = "#ffc26c"
aqua = "#76e0cb"
field = "#0b2232"
cm = LinearSegmentedColormap.from_list(
    "field", [field, "#254558", "#75999e", "#d6ded2", "#fff4dd"]
)


def chart():
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    f = plt.figure(figsize=(10, 11.5), facecolor=bg)

    def label(x, y, t, sz=12, c=light, w="normal", face="DejaVu Sans", ha="left"):
        f.text(
            x / 1000,
            1 - y / 1150,
            t,
            color=c,
            weight=w,
            fontsize=sz,
            family=face,
            ha=ha,
        )

    def rule(y):
        f.add_artist(
            Line2D(
                [0.06, 0.94],
                [1 - y / 1150] * 2,
                c="#36515f",
                lw=0.85,
                transform=f.transFigure,
            )
        )

    def box(x, y, s):
        a = f.add_axes(
            [x / 1000, 1 - (s + y) / 1150, s / 1000, s / 1150], facecolor=field
        )
        a.set_aspect("equal")
        a.set(xticks=[], yticks=[])
        for sp in a.spines.values():
            sp.set_visible(False)
        return a

    label(60, 48, "CHANDRA    /    TWO OBSERVATIONS", 11, aqua, "bold")
    label(940, 48, "J130505.73−062625.60", 11, sub, "bold", ha="right")
    rule(69)
    label(56, 132, "A massive black hole candidate", 35, light, face="DejaVu Serif")
    label(
        59,
        181,
        "Two X-ray detections line up with a galaxy whose light traveled 5.9 billion years.",
        14.2,
        sub,
    )
    # Field coordinates in actual FITS pixels. The SGA ellipse is projected at the correct angular scale.
    im, h = fits.getdata(raw / "fp_field.fits", header=True)
    w = WCS(h, naxis=2)
    g = SkyCoord(sga.ra, sga.dec, unit="deg")
    x, y = w.world_to_pixel(g)
    xt, yt = w.world_to_pixel(center)
    a = box(60, 218, 415)
    a.imshow(
        np.arcsinh(np.maximum(0, gaussian_filter(im, 0.56)) / 0.004),
        vmin=0,
        vmax=5.9,
        origin="lower",
        cmap=cm,
        interpolation="bilinear",
    )
    a.add_patch(
        Ellipse(
            (x, y),
            sga.d26 * 60 / 0.8,
            sga.d26 * 60 * sga.ba / 0.8,
            angle=90 - sga.pa,
            fill=False,
            ec=aqua,
            lw=1.35,
            ls=(0, (4, 3)),
        )
    )
    a.add_patch(Circle((xt, yt), 16, fill=False, ec=amber, lw=1.9))
    a.plot([xt - 16, xt - 39, xt - 73], [yt, yt + 22, yt + 22], lw=1.4, c=amber)
    a.text(
        xt - 81,
        yt + 22,
        "J130505",
        ha="right",
        color=amber,
        weight="bold",
        va="center",
        size=11.7,
    )
    a.text(x, y - 141, "NGC 4951", ha="center", color=aqua, size=12, weight="bold")
    a.plot([22, 97], [34, 34], lw=2, c=light)
    a.text(105, 33, "1′", color=light, size=10, va="center")
    a.set(xlim=(-0.5, 511.5), ylim=(-0.5, 511.5))
    label(518, 245, "WHAT CHANDRA RECORDED", 11, aqua, "bold")
    label(514, 317, "163", 45, amber, face="DejaVu Serif")
    label(518, 354, "X-ray events in the circles below", 13.4, light, "bold")
    label(518, 388, "About 1.5 were expected from background.", 12.1, sub)
    label(518, 453, "WHICH GALAXY?", 11, aqua, "bold")
    label(518, 495, "The source lies well outside the visible", 13.3)
    label(518, 526, "disk of nearby NGC 4951. If it belongs", 13.3)
    label(518, 557, "to the distant galaxy, it shines around", 13.3)
    label(518, 588, "100 times brighter in X-rays than its", 13.3)
    label(518, 619, "stellar binaries are expected to shine.", 13.3)
    label(60, 660, "Dashed ellipse marks the optical disk of NGC 4951.", 10.3, sub)
    d = pd.read_csv(res / "fp_points.csv")
    for j, (left, lab) in enumerate(
        [(60, "Distant galaxy"), (359, "23 June 2025"), (658, "24 June 2025")]
    ):
        label(left, 717, lab, 13, light, "bold")
        a = box(left, 736, 282)
        if j == 0:
            im, h = fits.getdata(raw / f"ls{k}.fits", header=True)
            im = gaussian_filter(im[-1].astype(float), 0.76)
            a.imshow(
                np.arcsinh(np.maximum(0, im) / 0.012),
                cmap=cm,
                origin="lower",
                extent=np.array([-60, 60, -60, 60]) * 0.262,
                vmin=0,
                vmax=3.92,
                interpolation="bilinear",
            )
            desc = "Optical light  ·  z band"
        else:
            v = d[d.obsid == oids[j - 1]]
            ct = (np.hypot(v.west, v.north) <= 3).sum()
            assert ct == [69, 94][j - 1]
            a.scatter(v.west, v.north, s=10, color=amber, alpha=0.88, linewidth=0)
            desc = str(ct) + " X-ray events inside"
        a.add_patch(Circle((0, 0), 3, fill=False, ec=aqua, lw=1.3))
        a.set(xlim=(-7, 7), ylim=(-7, 7))
        a.plot([-6, -4], [-5.9, -5.9], color=light, lw=1.6)
        a.text(-3.65, -5.9, "2″", color=light, va="center", size=9.8)
        label(left, 1045, desc, 11.6, sub)
    rule(1067)
    label(
        60,
        1100,
        "The next test is whether the X-rays share the galaxy’s distance.",
        13,
        light,
        "bold",
    )
    label(
        60,
        1131,
        "Chandra 29667 & 30975    •    DESI DR1    •    Legacy Surveys / D. Lang (Perimeter Institute)    •    SGA-2020    •    15 Dec 2026",
        9.45,
        aqua,
    )
    f.savefig("J130505-Candidate.png", facecolor=bg, dpi=190)
    plt.close(f)
