"""Plot the red dot and the two lines that separate a black hole from a wind."""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from common import C, DEC, FWHM, GALAXY, RA, UNIT, WAVE, load, profile, sets
from images import PIXEL, cutouts

BG, FIELD, LIGHT = "#071a27", "#0b2536", "#f5f6ed"
MUTED, GOLD, MINT = "#b4cfd7", "#ffc26c", "#76e0cb"
STEP = 60


def color_image(half=1.2):
    """Blend the 1.5, 2.8 and 4.4 micron images around the dot and its companion."""
    images = cutouts()
    x0 = 96.1 - (GALAXY[0] - RA) * np.cos(np.radians(DEC)) * 3600 / PIXEL / 2
    y0 = 97.3 + (GALAXY[1] - DEC) * 3600 / PIXEL / 2
    n = int(half / PIXEL) + 2
    ix, iy = int(round(x0)), int(round(y0))
    layers = []
    for name, peak in (("F444W", 46), ("F277W", 30), ("F150W", 13)):
        image = images[name]
        stamp = image[iy - n : iy + n + 1, ix - n : ix + n + 1]
        sky = np.median(image[20:80, 60:130])
        y = np.clip((stamp - sky) / peak, 0, None)
        layers.append(np.clip(np.arcsinh(6 * y) / np.arcsinh(6), 0, 1))
    rgb = np.dstack(layers)
    base = np.array([int(FIELD[i : i + 2], 16) / 255 for i in (1, 3, 5)])
    extent = np.array([ix - n - 0.5, ix + n + 0.5, iy - n - 0.5, iy + n + 0.5])
    extent[:2] = (extent[:2] - x0) * PIXEL
    extent[2:] = (extent[2:] - y0) * PIXEL
    dot = (96.1 - x0) * PIXEL, (97.3 - y0) * PIXEL
    galaxy = (102.9 - x0) * PIXEL, (102.0 - y0) * PIXEL
    return base + (1 - base) * rgb, extent, dot, galaxy


def stack(region, line):
    """Average both exposure sets in steps of velocity around one line."""
    edges = np.arange(-5400, 5401, STEP)
    total, weight = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for source, zline in sets.items():
        wave, flux, error, _ = load(source)[region]
        v = (wave / (WAVE[line] * (1 + zline)) - 1) * C
        w = np.histogram(v, edges, weights=1 / error**2)[0]
        total += np.histogram(v, edges, weights=flux / error**2)[0]
        weight += w
    middle = (edges[1:] + edges[:-1]) / 2
    y = total / weight
    return middle, y - np.median(y[abs(middle) > 3800])


def curve(v, line, strength, t):
    """Average predicted shape of the fast gas in one line."""
    y = 0
    for source, zline in sets.items():
        q = t.loc[source]
        wave = WAVE[line] * (1 + zline) * (1 + v / C)
        y = y + profile(
            wave,
            line,
            zline,
            q["fast_shift_km_s"],
            q["fast_fwhm_km_s"] / FWHM,
            STEP / np.sqrt(12),
        ) * (strength[source] / UNIT / len(sets))
    return y


def chart(folder, output):
    t = pd.read_csv(folder / "lines.csv").pivot(
        index="source", columns="quantity", values="value"
    )
    wind = pd.read_csv(folder / "wind.csv").set_index("source")
    speed = pd.read_csv(folder / "power.csv").combined_fwhm_km_s[0]
    w, h = 1050, 790
    fig = plt.figure(figsize=(w / 100, h / 100), facecolor=BG)

    def label(
        x, y, s, size, color=LIGHT, ha="left", weight="normal", family="DejaVu Sans"
    ):
        fig.text(
            x / w,
            1 - y / h,
            s,
            fontsize=size,
            color=color,
            ha=ha,
            va="center",
            weight=weight,
            family=family,
        )

    def line(y):
        fig.add_artist(
            Line2D(
                [55 / w, 1 - 55 / w],
                [1 - y / h] * 2,
                transform=fig.transFigure,
                color="#355363",
                lw=0.9,
            )
        )

    def panel(x, y, width, height):
        ax = fig.add_axes(
            [x / w, 1 - (y + height) / h, width / w, height / h], facecolor=FIELD
        )
        ax.tick_params(colors=MUTED, labelsize=10, length=0, pad=6)
        for s in ax.spines.values():
            s.set_visible(False)
        return ax

    label(55, 39, "JWST    /    DECEMBER 2023", 11, MINT, weight="bold")
    label(w - 55, 39, "J061547.11−574507.38", 11, MUTED, "right", "bold")
    line(67)
    label(52, 115, "Fast hydrogen, no fast oxygen", 32, family="DejaVu Serif")
    label(
        55,
        165,
        f"Hydrogen near the red dot spans {speed:,.0f} km/s. A wind would show it in oxygen too.",
        15,
        MUTED,
    )

    rgb, extent, dot, galaxy = color_image()
    ax = panel(55, 238, 400, 400)
    ax.imshow(rgb, origin="lower", extent=extent, interpolation="bicubic")
    ax.set(xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), xticks=[], yticks=[])
    for (x, y), at, name in (
        (dot, (-0.98, -0.72), "Red dot"),
        (galaxy, (-0.02, 0.78), "Companion galaxy"),
    ):
        ax.annotate(
            name,
            (x, y),
            at,
            color=LIGHT,
            fontsize=12.5,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.9, shrinkB=11),
        )
    ax.plot([0.48, 0.98], [-0.9, -0.9], color=LIGHT, lw=1.6)
    ax.text(0.73, -0.83, "0.5″", color=LIGHT, fontsize=11, ha="center")
    label(55, 216, "Webb image", 13, weight="bold")
    label(455, 216, "1.5, 2.8 and 4.4 μm", 11, MUTED, "right")

    v = np.linspace(-3000, 3000, 1201)
    for region, name, title, y0 in (
        (0, "Ha", "Hydrogen, Hα", 238),
        (1, "O3", "Oxygen, [O III]", 464),
    ):
        x, y = stack(region, name)
        peak = y.max()
        ax = panel(520, y0, 475, 174)
        ax.axhline(0, color="#507383", lw=0.8)
        if name == "Ha":
            fast = curve(v, name, t.fast_Ha, t) / peak
            ax.fill_between(v, 0, fast, color=GOLD, alpha=0.3, lw=0)
            ax.plot(v, fast, color=GOLD, lw=2)
        else:
            expected = curve(v, name, wind.fast_OIII_if_wind, t) / peak
            ax.plot(v, expected, color=MINT, lw=2, ls=(0, (4, 2.5)))
        ax.step(x, y / peak, where="mid", color=LIGHT, lw=1.25)
        ax.set(xlim=(-2600, 2600), ylim=(-0.07, 0.5))
        ax.set_xticks([-2000, -1000, 0, 1000, 2000])
        ax.set_xticklabels(
            ["−2,000", "−1,000", "0", "1,000", "2,000"] if region else []
        )
        ax.set_yticks([])
        label(520, y0 - 22, title, 13, weight="bold")
    label(995, 216, "both exposure sets", 11, MUTED, "right")
    label(757, 677, "Speed relative to the galaxy (km/s)", 11, MUTED, "center")

    line(706)
    for x, color, style, description in (
        (55, LIGHT, "-", "Measured"),
        (222, GOLD, "-", "Fast hydrogen"),
        (430, MINT, (0, (3, 1.8)), "Oxygen expected from a wind"),
    ):
        fig.add_artist(
            Line2D(
                [x / w, (x + 28) / w],
                [1 - 747 / h] * 2,
                color=color,
                lw=2.2,
                ls=style,
                transform=fig.transFigure,
            )
        )
        label(x + 38, 747, description, 12.6)
    label(995, 747, "Central peaks cropped", 12.6, MUTED, "right")
    fig.savefig(output, dpi=190, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    chart(Path("res"), Path("J061547.png"))
