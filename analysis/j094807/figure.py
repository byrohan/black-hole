"""Plot Chandra events relative to the optical galaxy in a fixed sky aperture."""

import calendar
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import pandas as pd

BG, FIELD, LIGHT = "#071a27", "#0b2536", "#f5f6ed"
MUTED, GOLD, MINT = "#b4cfd7", "#ffc26c", "#76e0cb"


def chart(folder, output):
    visits = pd.read_csv(folder / "epochs.csv").sort_values("date")
    events = pd.read_csv(folder / "events.csv").query("r <= 3")
    assert len(visits) == 7
    assert len(events) == visits.on.sum()
    assert (events.keV >= 2).sum() == visits.hard.sum()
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

    label(55, 39, "CHANDRA    /    MARCH–MAY 2024", 11, MINT, weight="bold")
    label(w - 55, 39, "J094807.95−011654.63", 11, MUTED, "right", "bold")
    line(67)
    label(52, 115, "Seven visits, one X-ray source", 32, family="DejaVu Serif")
    label(
        55,
        165,
        f"Chandra recorded {len(events)} events where the local sky predicts {visits.bg.sum():.2f}.",
        16,
        MUTED,
    )
    size = 201
    for i in range(8):
        total = i == 7
        if total:
            points = events
            day = "All seven"
        else:
            v = visits.iloc[i]
            dt = pd.Timestamp(v.date)
            day = f"{dt.day} {calendar.month_abbr[dt.month]}"
            points = events[events.obsid == v.obsid]
            assert len(points) == v.on
        x = 165 + 240 * (i % 4)
        y = 303 + 245 * (i // 4)
        ax = fig.add_axes(
            [(x - size / 2) / w, 1 - (y + size / 2) / h, size / w, size / h]
        )
        ax.set(xlim=(3.22, -3.22), ylim=(-3.22, 3.22), aspect="equal")
        ax.axis("off")
        ax.add_patch(
            Circle(
                (0, 0),
                3,
                facecolor=FIELD,
                edgecolor=MINT if total else "#507383",
                lw=1.35 if total else 1.0,
            )
        )
        for hard, color, mark in [(True, GOLD, "o"), (False, MINT, "D")]:
            subset = points[(points.keV >= 2) == hard]
            ax.scatter(
                subset.east,
                subset.north,
                marker=mark,
                s=14 if total else 22,
                c=color,
                alpha=0.78 if total else 0.97,
                edgecolors="none",
            )
        label(
            x,
            y + 119,
            f"{day}  ·  {len(points)}",
            13,
            MINT if total else LIGHT,
            "center",
            "bold",
        )
    line(706)
    for x, color, marker, description in [
        (63, GOLD, "o", f"{visits.hard.sum()} hard X-rays  (2–7 keV)"),
        (
            445,
            MINT,
            "D",
            f"{len(events)-visits.hard.sum()} soft X-rays  (0.5 to <2 keV)",
        ),
    ]:
        fig.add_artist(
            Line2D(
                [x / w],
                [1 - 747 / h],
                color=color,
                marker=marker,
                markersize=8,
                transform=fig.transFigure,
                linestyle="none",
            )
        )
        label(x + 18, 747, description, 12.6)
    label(995, 747, "3″ radius", 12.6, MUTED, "right")
    fig.savefig(output, dpi=190, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    chart(Path("res"), Path("J094807.png"))
