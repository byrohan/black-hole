"""Put the two sets of Chandra aperture measurements on a common footing."""

import pandas as pd
import numpy as np


def combine(first, second, out):
    """Use each galaxy as the aperture center. Count each observation once."""
    epochs = pd.read_csv(first / "epochs.csv").rename(columns={"exp": "exposure"})
    epochs["date"] = epochs.date.str[:10]
    old = pd.read_csv(second / "fp_events.csv")
    counts = pd.read_csv(second / "J130505_counts.csv").query(
        "rad == 3 and inner == 10 and outer == 25"
    )
    dates = counts.query("lo == 0.5 and hi == 7 and obs != 'all'").copy()
    dates["obsid"] = dates.obs.astype(int)
    old = old.merge(dates[["obsid", "day"]], on="obsid", validate="1:1", how="left")
    old = old.rename(columns={"day": "date"})
    assert old.date.notna().all()
    cols = ["obsid", "date", "exposure", "on", "off", "bg", "hard"]
    names = ["J094807", "J130505"]
    visits = pd.concat(
        [
            t[cols].assign(target=name)
            for t, name in zip([epochs, old], names, strict=True)
        ],
        ignore_index=True,
    )
    assert visits.obsid.is_unique and len(visits) == 9
    np.testing.assert_allclose(visits.bg, visits.off * 9 / (25**2 - 10**2))
    visits = visits[["target"] + cols].rename(
        columns={
            "exposure": "exposure_s",
            "on": "events",
            "off": "annulus_events",
            "bg": "expected_background",
            "hard": "hard_events",
        }
    )
    visits = visits.sort_values(["target", "date"])
    out.mkdir(exist_ok=True)
    visits.to_csv(out / "visits.csv", index=False)
    totals = visits.groupby("target", sort=False).agg(
        visits=("obsid", "size"),
        exposure_s=("exposure_s", "sum"),
        events=("events", "sum"),
        expected_background=("expected_background", "sum"),
        hard_events=("hard_events", "sum"),
    )
    first_band = pd.read_csv(first / "energy.csv").query(
        "lo == 2 and hi == 4.7 and tag == 'aciss_2am_cy26'"
    )
    second_band = counts.query("obs == 'all' and lo == 2 and hi == 4.7")
    totals["events_2_4p7_keV"] = [first_band.n.item(), second_band.on.item()]
    totals["background_2_4p7_keV"] = [first_band.b.item(), second_band.bg.item()]
    totals["luminosity_if_host_erg_s_2_4p7_keV_observed"] = [
        first_band.lum.item(),
        second_band.L.item(),
    ]
    totals.to_csv(out / "summary.csv")
    print(
        totals[["visits", "events", "expected_background", "hard_events"]].to_string()
    )
