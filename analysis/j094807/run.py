"""Build the J094807 measurement and prior-identification tables in a clean directory."""

import align
import cluster
from pathlib import Path
from figure import chart
import earlier
import energy
import fit
import identifications
import neon
import optical
import radio
import scale
import sky
import survey
import xray


def run():
    survey.screen()
    sky.test()
    full = xray.extract()
    align.align(full)
    optical.optical()
    neon.neon()
    energy.energy()
    fit.test()
    scale.scale()
    radio.radio()
    cluster.gas()
    cluster.meerkat()
    chart(Path("res"), Path("J094807.png"))
    identifications.main()
    earlier.compare(earlier.check())


if __name__ == "__main__":
    run()
