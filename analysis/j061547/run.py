"""Build the J061547 measurement and prior-identification tables in a clean directory."""

from pathlib import Path
from figure import chart
import brightness
import images
import lines
import position
import prior


def run():
    lines.models()
    lines.lines()
    position.offsets()
    images.photometry()
    brightness.compare()
    prior.main()
    chart(Path("res"), Path("J061547.png"))


if __name__ == "__main__":
    run()
