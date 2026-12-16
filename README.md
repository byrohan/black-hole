# J130505 · A massive black hole candidate

**Chandra recorded 163 X-ray events where the local background predicts 1.54.** The signal appears in two observations, just a day apart, at the position of a galaxy whose light traveled 5.9 billion years to reach us.

Chandra was pointed at the nearby spiral NGC 4951. The striking source in this analysis is a separate object, **J130505.73−062625.60**, well outside the spiral’s visible disk.

At the distant galaxy’s redshift, the X-rays in a single band carry **103 times the power expected from the galaxy’s entire population of stellar X-ray binaries** across a wider band. A feeding massive black hole is the leading explanation if the galaxy hosts the source.

[![The field around NGC 4951, the distant optical galaxy, and individual X-ray events on 23 and 24 June 2025. The two apertures contain 69 and 94 events.](assets/J130505.png)](assets/J130505.png)

*Optical images from [Legacy Surveys / D. Lang (Perimeter Institute)](https://www.legacysurvey.org/acknowledgment/). Each gold dot in the lower panels is a Chandra event. The three lower panels show the same patch of sky at the same scale.*

## The evidence

| Chandra observation | Exposure | X-ray events | Expected background |
|---|---:|---:|---:|
| [29667 · 23 June 2025](https://doi.org/10.25574/29667) | 22.42 ks | 69 | 0.69 |
| [30975 · 24 June 2025](https://doi.org/10.25574/30975) | 27.71 ks | 94 | 0.86 |
| **Combined** | **50.13 ks** | **163** | **1.54** |

The counts cover 0.5–7 keV within 3 arcseconds of the galaxy. Totals use unrounded values. [Inspect the event counts](results/fp_events.csv).

- **The position holds up.** Different ways of aligning the two fields put the X-ray peaks within 0.7 arcseconds of the galaxy’s center. The next closest object in the optical catalog lies 3.89 arcseconds away. [Position tests](results/fp_methods.csv)
- **The foreground spiral is a poor match.** The source lies 2.39 times as far from NGC 4951’s center as the measured optical disk extends in that direction. [Disk geometry](results/fp_geometry.csv)
- **A second reduction agrees.** Measuring the [LEMUR image](https://lemur-archive.lemur-xray.workers.dev/cluster?name=NGC4951) gives 165 counts against 1.32 expected. This checks the processing of the same two visits. [Image measurements](results/fp_lemur.csv)

## What the identification adds

The galaxy and the Chandra images were already public. This analysis connects a bright X-ray source in the field to a specific DESI galaxy and makes the case for an active nucleus. I found no earlier identification of this galaxy as an active nucleus in the records checked.

**The galaxy’s distance is measured. The X-ray source’s distance is the open question.** A source in the foreground could line up with the galaxy by chance. A deeper observation centered on J130505 could sharpen the position and test for an X-ray spectral line at the galaxy’s redshift.

[Read the analysis](METHODS.md) · [View the sky position](https://www.legacysurvey.org/viewer?ra=196.27388324&dec=-6.44044314&layer=ls-dr10&zoom=16) · [Download the figure](assets/J130505.png) · [Report an independent check or earlier identification](https://github.com/byrohan/black-hole/issues)

## Reproduce the result

The repository includes the two Chandra event files, optical measurements, calibration files, code and reference tables. With Python 3.13, run the following from the repository root.

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The analysis runs offline once the dependencies are installed. It checks input hashes, repeats the measurements, compares [14 result tables](results/) and writes the regenerated figure, tables and log to `build/`.

| Target | Value |
|---|---|
| DESI DR1 target ID | `39627631217349126` |
| Sky coordinates, ICRS | 196.27388324°, −6.44044314° |
| Optical redshift | 0.595881 ± 0.000134 |
| Analysis date | 15 December 2026 |

Independent archival research. [Survey credits, data licenses and provenance](DATA.md).
