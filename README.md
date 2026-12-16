# Two massive black hole candidates in nine Chandra observations

**We found two persistent X-ray sources aligned with the centers of distant galaxies.** At the distances measured for those galaxies, each source radiates more than 10⁴³ erg/s in a narrow X-ray band alone. A massive black hole feeding on surrounding material is the leading explanation for each.

| Discovery | Chandra visits | X-ray events | Expected background | Hard X-ray events |
|---|---:|---:|---:|---:|
| [1. J094807](#discovery-1-j094807) | 7 | **266** | 3.38 | 233 |
| [2. J130505](#discovery-2-j130505) | 2 | **163** | 1.54 | 101 |

We counted events at the optical galaxy positions in fixed 3″ circles. Hard X-rays (2–7 keV) are included in the totals (0.5–7 keV). [All nine observations](results/combined/visits.csv) · [Evidence](EVIDENCE.md) · [Results](results/) · [Reproduce both analyses](#reproduce-both-analyses)

## Discovery 1. J094807

**Seven times in 73 days, Chandra saw a compact source of hard X-rays at the apparent center of the brightest galaxy in cluster WH J094808.0−011655.** Light from the galaxy took 5.74 billion years to reach us.

Here's how J094807 stood out. Of 132 bright, recurring X-ray peaks in our search, 19 had a Sloan spectrum within one arcsecond. Sloan classified 18 as quasars. **J094807 was the only one classified as a galaxy.** Its visible light comes largely from stars. The X-rays reveal a much more powerful source at the same position.

[![Seven Chandra event maps of J094807 and their combined map. The visits recorded 76, 22, 25, 49, 29, 29 and 36 events.](assets/J094807.png)](assets/J094807.png)

*Each mark is one measured event. Every circle covers the same patch of sky, with north up and east left. The last circle overlays the seven visits. Exposure times varied from 11.92 to 25.74 kiloseconds.*

- **The position agrees with the galaxy’s nucleus.** We used 15 other sources to align the X-ray and optical images. The fitted centers are [0.19 arcseconds apart](results/J094807/alignment.csv).
- **The signal is unusually hard.** Chandra recorded [233 hard X-ray events](results/J094807/rings.csv) against 2.28 expected from the surrounding sky. The cluster gas models we tested predict softer emission.
- **Ordinary stellar binaries fall far short.** At the galaxy’s redshift, the measured 2–4.7 keV flux implies [3.50 × 10⁴³ erg/s](results/J094807/energy.csv). That is **71 times** the wider-band power predicted by a [stellar model that assigns all the nearby radio emission to star formation](EVIDENCE.md#could-stars-supply-the-power).

[Read the evidence](EVIDENCE.md#discovery-1-j094807) · [Inspect the seven visits](results/J094807/epochs.csv) · [Check earlier identifications](EVIDENCE.md#what-was-already-known) · [View the galaxy](https://www.legacysurvey.org/viewer?ra=147.03314119&dec=-1.28184115&layer=ls-dr10&zoom=16)

## Discovery 2. J130505

**Chandra recorded 163 events where the local sky predicts 1.54.** The source appeared on consecutive days in June 2025 while the telescope was observing the nearby spiral NGC 4951. It lines up with a much more distant galaxy whose light traveled 5.9 billion years to reach us.

[![The NGC 4951 field, the distant galaxy and the individual X-ray events on June 23 and 24. The circles contain 69 and 94 events.](assets/J130505.png)](assets/J130505.png)

*Optical images from [Legacy Surveys / D. Lang (Perimeter Institute)](https://www.legacysurvey.org/acknowledgment/). Each gold dot in the lower panels marks a Chandra event.*

- **Both visits point to the distant galaxy.** The [alignment tests](results/fp_methods.csv) place the X-ray peaks within 0.7″ of its center.
- **The source lies well outside the foreground spiral’s visible disk.** It is [2.39 times the optical radius](results/fp_geometry.csv) of NGC 4951 in that direction.
- **The inferred power is exceptional.** At the distant galaxy’s redshift, the measured band gives [3.68 × 10⁴³ erg/s](results/J130505_counts.csv), **103 times** the wider-band prediction for the galaxy’s population of stellar X-ray binaries.

[Read the evidence](EVIDENCE.md#discovery-2-j130505) · [Inspect both visits](results/fp_events.csv) · [Read the methods](METHODS.md) · [View the galaxy](https://www.legacysurvey.org/viewer?ra=196.27388324&dec=-6.44044314&layer=ls-dr10&zoom=16)

## What we established

**Both X-ray detections are secure.** The proposed discoveries are the links between these sources and active nuclei in two known galaxies. We found no earlier explicit identification of either galaxy as an active nucleus in the records checked. We welcome [independent checks and earlier references](https://github.com/byrohan/black-hole/issues).

Optical spectra establish the galaxy distances. The X-ray spectra leave room for a more distant source behind J094807 or a nearer source in the direction of J130505. Both objects remain massive black hole candidates. Establishing the host of each X-ray source is the decisive next test.

## Reproduce both analyses

The repository includes the nine Chandra event lists, optical measurements, survey queries, instrument responses, analysis code and reference tables. From the repository root with Python 3.13, run

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

Once the dependencies are installed, the analysis runs offline. It verifies [input checksums](data/sha256.txt), regenerates both figures and checks [54 result tables](results/). Outputs and logs go to `build/`.

[Sky coordinates and identifiers](EVIDENCE.md#target-identifiers) · [Survey credits and data provenance](DATA.md) · [Code](analysis/)
