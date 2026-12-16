# Three massive black hole candidates in Chandra and Webb observations

**We found two persistent X-ray sources aligned with the centers of distant galaxies, and a compact red source beside hydrogen with a velocity spread of 1,873 km/s.** At the distances measured for their galaxies, each X-ray source radiates more than 10⁴³ erg/s in a narrow X-ray band alone. The red source lies much farther away, and its light set out 1.1 billion years after the Big Bang. A massive black hole feeding on surrounding material is the leading explanation for each.

| Discovery | Observations | Signal | Comparison |
|---|---|---:|---:|
| [1. J094807](#discovery-1-j094807) | Chandra, 7 visits | **266** X-ray events | 3.38 expected from background |
| [2. J130505](#discovery-2-j130505) | Chandra, 2 visits | **163** X-ray events | 1.54 expected from background |
| [3. J061547](#discovery-3-j061547) | Webb, 2 exposure sets | Hydrogen line **1,873** km/s wide | 124–132 km/s in the slow gas |

For the first two, we counted 0.5–7 keV events at the optical galaxy positions in fixed 3″ circles. Hard X-rays (2–7 keV) supply 233 and 101 of them. For the third, we measured the full width at half maximum of the Hα line. [All nine Chandra observations](results/combined/visits.csv) · [Evidence](EVIDENCE.md) · [Results](results/) · [Reproduce the analyses](#reproduce-the-analyses)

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

## Discovery 3. J061547

**Webb recorded hydrogen with a velocity spread of 1,873 ± 183 km/s beside a compact red source, and no matching oxygen.** The source lies behind the galaxy cluster SPT-CL J0615−5746. Its light took 12.7 billion years to reach us.

Here's how J061547 stood out. We searched public Webb spectra for fast hydrogen and recovered 151 of the 227 objects in a [published census](https://arxiv.org/abs/2512.03281) of such black holes. **J061547 shows the same signature in both of its exposure sets and is absent from that census.** It is also absent from the seven other published samples we compared.

[![The red source and its companion galaxy in a Webb image, beside the hydrogen and oxygen lines. Hydrogen shows a broad base. Oxygen shows none.](assets/J061547.png)](assets/J061547.png)

*Webb image with north up and east left. The white lines average both exposure sets. The dashed line shows the oxygen that an ordinary wind would add.*

- **The fast gas shines in hydrogen.** A wind like the galaxy’s other gas would glow in oxygen too. The [measured oxygen](results/J061547/wind.csv) falls short of that prediction by 7.2σ and 8.6σ in the two exposure sets. Dense gas close to a black hole explains the difference.
- **It comes from the red source’s side.** In both exposure sets the fast hydrogen is [offset toward the red source](results/J061547/offsets.csv), by 0.21″ and 0.10″ from the slow hydrogen.
- **The source is compact.** Webb does not resolve it. The [fitted radius](results/J061547/sizes.csv) stays below 0.03″, about 600 light-years.
- **The line implies a massive black hole.** Standard relations give roughly [20 to 30 million solar masses](results/J061547/power.csv), with an [uncertainty of at least a factor of three](EVIDENCE.md#how-massive-is-the-black-hole).

[Read the evidence](EVIDENCE.md#discovery-3-j061547) · [Inspect both exposure sets](results/J061547/lines.csv) · [Check earlier identifications](EVIDENCE.md#earlier-records-of-j061547) · [View the galaxy](https://grizli-cutout.herokuapp.com/thumb?size=1.6&scl=2.5&asinh=True&filters=f444w-clear,f277w-clear,f150w-clear&rgb_scl=1.0,1.1,1.5&pl=2&coord=93.94620,-57.75201)

## What we established

**Both X-ray detections are secure, and the fast hydrogen appears in both Webb exposure sets.** The proposed discoveries are the links between these signals and active nuclei in three known galaxies. We found no earlier explicit identification of any of them as an active nucleus in the records checked. We welcome [independent checks and earlier references](https://github.com/byrohan/black-hole/issues).

Spectra establish the galaxy distances. The X-ray spectra leave room for a more distant source behind J094807 or a nearer source in the direction of J130505. The Webb spectra leave room for an unusual wind with almost no oxygen in J061547. All three objects remain massive black hole candidates. Establishing the host of each X-ray source is the decisive next test for the first two. A deeper spectrum of the red source alone is the decisive test for the third.

## Reproduce the analyses

The repository includes the nine Chandra event lists, two Webb spectra, optical and infrared measurements, survey queries, instrument responses, analysis code and reference tables. From the repository root with Python 3.13, run

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

Once the dependencies are installed, the analysis runs offline. It verifies [input checksums](data/sha256.txt), regenerates the three figures and checks [67 result tables](results/). Outputs and logs go to `build/`.

[Sky coordinates and identifiers](EVIDENCE.md#target-identifiers) · [Survey credits and data provenance](DATA.md) · [Code](analysis/)
