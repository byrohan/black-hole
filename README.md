# Three massive black hole candidates in Chandra and Webb observations

**We found strong evidence for three massive black holes feeding on surrounding gas.** Chandra detected powerful X-rays at the apparent centers of two distant galaxies. Webb recorded an unusually broad hydrogen line near a compact red source when the universe was just **1.1 billion years old**.

| Discovery | What the telescope recorded | What makes it stand out |
|---|---|---|
| [1. J094807](#discovery-1-j094807) | Chandra detected **266 X-ray events** in seven visits | The local background predicts 3.38 |
| [2. J130505](#discovery-2-j130505) | Chandra detected **163 X-ray events** in two visits | The local background predicts 1.54 |
| [3. J061547](#discovery-3-j061547) | Webb measured a hydrogen line **1,873 km/s** wide | The broad component is about 15 times as wide as the narrow one |

[Explore the evidence](EVIDENCE.md) · [Inspect the measurements](results/) · [Reproduce all three analyses](#reproduce-the-analyses)

## Discovery 1. J094807

**Chandra saw J094807 on all seven visits over 73 days.** Its X-rays line up with the center of the brightest galaxy in cluster WH J094808.0−011655. The galaxy’s light traveled 5.74 billion years to reach us.

Of 132 recurring X-ray peaks in our search, [19 had a Sloan spectrum within one arcsecond](results/J094807/short.csv). Sloan classified 18 as quasars. **J094807 was the only one classified as a galaxy.** Stars dominate its visible light, but a compact source dominates the X-rays.

[![Seven Chandra event maps of J094807 and their combined map. The visits recorded 76, 22, 25, 49, 29, 29 and 36 events.](assets/J094807.png)](assets/J094807.png)

*Each mark is one measured event. Every circle covers the same patch of sky, with north up and east left. The last circle overlays the seven visits. Exposure times varied from 11.92 to 25.74 kiloseconds.*

- **The position matches the nucleus.** We aligned the X-ray and optical images using 15 other sources. The fitted centers are just [0.19 arcseconds apart](results/J094807/alignment.csv).
- **High-energy X-rays dominate.** Chandra recorded [233 of the 266 events](results/J094807/rings.csv) in the 2–7 keV band, where the local background predicts 2.28. The [cluster gas models](results/J094807/thermal.csv) predict much softer emission.
- **Stellar binaries fall far short.** At the galaxy’s distance, the source radiates [3.50 × 10⁴³ erg/s](results/J094807/energy.csv) in the observed 2–4.7 keV band alone. That is **71 times** the wider-band power predicted by a [model that assigns all the nearby radio emission to star formation](EVIDENCE.md#could-stars-supply-the-power).

[Read the evidence](EVIDENCE.md#discovery-1-j094807) · [Inspect the seven visits](results/J094807/epochs.csv) · [Check earlier identifications](EVIDENCE.md#what-was-already-known) · [View the galaxy](https://www.legacysurvey.org/viewer?ra=147.03314119&dec=-1.28184115&layer=ls-dr10&zoom=16)

## Discovery 2. J130505

**Chandra recorded 163 events where the local sky predicts 1.54.** While observing the nearby spiral NGC 4951 on consecutive days in June 2025, Chandra detected a separate source aligned with a galaxy whose light traveled 5.9 billion years to reach us.

[![The NGC 4951 field, the distant galaxy and the individual X-ray events on June 23 and 24. The circles contain 69 and 94 events.](assets/J130505.png)](assets/J130505.png)

*Optical images from [Legacy Surveys / D. Lang (Perimeter Institute)](https://www.legacysurvey.org/acknowledgment/). Each gold dot in the lower panels marks a Chandra event.*

- **Both visits point to the distant galaxy.** The [alignment tests](results/fp_methods.csv) place the X-ray peaks within 0.7″ of its center.
- **The source lies far outside the spiral’s disk.** Its distance from the center of NGC 4951 is [2.39 times the disk’s optical radius](results/fp_geometry.csv) in that direction.
- **The inferred power is exceptional.** At the distant galaxy’s redshift, the source radiates [3.68 × 10⁴³ erg/s](results/J130505_counts.csv) in the observed 2–4.7 keV band, **103 times** the [wider-band prediction for stellar X-ray binaries](METHODS.md#3-why-the-power-matters).

[Read the evidence](EVIDENCE.md#discovery-2-j130505) · [Inspect both visits](results/fp_events.csv) · [Read the methods](METHODS.md) · [View the galaxy](https://www.legacysurvey.org/viewer?ra=196.27388324&dec=-6.44044314&layer=ls-dr10&zoom=16)

## Discovery 3. J061547

**Webb detected a broad hydrogen line twice, and both measurements point toward the same compact red source.** Its light traveled 12.7 billion years to reach us. The source lies beside a small blue galaxy behind the cluster SPT-CL J0615−5746.

The hydrogen line, Hα, has two components. At half its peak intensity, the broad component spans [**1,873 ± 183 km/s**](results/J061547/power.csv). The narrow component spans just [124–132 km/s](results/J061547/lines.csv). The oxygen line shows no comparably strong broad component. That combination points to dense, fast-moving gas near a massive black hole.

[![The red source and its companion galaxy in a Webb image, beside the hydrogen and oxygen lines. Hydrogen shows a broad base. Oxygen shows none.](assets/J061547.png)](assets/J061547.png)

*Webb image with north up and east left. The white curves average the two exposure sets. The dashed curve shows the oxygen emission expected from a wind with the same line ratio as the slower gas.*

- **Webb detected the broad component in both exposure sets** at [7.8σ and 9.3σ](results/J061547/power.csv).
- **The oxygen test challenges a wind explanation.** The [measured broad oxygen emission](results/J061547/wind.csv) falls short of the prediction for that wind by 7.2σ and 8.6σ.
- **Both offsets point toward the red source.** The fast hydrogen is [0.21″ and 0.10″ closer along the slit](results/J061547/offsets.csv) than the slow hydrogen.
- **The estimated mass is 19–33 million Suns.** The [two calibrations](EVIDENCE.md#how-massive-is-the-black-hole) use the line width and luminosity. They carry roughly a factor of three in scatter, and these estimates precede any correction for gravitational lensing.

[Read the evidence](EVIDENCE.md#discovery-3-j061547) · [Inspect both exposure sets](results/J061547/lines.csv) · [Check earlier identifications](EVIDENCE.md#earlier-records-of-j061547) · [View the galaxy](https://grizli-cutout.herokuapp.com/thumb?size=1.6&scl=2.5&asinh=True&filters=f444w-clear,f277w-clear,f150w-clear&rgb_scl=1.0,1.1,1.5&pl=2&coord=93.94620,-57.75201)

## What we established

**The detections repeat across all nine Chandra visits and both Webb exposure sets.** The strongest explanation for each source is a feeding massive black hole. We found no earlier explicit identification of an active nucleus at any of the three positions in the records we checked.

For the two Chandra candidates, measuring the distance to the X-ray emission would test whether it comes from the galaxies we identified. For J061547, a spectrum isolating the red source from its companion would test whether an unusual wind can explain the broad hydrogen line.

[Chandra observations](results/combined/visits.csv) · [Webb measurements](results/J061547/) · [Share an independent check or earlier reference](https://github.com/byrohan/black-hole/issues)

## Other findings

We identified **two neutron star candidates**, J1920+0418 and J2218+4737, in [LOFAR radio data](https://www.lofar-surveys.org/dr3.html). J2218 showed circular polarization on all four visits. Neither source has a confirmed pulse period. We also identified **17 galaxy candidates** in [Webb images](https://www.stsci.edu/jwst-program-info/program/?program=7034), including G5, G7 and G11, which [Hubble recorded 27 years earlier](https://esdcdoi.esac.esa.int/doi/html/data/astronomy/hst/6554.html).

## Reproduce the analyses

The repository includes the nine Chandra event lists, two Webb spectra, optical and infrared measurements, survey queries, instrument responses, analysis code and reference tables. From the repository root with Python 3.13, run

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

Once the dependencies are installed, the analysis runs offline. It verifies [300 input checksums](data/sha256.txt), regenerates all three figures and checks [67 result tables](results/). Outputs and logs go to `build/`.

[Sky coordinates and identifiers](EVIDENCE.md#target-identifiers) · [Survey credits and data provenance](DATA.md) · [Code](analysis/)
