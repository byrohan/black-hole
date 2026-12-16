# Evidence for two active galactic nuclei

[Findings](README.md) · [All nine visits](results/combined/visits.csv) · [Measurement tables](results/) · [Data sources](DATA.md)

Both fields contain clear, recurring X-ray sources. We tested whether a massive black hole in each optical galaxy could account for the position, energy and intensity of the emission. The **positions and event counts** come from Chandra. The **luminosities** assume the X-rays traveled the same distance as the corresponding galaxy.

## Discovery 1. J094807

The visible spectrum of J094807 is dominated by stars. Its X-ray spectrum tells a different story. Chandra detected the source in every visit from March through May 2024, although it was pointing almost four arcminutes away at another cluster, ACT-CL J0947.9−0120.

### Seven observations at one fixed sky position

We projected the [optical center](#target-identifiers) into each [level-2 event list](data/j094807/raw/) and counted 0.5–7 keV events within 3″. The surrounding ring from 10″ to 25″ contains 197 events. Multiplying by the ratio of areas gives **197 × 3² / (25² − 10²) = 3.38** expected in the circle. Restricting the calculation to 2–7 keV gives 133 in the ring and **2.28 expected against 233 measured**.

| 2024 date | Observation | Exposure (ks) | Events | Expected background | Hard events |
|---|---|---:|---:|---:|---:|
| Mar 14 | [26947](https://doi.org/10.25574/26947) | 25.74 | 76 | 0.69 | 65 |
| Mar 17 | [29327](https://doi.org/10.25574/29327) | 11.92 | 22 | 0.41 | 17 |
| Apr 12 | [27216](https://doi.org/10.25574/27216) | 12.17 | 25 | 0.41 | 23 |
| May 15 | [27217](https://doi.org/10.25574/27217) | 18.14 | 49 | 0.48 | 43 |
| May 18 | [29410](https://doi.org/10.25574/29410) | 13.89 | 29 | 0.31 | 23 |
| May 25 | [27218](https://doi.org/10.25574/27218) | 15.86 | 29 | 0.62 | 28 |
| May 26 | [29218](https://doi.org/10.25574/29218) | 16.84 | 36 | 0.46 | 34 |
| **Combined** | **7 visits** | **114.55** | **266** | **3.38** | **233** |

Totals use unrounded exposure times and backgrounds. The events span 264 distinct observation and detector frame pairs. The source moves across the detector as the telescope changes orientation. All 266 events pass the grade and status checks. This rules out a single defective pixel. The [count rates](results/J094807/rates.csv) are consistent with a steady source at this precision. The exposures differ substantially.

[Figure](assets/J094807.png) · [Event positions and energies](results/J094807/events.csv) · [Detector checks](results/J094807/epochs.csv) · [Counting code](analysis/j094807/xray.py)

### Which galaxy is it?

We first located the peak using the X-ray images alone. Its position fell 0.34″ from the Sloan spectrum and 0.41″ from the Legacy Surveys DR10 galaxy center. To refine the alignment we used **15 other sources** with secure positional matches. J094807 played no part in the alignment fit.

| Alignment test | Distance from the galaxy center |
|---|---:|
| [Shift only](results/J094807/alignment.csv) | 0.183″ |
| [Shift and rotation](results/J094807/alignment.csv) | 0.189″ |
| [Omit each reference in turn](results/J094807/held.csv) | 0.148–0.213″ |
| [Largest offset in an individual visit](results/J094807/alignment.csv) | 0.629″ |

The median offset of reference sources held out of the fit was 0.23″. The X-ray position therefore agrees with the nucleus within the accuracy of this test. The 0.19″ value measures the separation between the two fitted centers.

The [Sloan spectrum](https://data.sdss.org/sas/dr17/sdss/spectro/redux/v5_13_2/spectra/lite/3782/spec-3782-55244-0923.fits) puts the galaxy at redshift 0.578570. The [Wen and Han catalog](https://arxiv.org/abs/2404.02002) places the center of WH J094808.0−011655 at the same position. It identifies J094807 as the brightest galaxy of this cluster. That makes hot cluster gas an important alternative.

### Could hot gas account for the source?

**The X-rays are more concentrated and harder than expected from ordinary diffuse cluster gas.** The observed energy distribution gives the stronger test.

- **Concentration.** Of the 266 central events, [168 landed within 1.5″](results/J094807/rings.csv). An illustrative [cluster profile](results/J094807/profile.csv) with a 20 kpc core and β = 2/3, normalized to 266 events inside 3″, predicts 373 in the 3–10″ ring. Chandra recorded **55**, including the background. A much smaller core would concentrate more emission at the center.
- **Energy.** The [cluster mass and radius](data/j094807/raw/d94_meta_found_wh.tsv) give a characteristic gas temperature of 2.28 keV using GμmₚM₅₀₀ / (2R₅₀₀) with μ = 0.60. We divided the background-subtracted counts at 3.2–5.0 keV by those at 1.4–2.2 keV. The [measured ratio](results/J094807/thermal.csv) is **3.76**. The largest [predicted ratio](results/J094807/bounds.csv) is **0.28** at 2.28 keV and **0.88** at 10 keV, across two detector responses and foreground columns up to 3 × 10²¹ cm⁻².

We chose these bands after seeing the broad distribution of energies. The [models](analysis/j094807/cluster.py) approximate the thermal continuum and assume a circular profile without telescope blur. Stronger absorption or a dense core could increase the gas contribution. A compact source and diffuse gas can coexist.

### Could stars supply the power?

At the Sloan redshift the luminosity distance is 3,480 Mpc in the Planck18 cosmology. The [2–4.7 keV measurement](results/J094807/energy.csv) has 185 events against 1.32 expected. Weighting each photon by energy and inverse effective area gives a flux of (2.42 ± 0.18) × 10⁻¹⁴ erg cm⁻² s⁻¹. At this distance the emitted 3.16–7.42 keV band alone carries **(3.50 ± 0.26) × 10⁴³ erg/s** assuming isotropic emission.

The uncertainty covers counting noise. We used [Chandra planning responses](https://cxc.harvard.edu/caldb4/prop_plan/) and applied no correction for absorption or light lost outside the aperture. The primary response is for ACIS-S at 2′ off axis. The actual offsets were 3.67–3.76′. A [fit through the detector response](results/J094807/folded.csv) gives 3.38 × 10⁴³ erg/s. A precision estimate would require a calibrated response for each visit.

We compared this single band with the **wider 2–10 keV** stellar binary prediction from [Lehmer et al. (2016)](https://arxiv.org/abs/1604.06461). The [cluster catalog](data/j094807/raw/d94_meta_found_wh.tsv) estimates a stellar mass of about 282 billion solar masses. We used the [MeerKAT radio source](data/j094807/raw/d94_meta_found_radio.tsv) just 0.33″ away to estimate how many new stars could contribute.

| Assumptions about the galaxy | Predicted stellar X-ray power | Measured / predicted |
|---|---:|---:|
| Catalog mass and all the radio flux assigned to star formation | 4.93 × 10⁴¹ erg/s | **71.0** |
| Hypothetical trillion solar masses and 100 solar masses formed per year | 9.39 × 10⁴¹ erg/s | **37.3** |
| Same hypothetical mass and 1,000 solar masses formed per year | 4.06 × 10⁴² erg/s | **8.6** |

[Radio calculation](results/J094807/meerkat.csv) · [Alternative stellar populations](results/J094807/binaries.csv)

**Radio units matter.** The [VizieR row](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/549/G879) for MeerKAT source 2111 labels the value 0.000108893 as mJy. Reading the flux as Jy and the fitted axes as degrees gives a 5.90″ beam and 8.03 μJy/beam noise, close to the 6.0″ and 7.7 μJy/beam in [the survey paper, Table 2](https://doi.org/10.1093/mnras/stag879). We used this larger interpretation, **0.109 ± 0.016 mJy** at 1.284 GHz. It gives the stellar explanation more power.

With a synchrotron slope of 0.8, electron temperature of 10,000 K and [Murphy et al. (2011), equation 15](https://arxiv.org/pdf/1105.4877#page=7), this implies about 94 solar masses formed per year. The [model grid](results/J094807/meerkat.csv) includes other slopes and an increased flux. Scatter in the stellar relation, the radio conversion and the unresolved source association all matter. The 71-fold comparison is conditional on these assumptions. The separate [3 GHz VLASS measurements](results/J094807/radio.csv) are consistent with zero at their sensitivity.

### What was already known?

The galaxy, its cluster, the radio counterpart and the Chandra field were already public. The proposed identification connects this galaxy to a persistent hard X-ray source. **We found no earlier explicit identification of an active nucleus in this galaxy in the records checked.**

- The [search inputs](data/j094807/match/) contain 332 bright recurring peaks from 1,474 Chandra observations in 598 fields. After removing duplicates and applying five [catalog checks](results/J094807/catalogs.csv), [132 peaks](results/J094807/screened.csv) remained. The [19 Sloan matches](results/J094807/short.csv) within 1″ include 18 quasars and one galaxy, J094807.
- A [local offset test](results/J094807/sky.csv) predicts 0.012 galaxy matches within 1″ across the 132 positions for offsets uniform in area from 15″ to 55″. That is an expected count across this selected sample. Selection across multiple catalogs, clustering and unresolved blends preclude turning it into a discovery probability.
- The [aliases](results/J094807/prior/ned_names.csv) and [cluster entries](results/J094807/prior/clusters.csv) lead to several older names. Two apparent [star-forming classifications](results/J094807/prior/label_link.csv) use the same Sloan spectrum. They provide one optical classification.
- The [Chandra catalog check](results/J094807/prior/obs_counts.csv) recovered control observations. The nine observations studied here postdate the catalog coverage. The [eROSITA limits](results/J094807/prior/limits.csv) exceed the [expected fluxes](results/J094807/prior/fluxes.csv), so an earlier nondetection is unsurprising.

These searches cannot establish publication priority. The [query records](DATA.md) document their scope.

### What would identify the host?

The [Sloan oxygen lines](results/J094807/oxygen.csv) establish ionized gas in the galaxy. Stellar absorption complicates [the hydrogen measurement](results/J094807/balmer_neon.csv), and the [neon signal](results/J094807/neon.csv) is weak. The optical spectrum alone gives no decisive classification.

A neutral iron line emitted at 6.40 keV in this galaxy would reach Chandra at 4.054 keV. Adding it improves the [baseline fit statistic](results/J094807/fit.csv) by only 2.36. The current spectrum leaves room for a background source, possibly magnified by the galaxy. A deeper spectrum could test that predicted energy. Spatially resolved infrared spectroscopy could also test for high-ionization emission at the nucleus.

## Discovery 2. J130505

The field target was the foreground spiral NGC 4951. A separate source falls on the position of a distant DESI galaxy. The same 3″ aperture and 10–25″ background ring give these measurements.

| 2025 date | Observation | Exposure (ks) | Events | Expected background | Hard events |
|---|---|---:|---:|---:|---:|
| Jun 23 | [29667](https://doi.org/10.25574/29667) | 22.42 | 69 | 0.69 | 39 |
| Jun 24 | [30975](https://doi.org/10.25574/30975) | 27.71 | 94 | 0.86 | 62 |
| **Combined** | **2 visits** | **50.13** | **163** | **1.54** | **101** |

All 163 events occur in distinct frames within their visits. The [LEMUR reduction](results/fp_lemur.csv) of the same exposures yields 165 events against 1.32 expected. Slightly different pixel boundaries explain how two reductions can differ. We count these visits only once.

The [registered peaks](results/fp_methods.csv) lie within 0.7″ of the optical galaxy center. The source is [195.42″ from NGC 4951](results/fp_geometry.csv), at 2.39 times the disk radius in that direction. A binary in the outskirts of the spiral could still align with the distant galaxy. The [X-ray spectra](results/fp_refit.csv) fit both distances.

At the DESI redshift, the [2–4.7 keV signal](results/J130505_counts.csv) gives **3.68 × 10⁴³ erg/s**. The [stellar model](METHODS.md#3-why-the-power-matters) predicts 3.57 × 10⁴¹ erg/s across the wider 2–10 keV rest band. This is the basis of the **103-fold** comparison. The two galaxies have different stellar inputs, so the ratios do not rank the confidence of the identifications.

[Figure](assets/J130505.png) · [Event totals](results/fp_events.csv) · [Full methods, earlier records and alternative explanations](METHODS.md)

## Target identifiers

| | J094807 | J130505 |
|---|---|---|
| Position name | J094807.95−011654.63 | J130505.73−062625.60 |
| Right ascension, ICRS | 147.03314119° | 196.27388324° |
| Declination, ICRS | −1.28184115° | −6.44044314° |
| Galaxy redshift | 0.578570 ± 0.000076 | 0.595881 ± 0.000134 |
| Spectrum | Sloan DR17 `4258407247967967232` | DESI DR1 target `39627631217349126` |
| Optical reference | Legacy Surveys DR10 `10995455760532404` | DESI target position |
| Field target | ACT-CL J0947.9−0120 | NGC 4951 |

Independent archival analysis, 15–16 December 2026. [Run the code](README.md#reproduce-both-analyses) · [Report an earlier identification or independent measurement](https://github.com/byrohan/black-hole/issues)
