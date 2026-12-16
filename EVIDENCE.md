# Evidence for three active galactic nuclei

[Findings](README.md) · [All nine Chandra visits](results/combined/visits.csv) · [Measurement tables](results/) · [Data sources](DATA.md)

The first two fields contain clear, recurring X-ray sources. We tested whether a massive black hole in each optical galaxy could account for the position, energy and intensity of the emission. The **positions and event counts** come from Chandra. The **luminosities** assume the X-rays traveled the same distance as the corresponding galaxy. The third source was found in Webb spectra. Its evidence is the **motion of hydrogen**, which we tested against a wind, a supernova and an instrument fault.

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

## Discovery 3. J061547

A compact red source sits about 0.4″ from a small blue galaxy behind the cluster SPT-CL J0615−5746. Webb program 4212 observed the cluster to study the Cosmic Gems arc and placed slits on this pair on December 23, 2023. The archive graded the redshift and left the reviewer comment blank. The spectra also hold the signature of a massive black hole.

### Fast hydrogen in both exposure sets

We fit every line with slow gas at one shared speed, then added fast gas to the hydrogen lines. The [NIRSpec G395H spectra](data/j061547/raw/) come from two sets of three exposures, 1.2 hours each, through slits centered on the red source and on its companion.

| Archive source | Slow gas, width (km/s) | Fast hydrogen, width (km/s) | Fast Hα flux (10⁻¹⁸ erg cm⁻² s⁻¹) | Significance |
|---|---:|---:|---:|---:|
| 3571, centered on the red source | 132 ± 5 | **1,676 ± 288** | 18.97 ± 2.44 | 7.8σ |
| 3572, centered on the companion | 124 ± 2 | **2,007 ± 238** | 22.06 ± 2.38 | 9.3σ |
| **Weighted mean** | | **1,873 ± 183** | | |

Widths are full widths at half maximum with the instrument’s blur removed. The uncertainties come from 200 refits with fresh noise. Adding the fast hydrogen lowers the Bayesian information criterion (BIC) by [103 and 134](results/J061547/models.csv). A drop above 10 is conventionally very strong evidence.

The instrument does not produce this signal by itself. [Twelve other spectra](results/J061547/controls.csv) with strong Hα from the same observation went through the same search. Eleven show no fast hydrogen. The oxygen line in the J061547 spectra is brighter than Hα and has a clean base.

[Figure](assets/J061547.png) · [Line measurements](results/J061547/lines.csv) · [Fitting code](analysis/j061547/lines.py)

### Could a wind explain it?

**Gas thrown out of a galaxy normally glows in oxygen as well as hydrogen.** In the slow gas here, the [O III] line at 5007 Å is 2.3 and 2.6 times as bright as Hα. A wind with the same ratio would add a broad oxygen line far above the noise. We fit the oxygen region with the exact speed profile of the fast hydrogen.

| Archive source | Fast [O III] expected from a wind | Fast [O III] measured | Shortfall |
|---|---:|---:|---:|
| 3571 | 43.1 | **2.3 ± 1.3** | 7.2σ |
| 3572 | 57.4 | **3.0 ± 1.4** | 8.6σ |

Fluxes are in 10⁻¹⁸ erg cm⁻² s⁻¹. [Wind test](results/J061547/wind.csv)

Near a black hole the gas is so dense that atoms collide before they can emit [O III]. Hydrogen keeps shining. This is the standard signature of a broad-line region.

A wind with almost no oxygen is harder to exclude. A model that lets the wind choose its own line strengths reaches a slightly lower χ² by using more parameters. The [BIC still favors the black hole](results/J061547/models.csv) in both sets, by 19 and 21. Leaving the undetected sulfur lines out of the model narrows the margins to 5 and 8.

### Where does the fast gas come from?

The two slits also record position. We compared the center of the fast hydrogen with the center of the slow hydrogen at the same wavelength, so the comparison is independent of the telescope pointing.

| Archive source | Offset of the fast gas toward the red source |
|---|---:|
| [3571](results/J061547/offsets.csv) | 0.21″ ± 0.03″ |
| [3572](results/J061547/offsets.csv) | 0.10″ ± 0.02″ |

The recorded telescope nods fix the direction of the slit on the sky. It runs almost exactly along the line from the companion to the red source. **Both offsets point to the red source.** The slow gas belongs to the pair as a whole.

The red source stays compact in [six Webb filters](results/J061547/sizes.csv). The best-fit radius is 0.025″ or less, half of one image pixel. At this distance 0.03″ corresponds to about 600 light-years.

### What kind of source is it?

**It matches the Little Red Dots, a population Webb has found around growing black holes in the early universe.** The source is faint and blue in emitted ultraviolet light. It then brightens by a factor of [3.6](results/J061547/photometry.csv) between 2.1 and 2.8 μm.

Emission lines contribute to that rise. If all of the Hβ and [O III] 4959 Å light belonged to the red source, it would supply up to 101 of the 206 nJy at 2.8 μm. The remaining light still rises by at least 1.8 times.

The source has not faded. Webb imaged the field at 1.5 μm in September 2023 and again in March 2026, 144 days apart in the source’s own time. Measured against a neighboring galaxy, the [brightness ratio](results/J061547/change.csv) is 1.18 ± 0.09. Most supernovae fade substantially over that span. The redder filters, where the source is brightest, have one date each.

### How massive is the black hole?

The luminosity and width of the fast Hα line give a [virial estimate](results/J061547/power.csv). At a luminosity distance of 50,777 Mpc in the Planck18 cosmology, the line carries 5.9 and 6.8 × 10⁴² erg/s in the two sets.

| Calibration | Mass from 3571 | Mass from 3572 |
|---|---:|---:|
| [Greene and Ho (2005)](https://arxiv.org/abs/astro-ph/0508335) | 19 million Suns | 21 million Suns |
| [Reines et al. (2013)](https://arxiv.org/abs/1308.0328) | 31 million Suns | 33 million Suns |

These relations were measured in nearby galaxies and carry a scatter of about a factor of three. Electrons in dense gas can also broaden the line in Little Red Dots. That would lower the mass, possibly by a large factor. The cluster magnifies the source. An isothermal model scaled from the [published Einstein radii](https://arxiv.org/abs/2611.33142) gives about 1.4 times at 108″ from the cluster center, which would lower the mass by 15–20%. The table applies no correction.

### Earlier records of J061547

The galaxy pair, its redshift and its spectra were already public. The proposed identification connects the fast hydrogen to a black hole in the red source. **We found no earlier explicit identification of a black hole here in the records checked.**

- **Published samples.** The position is absent from [eight lists](results/J061547/published.csv), including the [Baccus and Xu census](https://arxiv.org/abs/2512.03281) of 227 objects and the [de Graaff et al. sample](https://doi.org/10.5281/zenodo.17665942) drawn from the same archive. Our search [recovered 151](results/J061547/selection.csv) of the census objects.
- **The same field.** [LRD Watch](https://doi.org/10.5281/zenodo.23062632) searched this cluster for red sources in images and lists eight candidates within 3′. The nearest is 61″ away. Its catalog omits rejected and tentative objects. The [VENUS census](https://arxiv.org/abs/2611.33142) of lensing clusters describes this field and reports no black hole at this position.
- **Papers.** A script scanned about 2,230 arXiv papers on Webb spectroscopy and early black holes. The [32,550 positions](data/j061547/match/arxiv.csv) it extracted come no closer than 63″. Two papers could not be read.
- **Databases.** [SIMBAD and NED](results/J061547/databases.csv) have no entry within 10″ and 5″. The same queries recover the quasar 3C 273.

These searches cannot establish publication priority. Unpublished work and tables outside these records would not appear. The [query records](DATA.md#3-j061547) document their scope.

### What would confirm it?

A deeper Webb spectrum centered on the red source alone would separate its light from the companion. It could detect fast Hβ, which remains [below the noise](results/J061547/wind.csv) here, and test for the absorption often seen in Little Red Dots. X-ray emission remains untested.

## Target identifiers

| | J094807 | J130505 | J061547 |
|---|---|---|---|
| Position name | J094807.95−011654.63 | J130505.73−062625.60 | J061547.11−574507.38 |
| Right ascension, ICRS | 147.03314119° | 196.27388324° | 93.946292° |
| Declination, ICRS | −1.28184115° | −6.44044314° | −57.752049° |
| Galaxy redshift | 0.578570 ± 0.000076 | 0.595881 ± 0.000134 | 5.2765 ± 0.0001 |
| Spectrum | Sloan DR17 `4258407247967967232` | DESI DR1 target `39627631217349126` | JWST program 4212, sources `3571` and `3572` |
| Image reference | Legacy Surveys DR10 `10995455760532404` | DESI target position | DAWN JWST Archive mosaic |
| Field target | ACT-CL J0947.9−0120 | NGC 4951 | SPT-CL J0615−5746 |

Independent archival analysis, 15–16 December 2026. [Run the code](README.md#reproduce-the-analyses) · [Report an earlier identification or independent measurement](https://github.com/byrohan/black-hole/issues)
