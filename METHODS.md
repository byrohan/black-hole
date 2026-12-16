# How the J130505 identification was tested

[All findings](README.md) · [J094807 methods](EVIDENCE.md#discovery-1-j094807) · [J061547 methods](EVIDENCE.md#discovery-3-j061547) · [Data sources](DATA.md) · [Python analysis](analysis/) · [Numerical results](results/)

## 1. Where the signal comes from

J130505 emerged from an exploratory comparison of DESI galaxy positions with recent public Chandra imaging. The field target was NGC 4951. Both observations had already been seen when the candidate was selected. The procedures below test this source using those same data. The J130505 analysis reproduces the follow-up measurements. It does not estimate a survey discovery rate or the probability that the source is a black hole.

The [level-2 event files](data/raw/) contain the positions, times and measured energies of individual events. The code verifies the FITS event checksums and projects sky coordinates into each observation. In the 0.5–7 keV band, a 3″ circle at the DESI position contains 69 events in the first observation and 94 in the second. All 163 events occur in separate detector frames within their respective visits. Each passes the status and grade checks. No single detector pixel contributes more than two events per visit.

The local background comes from a concentric annulus with radii of 10″ and 25″. It contains 40 and 50 events. Multiplying the sum by the aperture-to-annulus area ratio gives **90 × 3² / (25² − 10²) = 1.543** expected background events. The [count table](results/J130505_counts.csv) also reports smaller and larger apertures, other energy bands and alternative background regions. Its local tail probabilities refer only to background fluctuations at a chosen position.

The [LEMUR cross-check](results/fp_lemur.csv) uses the archived broad, soft and hard count maps. Summing pixels whose centers fall within 3″ gives 165 broad-band events against 1.32 expected. The centroid lies 0.31″ from the galaxy. Different reductions and pixel boundaries can move a few events across an aperture edge. These counts come from the same observations and cannot be added to the original 163.

## 2. Which galaxy hosts the source?

The DESI optical spectrum gives z = 0.595881 ± 0.000134 with ZWARN = 0. The [optical line fits](results/fp_lines.csv) recover [O III] emission around 7993 Å and Hδ absorption around 6548 Å. The redshift corresponds to a lookback time of 5.86 billion years in the Planck18 cosmology. The independent optical tests do not produce a convincing [Ne V] emission line. The DESI active-galaxy catalog flag is zero.

The [peak finder](analysis/peaks.py) starts with the X-ray events alone. It counts neighbors within 2″ and iteratively refines peaks with a 3″ aperture. For each observation, 13 other well-separated optical matches establish the pointing correction. J130505 is excluded from the fit. The two visits use many of the same reference objects.

| Alignment method | 29667 | 30975 |
|---|---:|---:|
| Median translation | 0.14″ | 0.44″ |
| Translation and rotation | 0.51″ | 0.47″ |
| Brighter comparison objects only | 0.11″ | 0.67″ |

These are alternative estimates of the offset from the galaxy center. The [changes with alignment method](results/fp_methods.csv) and [held-out reference residuals](results/fp_held.csv) show how precisely the source can be located. Rotation is particularly sensitive to the choice of reference objects in the first visit. The next nearest DR10 object is 3.89″ away.

Both visits put the source about 4.35 arcminutes off axis at nearly the same roll angle. The image is elongated. A 0.5″ separation corresponds to 3.43 kpc at this distance, so the X-rays cannot be tied to the exact nucleus. A [within-visit permutation test](results/fp_hardness.csv) compared the soft and hard centroids after alignment. In the 3″ aperture, 9,833 of 30,000 shuffles gave a separation at least as large as the measured 0.27″. The data give no clear evidence for two spatially distinct energy components.

### The nearby spiral

The [Siena Galaxy Atlas entry for NGC 4951](data/raw/fp_sga.csv) gives a diameter of 6.463′ at an r-band surface brightness of 26 mag per square arcsecond. Its minor-to-major axis ratio is 0.416 and its position angle is 88.79°. J130505 lies 195.4″ from the atlas center. The optical ellipse reaches 81.7″ along that direction. This puts the source **2.39 optical radii** from the center. Even increasing the axis ratio to 0.60 and rotating the disk by 10° leaves the candidate well outside the ellipse. [View the geometry tests](results/fp_geometry.csv).

The optical boundary describes the visible disk. A foreground source in the halo or an unrelated line-of-sight alignment remains possible. For example, at 15 Mpc the same hard-band flux would give about 6.4 × 10³⁸ erg/s, a plausible value for a luminous stellar binary.

## 3. Why the power matters

The 2–4.7 keV band contains 86 events against 0.48 expected. At the DESI redshift, this is 3.19–7.50 keV in the galaxy’s rest frame. The [luminosity calculation](analysis/measure.py) weights each photon by its measured energy divided by the interpolated effective area. It subtracts the area-scaled background, divides by exposure and converts to isotropic power at a luminosity distance of 3,606 Mpc.

| Quantity at the DESI distance | Power |
|---|---:|
| Measured X-rays, rest-frame 3.19–7.50 keV | 3.68 × 10⁴³ erg/s |
| Stellar binary prediction, rest-frame 2–10 keV | 3.57 × 10⁴¹ erg/s |
| Ratio | **102.9** |

The [Lehmer et al. population model](https://arxiv.org/abs/1604.06461) uses a stellar mass of 4.07 × 10¹¹ solar masses and a star formation rate of about 31 solar masses per year from the DESI host catalog. Both host estimates have large uncertainties. The comparison deliberately uses a narrower measured band than the stellar model covers. The ratio is an approximate physical scale, with uncertainty from the response, host properties and population scatter. It does not measure black hole mass.

### Can the X-rays establish their own distance?

We fit source and local background counts jointly with a profiled Poisson statistic. The continuum is a power law with neutral absorption. The baseline 0.8–6.9 keV fits give statistics of 99.64 at the foreground redshift and 99.74 at the DESI redshift. The absolute difference stays below 0.33 across [seven fitting choices](results/fp_refit.csv). Adding a narrow neutral iron line at 6.400 / (1 + z) = 4.01 keV improves the baseline statistic by only 0.71. The spectrum does not discriminate between the two distances.

The calculation uses representative [Chandra planning responses](https://cxc.harvard.edu/caldb4/prop_plan/). A joint fit with a separate calibrated response for each visit would improve the power estimate. The most useful new observation would place J130505 on axis and collect enough photons to test the predicted line energy and refine the position.

## 4. Earlier observations and identification

The [LEMUR DR1 catalog](https://doi.org/10.5281/zenodo.24351915) lists the field under NGC 4951. Its nearest target and adopted X-ray center to the candidate are both about 194″ away. The source is visible in those public images. The identification proposed here is the link to DESI target 39627631217349126.

An [eROSITA DR2 search](results/survey.csv) found no source within 30″ in either catalog. The published upper limits exceed the estimated Chandra model flux by factors of about 3.2 in the soft band and 22 in the hard band. This comparison spans different epochs, instruments and spectral assumptions. The soft flux also involves extrapolation below 0.8 keV. These limits cannot establish variability.

The prior-identification checks included NED, SIMBAD, DESI, Milliquas, WISE, Chandra, XMM-Newton, Swift, eROSITA and specific VizieR tables. The [Chandra Source Catalog 2.2](https://cxc.cfa.harvard.edu/csc2.2/index.html) covers data released through 2023, before these 2025 visits. Some broader VizieR searches did not complete. The [query log](data/queries.tsv) documents the included searches. Please share any earlier source identification with coordinates and a reference in [an issue](https://github.com/byrohan/black-hole/issues).
