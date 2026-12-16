# Data sources and reuse

[Main finding](README.md) · [Methods](METHODS.md) · [Archive queries](data/queries.tsv) · [Input checksums](data/sha256.txt)

## Observations and images

- **Chandra.** [ObsID 29667](https://doi.org/10.25574/29667) and [ObsID 30975](https://doi.org/10.25574/30975) were taken for the [Chandra Legacy Program](https://cxc.cfa.harvard.edu/CLP/) led by Smita Mathur. The event files come from NASA HEASARC. The effective area and response files come from [CXC proposal planning](https://cxc.harvard.edu/caldb4/prop_plan/). [Chandra acknowledgment](data/notices/Chandra.txt)
- **Optical images.** [Legacy Surveys / D. Lang (Perimeter Institute)](https://www.legacysurvey.org/acknowledgment/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The figure plots the DR10 r-band field and z-band close-up from FITS cutouts with a nonlinear brightness scale, smoothing and annotations. [Survey acknowledgment](data/notices/Legacy-Surveys.txt)
- **Optical spectrum and galaxy properties.** [DESI Collaboration et al. 2026, Data Release 1](https://ui.adsabs.harvard.edu/abs/2026AJ....171..285D/abstract), [AGN/Galaxy classification](https://data.desi.lbl.gov/doc/releases/dr1/vac/agngal/) and [CIGALE host catalog](https://data.desi.lbl.gov/doc/releases/dr1/vac/cigale/). DESI data are [CC BY 4.0](https://data.desi.lbl.gov/doc/acknowledgments/). The included files are selected catalog rows and spectrum slices reorganized into arrays for a single target. The line measurements and luminosity estimates are derived here. [DESI acknowledgment](data/notices/DESI.txt)
- **Foreground geometry.** [Siena Galaxy Atlas 2020](https://www.legacysurvey.org/sga/sga2020/), entry 607482. The analysis uses the directly measured SB26 diameter. [Atlas acknowledgment](data/notices/SGA.txt)
- **Independent image reduction.** [Rhea et al., LEMUR](https://arxiv.org/abs/2611.24937), [DR1 tables](https://doi.org/10.5281/zenodo.24351915) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The object table is supplied unchanged. The three count maps are unchanged members of the [NGC 4951 image download](https://lemur-archive.lemur-xray.workers.dev/cluster?name=NGC4951).
- **X-ray survey comparison.** [eROSITA-DE DR2](https://erosita.mpe.mpg.de/dr2/index.html), [eRODat services](https://erosita.mpe.mpg.de/erodat/apis/) and [upper-limit assumptions](https://erosita.mpe.mpg.de/dr2/AllSkySurveyData_dr2/UpperLimitServer_dr2/). The comparison uses the published UL_B values. [eROSITA acknowledgment](data/notices/eROSITA.txt)

The analysis also uses NSF NOIRLab Astro Data Lab, NASA/IPAC NED, CDS SIMBAD and VizieR, ESA Gaia and Astropy. The stellar comparison follows [Lehmer et al. 2016, Table 3](https://arxiv.org/abs/1604.06461). The absorption approximation follows [Morrison & McCammon 1983](https://ui.adsabs.harvard.edu/abs/1983ApJ...270..119M/abstract).

## Files and integrity

The original archive queries are recorded in [queries.tsv](data/queries.tsv). The first byte is zero-based. For partial FITS responses the last byte is the first byte plus the byte count minus one. Fetching an entire parent file can be much larger than the included slice. No fresh downloads are needed for the analysis.

The LEMUR archive is listed as `fp_lemur_image.fits` in the retrieval log. Its actual format is ZIP, with SHA-256 `856d6f64341966d2210c9e7c0926ed978d1258ca0c3e003767ffb4f37bfd5450`. Only its three count maps are included. The DESI coadd byte ranges are checked against the arrays in [data/spectrum](data/spectrum/). The 64-bit target ID should be read as an integer or string.

The [analysis](analysis/) regenerates the [result tables](results/) and figure locally. All data products retain their respective providers’ terms. The contributing observatories and survey teams supplied data and do not endorse this interpretation.
