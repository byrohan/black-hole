# Measurement tables

[Overview](../README.md) · [Evidence](../EVIDENCE.md) · [Inputs](../DATA.md) · [Run the analyses](../README.md#reproduce-the-analyses)

The analysis checks **67 tables**. Chandra provides nine observations of [J094807](#1-j094807) and [J130505](#2-j130505). Both Webb spectra of [J061547](#3-j061547) show broad Hα emission with a [combined width of 1,873 ± 183 km/s](J061547/power.csv).

## Chandra measurements

The [nine visits](combined/visits.csv) and [two source totals](combined/summary.csv) use the same 3″ aperture, 10–25″ background ring and 0.5–7 keV observed band. Each count includes background. The expected background equals the ring count times 9/525. Hard events have energies of at least 2 keV and are included in the total.

| Source | Exposure (ks) | Events | Expected background | Hard events | Inferred 2–4.7 keV power at the galaxy distance |
|---|---:|---:|---:|---:|---:|
| J094807 | 114.55 | 266 | 3.38 | 233 | 3.50 × 10⁴³ erg/s |
| J130505 | 50.13 | 163 | 1.54 | 101 | 3.68 × 10⁴³ erg/s |

The luminosities use the narrower band in the observer’s frame. The [evidence](../EVIDENCE.md) gives the corresponding emitted energies, distance assumptions and stellar comparisons. Exposure in the combined CSV files is in seconds. Angles in the aperture and offset tables are in arcseconds unless specified otherwise.

## 1. J094807

[38 tables](J094807/) · [Analysis code](../analysis/j094807/) · [Event maps](../assets/J094807.png)

| Question | Measurements |
|---|---|
| Which events were counted? | [Individual events within 65″](J094807/events.csv), [visits](J094807/epochs.csv), [rings](J094807/rings.csv), [rates](J094807/rates.csv) |
| How close is the galaxy? | [Peaks](J094807/peaks.csv), [references](J094807/ties.csv), [centers](J094807/centers.csv), [alignment](J094807/alignment.csv), [one reference omitted](J094807/held.csv) |
| How powerful is the source? | [Energy bands](J094807/energy.csv), [response fits](J094807/folded.csv), [iron line](J094807/fit.csv) |
| Could stellar binaries or cluster gas supply the power? | [Stellar populations](J094807/binaries.csv), [radio model](J094807/meerkat.csv), [radial profiles](J094807/profile.csv), [thermal models](J094807/thermal.csv), [ratio bounds](J094807/bounds.csv) |
| What do the other wavelengths show? | [Oxygen](J094807/oxygen.csv), [hydrogen and neon](J094807/balmer_neon.csv), [neon fits](J094807/neon.csv), [test positions](J094807/neon_positions.csv), [3 GHz radio](J094807/radio.csv) |
| How was the source selected? | [Catalog checks](J094807/catalogs.csv), [132 peaks](J094807/screened.csv), [19 spectra](J094807/short.csv), [nearby spectra](J094807/pairs.csv), [offset tests](J094807/sky.csv) |
| Which earlier names and labels refer to the galaxy? | [Names](J094807/prior/ned_names.csv), [references](J094807/prior/ned_references.csv), [registry results](J094807/prior/ned_results.csv), [clusters](J094807/prior/clusters.csv), [classification overlap](J094807/prior/label_link.csv), [DESI](J094807/prior/desi.csv) |
| Did earlier catalogs cover these observations? | [Chandra coverage](J094807/prior/coverage.csv), [observation counts](J094807/prior/obs_counts.csv), [eROSITA catalogs](J094807/prior/catalog.csv), [limits](J094807/prior/limits.csv), [model fluxes](J094807/prior/fluxes.csv) |

In the alignment tables, `obsid=0` denotes all visits combined. In the selection tables, `uid=570003` identifies J094807. For the radio estimate, the reference row uses `slope=0.8`, `nonthermal=1` and `sigma=0`. The [unit check](../EVIDENCE.md#could-stars-supply-the-power) is important for interpreting this row.

## 2. J130505

[Detailed methods](../METHODS.md) · [Analysis code](../analysis/) · [Optical and X-ray maps](../assets/J130505.png)

The original 14 tables keep their published paths.

| Question | Measurements |
|---|---|
| What did Chandra record? | [Visit totals](fp_events.csv), [apertures and luminosities](J130505_counts.csv), [LEMUR image check](fp_lemur.csv) |
| Where is the source? | [Peaks](fp_points.csv), [offsets](fp_offsets.csv), [alignments](fp_methods.csv), [omitted references](fp_held.csv), [local density](fp_density.csv), [foreground disk](fp_geometry.csv) |
| Does the spectrum identify the host? | [Energy bands](fp_bands.csv), [hardness test](fp_hardness.csv), [optical lines](fp_lines.csv), [X-ray fits](fp_refit.csv), [survey comparison](survey.csv) |

In the aperture table select `obs=all`, `rad=3`, `inner=10`, `outer=25`, `lo=2` and `hi=4.7` for the luminosity used in the summary. Import the long survey identifiers as strings or 64-bit integers to preserve every digit.

## 3. J061547

[13 tables](J061547/) · [Analysis code](../analysis/j061547/) · [Webb image and line profiles](../assets/J061547.png)

| Question | Measurements |
|---|---|
| How fast is the hydrogen? | [Line fits](J061547/lines.csv), [model comparison](J061547/models.csv) |
| Could a wind explain it? | [Oxygen and Hβ limits](J061547/wind.csv), [other spectra from the same observation](J061547/controls.csv) |
| Where does the fast gas come from? | [Offsets along the slit](J061547/offsets.csv) |
| What kind of source is it? | [Brightness by filter](J061547/photometry.csv), [size](J061547/sizes.csv), [2023 and 2026 exposures](J061547/brightness.csv), [change](J061547/change.csv) |
| How massive is the black hole? | [Line luminosity and mass](J061547/power.csv) |
| Was it already identified? | [Published samples](J061547/published.csv), [databases](J061547/databases.csv), [census recovery](J061547/selection.csv) |

The `source` column gives the archive number of each exposure set. Widths are full widths at half maximum in km/s. Line fluxes are in 10⁻¹⁸ erg cm⁻² s⁻¹, filter brightness is in nJy and masses are base-10 logarithms in solar masses. In the model table, the setup `without sulfur` leaves out the undetected sulfur lines. Brightness counts are in detector units.
