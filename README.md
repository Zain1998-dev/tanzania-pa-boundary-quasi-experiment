# Do Protected Areas Buffer Vegetation Against Drought? Evidence From a Matched Boundary Design in Tanzania

**Muhammad Zain Ul Abidin** (Higher Education Department Punjab, Pakistan) and
**Mohsin Raza** (Business Group, Wageningen University & Research, Netherlands;
corresponding author, mohsin.raza@wur.nl)

Geospatial and econometric analysis of protected-area effectiveness during
drought events using a matched boundary-based quasi-experimental design in
Tanzania. Points just inside protected-area boundaries are matched to
ecologically similar points just outside, and MODIS EVI/NDVI resistance at
locally defined drought onsets is compared within matched pairs.

## Headline result

The estimation (clean primary) sample excludes six international-designation
records that overlap national designations for the same landscapes, leaving
**2,955 pair-events at 426 sites**:

| Index | Estimate | SE | p | Outside mean | Offset |
|---|---|---|---|---|---|
| EVI | +0.003064 | 0.001078 | .005 | -0.016986 | 18.0% |
| NDVI | +0.003788 | 0.001605 | .019 | -0.019836 | 19.1% |

Standard errors are clustered by site. Both co-primary outcomes survive Holm
correction (adjusted p = .009 and .019).

## Reproduce the results

Python (numpy, pandas, scipy):

```bash
python3 code/reproduce_results.py
```

or base R (no packages required):

```bash
Rscript code/reproduce_results.R
```

Each script recomputes the headline estimates and the key robustness checks
(original 432-site sample; land-cover exclusions and same-class/natural-
vegetation restrictions; designation-timing restrictions; 250 m and 500 m
donut samples; site-percentile and standardized-anomaly drought definitions
reconstructed from the site-year rainfall and point-year vegetation panels),
writes them to `results/`, prints a comparison against
`data/expected_results.csv`, and fails if any estimate or standard error
differs by 1e-9 or more.

The estimator is the pair-difference form of the pair-event fixed-effects
model: for each matched pair and drought event, `pair_diff` is inside
resistance minus outside resistance, where resistance is the vegetation index
in the drought-onset year minus the mean of the two preceding years. The
estimate is the mean of `pair_diff`; standard errors are clustered by site
with the fixest-style adjustment G/(G-1) * (N-1)/(N-K), and p-values use the
t(G-1) distribution.

`code/landcover_gee_script.js` repeats/extends the land-cover extraction at
the matched points in Google Earth Engine. `tanzania_analysis.R` and
`tanzania.rds` are the original analysis bundle, retained unchanged.

## Data

| File | Contents |
|---|---|
| `data/pair_event_resistance.csv` | Analysis-ready pair-event resistance data (6,112 rows = 3,056 pair-events x 2 indices), with sample flags, designation attributes, boundary distances and ESA WorldCover classes |
| `data/matched_points.csv` | 3,305 matched points (2,303 inside, 1,002 outside) with coordinates, matching covariates and extracted land-cover classes/buffer shares |
| `data/site_attributes.csv` | Derived site attributes for the 432 candidate estimation sites (designation, IUCN category, designation year, GIS area, sample flags) |
| `data/site_year_drought.csv` | Site-year rainfall/drought panel used for the alternative drought definitions |
| `data/point_year_vegetation.csv` | Point-year annual EVI/NDVI values used to reconstruct resistance under alternative drought definitions |
| `data/expected_results.csv` | Expected headline and robustness estimates for the reproduction check |

See `docs/DATA_SOURCES.md` for sources, variable definitions and licensing
notes. In particular, raw WDPA/WDPCA boundaries and attribute tables are
**not** redistributed in this repository; only derived site attributes needed
for estimation are included. Obtain the source data from Protected Planet
(https://www.protectedplanet.net) under its terms.

## Data sources

- Vegetation: MODIS Terra MOD13Q1 Version 6.1, 16-day 250 m composites,
  aggregated to annual point values, 2001-2024.
- Protected areas: World Database on Protected Areas (WDPA) boundaries;
  designation type, IUCN category and designation year merged from the
  December 2026 World Database on Protected and Conserved Areas (WDPCA)
  release (UNEP-WCMC & IUCN, 2026), non-commercial research use.
- Land cover: ESA WorldCover 2021 version 200 (10 m; Zanaga et al., 2022,
  https://doi.org/10.5281/zenodo.7254221), with 2020 version 100 for the
  composition comparison, from the public ESA WorldCover S3 archive.
  Classes used here: tree cover 10, shrubland 20, grassland 30, cropland 40,
  built-up 50.

## Licence

No licence is granted for the data products of third-party providers; their
own terms apply (see `docs/DATA_SOURCES.md`). Please contact the
corresponding author about reuse of the analysis data and code.
