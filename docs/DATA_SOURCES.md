# Data sources and variable definitions

## Sources

- **Vegetation indices.** MODIS Terra MOD13Q1 Version 6.1 (MODIS/061/MOD13Q1),
  16-day composites at 250 m, rescaled by 0.0001 and aggregated to annual
  point values for 2001-2024 (calendar-year means of the 23 composites; where
  composites were unavailable or screened out, the mean of the remaining
  composites). EVI and NDVI are co-primary outcomes.
- **Protected-area boundaries.** World Database on Protected Areas (WDPA);
  marine designations excluded. Points inside a boundary are classified as
  protected; nearby outside points form the comparison pool.
- **Designation attributes.** Designation type, IUCN category and designation
  year merged by `site_pid` from the December 2026 release of the World
  Database on Protected and Conserved Areas (WDPCA; UNEP-WCMC & IUCN, 2026;
  accessed 16 December 2026 via the UNEP-WCMC ArcGIS service) under
  non-commercial research terms. All 432 candidate estimation sites matched.
- **Land cover.** ESA WorldCover 2021 version 200 (10 m; Zanaga et al., 2022,
  https://doi.org/10.5281/zenodo.7254221) class at each matched point and
  class shares within a 250 m radius, extracted from the public ESA
  WorldCover S3 archive; 2020 version 100 included for the composition
  comparison (versions 100 and 200 use different algorithms, so 2020-2021
  differences are not land-cover change). WorldCover 2021 post-dates most
  drought events, so land-cover checks are composition robustness checks, not
  pre-treatment matching.
- **Matching covariates.** Tree cover 2000, elevation, slope, above- and
  below-ground biomass carbon density 2010 (Mg C ha-1), mean rainfall, mean
  temperature and distance to boundary, as in `data/matched_points.csv`.

## Licensing note (WDPA/WDPCA)

Raw WDPA/WDPCA polygon geometry and full attribute tables are **not**
redistributed in this repository, in line with the Protected Planet terms
under which they were obtained for non-commercial research. Only derived
site-level attributes required to reproduce the estimation are included
(designation, designation type, IUCN category, status year, GIS area and
sample/strictness flags in `data/site_attributes.csv`, repeated on
`data/pair_event_resistance.csv`). To obtain the source boundaries and
attributes, register and download from Protected Planet
(https://www.protectedplanet.net) and cite UNEP-WCMC & IUCN as required by
its terms. Large rasters (MODIS composites, WorldCover tiles) are likewise
not included; see `.gitignore`.

## Sample definition

Candidate estimation sample: 3,056 pair-events at 432 sites. The estimation
(clean primary) sample excludes six international-designation records that
overlap national designations for the same landscapes (for example Serengeti
as national park site 916 and World Heritage site 2575), leaving 2,955
pair-events at 426 sites; `clean_primary` flags these rows. Including the
six records is reported as a sensitivity analysis. No minimum site-size
threshold is applied in the primary sample.

Drought resistance for a point is the vegetation index in the drought-onset
year minus the mean of the two preceding years. `pair_diff` is inside
resistance minus outside resistance for a matched pair-event.

## Key variables

`data/pair_event_resistance.csv` (one row per pair-event per index):

- `site_pid`, `site_event`, `event_year`, `pair_id`, `inside_pid`,
  `outside_pid`: identifiers.
- `outcome` (`evi`/`ndvi`), `metric` (`resistance`), `inside_value`,
  `outside_value`, `pair_diff`: resistance values and their difference.
- `match_distance`: matching distance for the pair.
- `inside_abs_dist_m`, `outside_abs_dist_m`: absolute distance of each point
  to the boundary (metres); donut samples require both to be at least
  250 m or 500 m.
- `clean_primary`: estimation-sample flag (excludes the six international
  records).
- `designation`, `desig_type`, `iucn_cat`, `status_yr`, `gis_area_km2`,
  `strict` (national park designation or IUCN Ia/Ib/II),
  `designated_ge2y` (known designation year at least two years before
  onset), `pre2001` (known designation year up to 2000).
- `in_wc2021`, `out_wc2021`, `in_wc2020`, `out_wc2020`: ESA WorldCover point
  classes (10 tree cover, 20 shrubland, 30 grassland, 40 cropland,
  50 built-up, other codes as in the WorldCover legend);
  `*_wc2021_bufmaj` is the 250 m buffer majority class and
  `*_buf_share_*` are buffer class shares.

`data/matched_points.csv`: one row per matched point with `lon`/`lat`,
inside status, signed and absolute boundary distance, matching covariates,
reuse count, matched role, sample flag and extracted land-cover classes and
buffer shares.

`data/site_year_drought.csv`: site-year rainfall, temperature, rainfall
anomaly and standardized anomaly (`rain_z_tza`), and the primary drought
flags. Alternative drought definitions in the reproduction scripts define
onsets as drought years with no drought in the two preceding years, onset
years 2003-2022, at least five years between onsets at a site:
site-percentile drought is `site_rainfall_mm` at or below the site's own
20th percentile; standardized-anomaly drought is `rain_z_tza` at or below
its pooled 20th percentile (-0.832).

`data/point_year_vegetation.csv`: annual point-level EVI/NDVI used to
reconstruct resistance under those alternative definitions; pair-events
without point values at t-2, t-1 and t are coverage-restricted out, as in
the paper.
