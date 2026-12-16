// ============================================================================
// Tanzania protected-area drought paper -- land-cover extraction at matched
// inside/outside points (Google Earth Engine, JavaScript Code Editor).
//
// The matched-point coordinates and extracted ESA WorldCover classes used in
// the paper are in data/matched_points.csv. This script is provided so the
// extraction can be repeated or extended (e.g. historical MCD12Q1 classes)
// from those points in Google Earth Engine.
//
// INPUT ASSET (see LandCover_Run_Instructions.md):
//   Point FeatureCollection, one feature per matched point, with properties
//     pid      (unique point id, e.g. rdd5_0010945)   [required]
//     site_id  (WDPA site id)                          [strongly recommended]
//     pair_id  (matched-pair id)                       [strongly recommended]
//     inside   (1 = inside PA, 0 = outside control)    [strongly recommended]
//   Geometry = point location (lon/lat, EPSG:4326). Any extra properties
//   are carried through to the export unchanged.
//
// PRODUCTS
//   * MODIS MCD12Q1.061, band LC_Type1 (IGBP), 500 m, annual:
//     2001, 2010, 2020 and the latest year available in the collection
//     (printed to the Console; 2024 in the current catalogue).
//     Cropland = 12, cropland/natural-vegetation mosaic = 14,
//     urban/built-up = 13.
//   * ESA WorldCover 10 m, band Map: 2020 (v100) and 2021 (v200, latest).
//     Cropland = 40, built-up = 50. NOTE: v100 and v200 use different
//     algorithms; do not treat 2020->2021 differences as land-cover change.
//
// OUTPUT: one CSV row per point (Drive export, see CONFIG) with the class,
// label and cropland/urban flags for every product/year, neighbourhood
// cropland/urban shares (MCD12Q1 within 1 km; WorldCover within 500 m),
// and ever/always/changed summary flags. Merge back to the analysis data
// on `pid`.
// ============================================================================

// ------------------------------- CONFIG ------------------------------------
// 1) Replace with your uploaded point asset id.
var POINTS_ASSET = 'projects/YOUR_PROJECT/assets/tanzania_matched_points';

// 2) Drive export destination.
var EXPORT_FOLDER = 'tanzania_pa_landcover';
var EXPORT_NAME = 'tanzania_points_landcover';

// 3) Optional SECONDARY check (site-polygon vs 2 km external-buffer land-cover
//    composition). This is ecological/contextual only -- it does not replace
//    the point-level extraction above. Leave false unless you have uploaded
//    a polygon asset with one feature per site_id.
var RUN_POLYGON_BUFFER_CHECK = false;
var POLYGONS_ASSET = 'projects/YOUR_PROJECT/assets/tanzania_site_polygons';

// ------------------------------- INPUT -------------------------------------
var points = ee.FeatureCollection(POINTS_ASSET)
  .map(function (f) {
    var coords = f.geometry().coordinates();
    return f.set({lon: coords.get(0), lat: coords.get(1)});
  });

print('Points loaded:', points.size());
print('First point (check pid / site_id / pair_id / inside):', points.first());
print('Inside values (expect 0 and 1):', points.aggregate_histogram('inside'));
print('Distinct site_id values:', points.aggregate_count_distinct('site_id'));

// --------------------------- LAND-COVER IMAGES -----------------------------
var mcd = ee.ImageCollection('MODIS/061/MCD12Q1');

function igbpImage(year) {
  return ee.Image(mcd.filterDate(year + '-01-01', (year + 1) + '-01-01').first())
    .select('LC_Type1')
    .rename('lc_igbp_' + year);
}

var latestMcd = ee.Image(mcd.sort('system:time_start', false).first());
var latestYear = ee.Date(latestMcd.get('system:time_start')).get('year');
print('Latest MCD12Q1 year in collection (exported as *_latest):', latestYear);

var igbp2001 = igbpImage(2001);
var igbp2010 = igbpImage(2010);
var igbp2020 = igbpImage(2020);
var igbpLatest = latestMcd.select('LC_Type1').rename('lc_igbp_latest');

var esa2020 = ee.ImageCollection('ESA/WorldCover/v100').first()
  .select('Map').rename('lc_esa_2020');
var esa2021 = ee.ImageCollection('ESA/WorldCover/v200').first()
  .select('Map').rename('lc_esa_2021');  // latest WorldCover year

// Point sampling. scale=10 so the 10 m WorldCover pixel containing the point
// is returned; the 500 m MCD12Q1 value is the pixel containing the point.
var pointStack = igbp2001.addBands([igbp2010, igbp2020, igbpLatest, esa2020, esa2021]);
var sampled = pointStack.sampleRegions({
  collection: points,
  scale: 10,
  tileScale: 4,
  geometries: false
});
print('Points sampled (should equal points loaded):', sampled.size());

// --------------------- NEIGHBOURHOOD COMPOSITION ---------------------------
// Binary cropland/mosaic/urban bands, averaged over a buffer around each
// point (= share of buffer area in that class). MCD12Q1: 1 km buffer at its
// native 500 m scale. WorldCover: 500 m buffer aggregated at 50 m.
function binaryBands(img, band, prefix, cropVal, mosaicVal, urbanVal) {
  var bands = [
    img.select(band).eq(cropVal).rename(prefix + '_crop_share'),
    img.select(band).eq(urbanVal).rename(prefix + '_urban_share')
  ];
  if (mosaicVal !== null) {
    bands.push(img.select(band).eq(mosaicVal).rename(prefix + '_mosaic_share'));
  }
  return ee.Image.cat(bands).toFloat();
}

var mcdShareStack = ee.Image.cat([
  binaryBands(igbp2001, 'lc_igbp_2001', 'share1km_igbp_2001', 12, 14, 13),
  binaryBands(igbp2010, 'lc_igbp_2010', 'share1km_igbp_2010', 12, 14, 13),
  binaryBands(igbp2020, 'lc_igbp_2020', 'share1km_igbp_2020', 12, 14, 13),
  binaryBands(igbpLatest, 'lc_igbp_latest', 'share1km_igbp_latest', 12, 14, 13)
]);
var esaShareStack = ee.Image.cat([
  binaryBands(esa2020, 'lc_esa_2020', 'share500m_esa_2020', 40, null, 50),
  binaryBands(esa2021, 'lc_esa_2021', 'share500m_esa_2021', 40, null, 50)
]);

function bufferShares(image, radiusM, scaleM) {
  var buffers = points.map(function (f) {
    return ee.Feature(f.geometry().buffer(radiusM), {pid: f.get('pid')});
  });
  return image.reduceRegions({
    collection: buffers,
    reducer: ee.Reducer.mean(),
    scale: scaleM,
    tileScale: 4
  });
}

function joinByPid(left, right) {
  var joined = ee.Join.inner('left', 'right').apply(
    left, right,
    ee.Filter.equals({leftField: 'pid', rightField: 'pid'}));
  return joined.map(function (f) {
    var l = ee.Feature(f.get('left'));
    var r = ee.Feature(f.get('right'));
    return l.copyProperties(r, r.propertyNames().remove('pid'));
  });
}

var withShares = joinByPid(
  joinByPid(sampled, bufferShares(mcdShareStack, 1000, 500)),
  bufferShares(esaShareStack, 500, 50));
print('Rows after buffer-share joins (should equal points loaded):', withShares.size());

// --------------------------- FLAGS AND LABELS ------------------------------
var IGBP_LABELS = ee.Dictionary({
  '1': 'Evergreen needleleaf forest', '2': 'Evergreen broadleaf forest',
  '3': 'Deciduous needleleaf forest', '4': 'Deciduous broadleaf forest',
  '5': 'Mixed forest', '6': 'Closed shrubland', '7': 'Open shrubland',
  '8': 'Woody savanna', '9': 'Savanna', '10': 'Grassland',
  '11': 'Permanent wetland', '12': 'Cropland', '13': 'Urban/built-up',
  '14': 'Cropland/natural mosaic', '15': 'Snow/ice',
  '16': 'Barren/sparsely vegetated', '17': 'Water', '-1': 'No data'
});
var ESA_LABELS = ee.Dictionary({
  '10': 'Tree cover', '20': 'Shrubland', '30': 'Grassland', '40': 'Cropland',
  '50': 'Built-up', '60': 'Bare/sparse vegetation', '70': 'Snow/ice',
  '80': 'Permanent water', '90': 'Herbaceous wetland', '95': 'Mangrove',
  '100': 'Moss/lichen', '-1': 'No data'
});

function numOrMinus1(f, prop) {
  var v = f.get(prop);
  return ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(v, null), -1, v));
}

var result = withShares.map(function (f) {
  var out = f.set('mcd_latest_year', latestYear);
  var igbpSuffixes = ['2001', '2010', '2020', 'latest'];
  var cropAny = ee.Number(0), cropOrUrbanAny = ee.Number(0);
  igbpSuffixes.forEach(function (s) {
    var v = numOrMinus1(f, 'lc_igbp_' + s);
    var crop = v.eq(12), mosaic = v.eq(14), urban = v.eq(13);
    var props = {};
    props['label_igbp_' + s] = IGBP_LABELS.get(v.format(), 'Unknown');
    props['crop_igbp_' + s] = crop;
    props['mosaic_igbp_' + s] = mosaic;
    props['urban_igbp_' + s] = urban;
    props['crop_or_mosaic_igbp_' + s] = crop.or(mosaic);
    props['crop_or_urban_igbp_' + s] = crop.or(urban);
    props['crop_mosaic_or_urban_igbp_' + s] = crop.or(mosaic).or(urban);
    out = out.set(props);
    cropAny = cropAny.or(crop);
    cropOrUrbanAny = cropOrUrbanAny.or(crop.or(urban));
  });
  ['2020', '2021'].forEach(function (s) {
    var v = numOrMinus1(f, 'lc_esa_' + s);
    var eprops = {};
    eprops['label_esa_' + s] = ESA_LABELS.get(v.format(), 'Unknown');
    eprops['crop_esa_' + s] = v.eq(40);
    eprops['urban_esa_' + s] = v.eq(50);
    eprops['crop_or_urban_esa_' + s] = v.eq(40).or(v.eq(50));
    out = out.set(eprops);
  });
  return out.set({
    crop_igbp_ever: cropAny,
    crop_or_urban_igbp_ever: cropOrUrbanAny,
    igbp_class_changed_2001_latest:
      numOrMinus1(f, 'lc_igbp_2001').neq(numOrMinus1(f, 'lc_igbp_latest')),
    // Cross-product agreement in the overlapping year (2020).
    crop_agree_2020: numOrMinus1(f, 'lc_igbp_2020').eq(12)
      .eq(numOrMinus1(f, 'lc_esa_2020').eq(40)),
    urban_agree_2020: numOrMinus1(f, 'lc_igbp_2020').eq(13)
      .eq(numOrMinus1(f, 'lc_esa_2020').eq(50))
  });
});

// Quick Console summaries to sanity-check before exporting.
print('First 5 result rows:', result.limit(5));
['crop_igbp_2001', 'crop_or_urban_igbp_2001', 'crop_or_urban_igbp_ever',
 'crop_esa_2021', 'urban_esa_2021', 'crop_or_urban_esa_2021'].forEach(function (p) {
  print(p + ' = 1, inside:', result.filter(ee.Filter.and(
    ee.Filter.eq('inside', 1), ee.Filter.eq(p, 1))).size(),
    ' outside:', result.filter(ee.Filter.and(
    ee.Filter.eq('inside', 0), ee.Filter.eq(p, 1))).size());
});

// -------------------------------- EXPORT -----------------------------------
var selectors = [
  'pid', 'site_id', 'pair_id', 'inside', 'lon', 'lat', 'mcd_latest_year',
  'lc_igbp_2001', 'label_igbp_2001', 'crop_igbp_2001', 'mosaic_igbp_2001',
  'urban_igbp_2001', 'crop_or_mosaic_igbp_2001', 'crop_or_urban_igbp_2001',
  'crop_mosaic_or_urban_igbp_2001',
  'lc_igbp_2010', 'label_igbp_2010', 'crop_igbp_2010', 'mosaic_igbp_2010',
  'urban_igbp_2010', 'crop_or_mosaic_igbp_2010', 'crop_or_urban_igbp_2010',
  'crop_mosaic_or_urban_igbp_2010',
  'lc_igbp_2020', 'label_igbp_2020', 'crop_igbp_2020', 'mosaic_igbp_2020',
  'urban_igbp_2020', 'crop_or_mosaic_igbp_2020', 'crop_or_urban_igbp_2020',
  'crop_mosaic_or_urban_igbp_2020',
  'lc_igbp_latest', 'label_igbp_latest', 'crop_igbp_latest', 'mosaic_igbp_latest',
  'urban_igbp_latest', 'crop_or_mosaic_igbp_latest', 'crop_or_urban_igbp_latest',
  'crop_mosaic_or_urban_igbp_latest',
  'lc_esa_2020', 'label_esa_2020', 'crop_esa_2020', 'urban_esa_2020',
  'crop_or_urban_esa_2020',
  'lc_esa_2021', 'label_esa_2021', 'crop_esa_2021', 'urban_esa_2021',
  'crop_or_urban_esa_2021',
  'crop_igbp_ever', 'crop_or_urban_igbp_ever', 'igbp_class_changed_2001_latest',
  'crop_agree_2020', 'urban_agree_2020',
  'share1km_igbp_2001_crop_share', 'share1km_igbp_2001_mosaic_share',
  'share1km_igbp_2001_urban_share',
  'share1km_igbp_2010_crop_share', 'share1km_igbp_2010_mosaic_share',
  'share1km_igbp_2010_urban_share',
  'share1km_igbp_2020_crop_share', 'share1km_igbp_2020_mosaic_share',
  'share1km_igbp_2020_urban_share',
  'share1km_igbp_latest_crop_share', 'share1km_igbp_latest_mosaic_share',
  'share1km_igbp_latest_urban_share',
  'share500m_esa_2020_crop_share', 'share500m_esa_2020_urban_share',
  'share500m_esa_2021_crop_share', 'share500m_esa_2021_urban_share'
];
Export.table.toDrive({
  collection: result,
  description: EXPORT_NAME,
  folder: EXPORT_FOLDER,
  fileNamePrefix: EXPORT_NAME,
  fileFormat: 'CSV',
  selectors: selectors
});
print('Export task created: open the Tasks tab and click RUN on "' + EXPORT_NAME + '".');

// ============================================================================
// OPTIONAL SECONDARY CHECK: site-polygon vs 2 km external-buffer composition.
// Contextual only. Large/overlapping designations (e.g. World Heritage over
// a national park) double-count land; interpret as site context, never as
// the matched-point land cover. Requires POLYGONS_ASSET (site_id + polygon).
// ============================================================================
if (RUN_POLYGON_BUFFER_CHECK) {
  var polygons = ee.FeatureCollection(POLYGONS_ASSET);
  var polyStack = ee.Image.cat([
    binaryBands(igbp2020, 'lc_igbp_2020', 'igbp2020', 12, 14, 13),
    binaryBands(esa2021, 'lc_esa_2021', 'esa2021', 40, null, 50)
  ]);
  var insideComp = polyStack.reduceRegions({
    collection: polygons.map(function (f) {
      return ee.Feature(f.geometry(), {site_id: f.get('site_id'), zone: 'inside_polygon'});
    }),
    reducer: ee.Reducer.mean(), scale: 100, tileScale: 4
  });
  var ringComp = polyStack.reduceRegions({
    collection: polygons.map(function (f) {
      var ring = f.geometry().buffer(2000).difference(f.geometry(), 100);
      return ee.Feature(ring, {site_id: f.get('site_id'), zone: 'buffer_0_2km_outside'});
    }),
    reducer: ee.Reducer.mean(), scale: 100, tileScale: 4
  });
  Export.table.toDrive({
    collection: insideComp.merge(ringComp),
    description: EXPORT_NAME + '_polygon_buffer_check',
    folder: EXPORT_FOLDER,
    fileNamePrefix: EXPORT_NAME + '_polygon_buffer_check',
    fileFormat: 'CSV'
  });
  print('Polygon/buffer check export task created (secondary, contextual only).');
}
