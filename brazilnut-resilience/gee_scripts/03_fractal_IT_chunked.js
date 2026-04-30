/***************************************************************
 * Brazil Nut Resilience & Governance — IT FRACTAL (CHUNKED)
 *
 * Handles the 6,608 Indigenous Territory polygons that hung the
 * monolithic export. Two-part fix:
 *
 *   (1) SIMPLIFICATION. Each IT polygon is simplified to 1 km
 *       vertex tolerance before any reduction runs. This aligns
 *       the boundary measurement scale with the 5 km native
 *       resolution of the CRI (Richardson coastline principle:
 *       perimeter is resolution-dependent, so measurement scale
 *       of the boundary and of the process must match).
 *       Side benefit: vertex counts drop 10–50×, compute is much
 *       lighter, shape index becomes more statistically stable.
 *
 *   (2) PER-COUNTRY CHUNKING. One export per country. If one
 *       hangs, the others still finish. Countries with few TIs
 *       finish in minutes; Brazil, Peru, Colombia will take
 *       longer but remain individually tractable.
 *
 * Run this AFTER the three small exports (PA_Nat, PA_Reserve,
 * PA_Dept) have submitted. Those take precedence on compute.
 ***************************************************************/

// --------------------------------------------------------------------
// 1. AOI and periods
// --------------------------------------------------------------------
var amazonBasin = ee.FeatureCollection(
  'users/alejandrofeged/AmazonBasinLimits-master'
).geometry();
var geometry = amazonBasin;

var baselineStart  = '2016-01-01';
var baselineEnd    = '2022-12-31';
var newPeriodStart = '2023-01-01';
var newPeriodEnd   = '2025-12-31';

// --------------------------------------------------------------------
// 2. Helpers
// --------------------------------------------------------------------
function getStdDev(collectionId, bandName, startDate, endDate) {
  return ee.ImageCollection(collectionId)
    .filterDate(startDate, endDate)
    .filterBounds(geometry)
    .select(bandName)
    .reduce(ee.Reducer.stdDev());
}

function getStdDevWithFallback(collectionId, bandName, newStart, newEnd, fbStart, fbEnd) {
  var newColl = ee.ImageCollection(collectionId)
    .filterDate(newStart, newEnd)
    .filterBounds(geometry)
    .select(bandName);
  return ee.Image(ee.Algorithms.If(
    newColl.size().gt(0),
    newColl.reduce(ee.Reducer.stdDev()),
    getStdDev(collectionId, bandName, fbStart, fbEnd)
  ));
}

// --------------------------------------------------------------------
// 3. Rebuild CRI (identical to v3 pipeline)
// --------------------------------------------------------------------
var lstDiff = getStdDevWithFallback("MODIS/006/MOD11A2", "LST_Day_1km",
    newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
    .subtract(getStdDev("MODIS/006/MOD11A2", "LST_Day_1km", baselineStart, baselineEnd));

var soilDiff = getStdDevWithFallback("NASA_USDA/HSL/soil_moisture", "ssm",
    newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
    .subtract(getStdDev("NASA_USDA/HSL/soil_moisture", "ssm", baselineStart, baselineEnd));

var gppDiff = getStdDevWithFallback("MODIS/006/MOD17A2H", "Gpp",
    newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
    .subtract(getStdDev("MODIS/006/MOD17A2H", "Gpp", baselineStart, baselineEnd));

var nlDiff = getStdDev("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG", "avg_rad",
                       newPeriodStart, newPeriodEnd)
    .subtract(getStdDev("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG", "avg_rad",
                        baselineStart, baselineEnd))
    .focal_max(5000, 'circle', 'meters');

var so2Diff = getStdDev("COPERNICUS/S5P/NRTI/L3_SO2", "SO2_column_number_density",
                        newPeriodStart, newPeriodEnd)
    .subtract(getStdDev("COPERNICUS/S5P/NRTI/L3_SO2", "SO2_column_number_density",
                        baselineStart, baselineEnd));

var aaiDiff = getStdDev("COPERNICUS/S5P/NRTI/L3_AER_AI", "absorbing_aerosol_index",
                        newPeriodStart, newPeriodEnd)
    .subtract(getStdDev("COPERNICUS/S5P/NRTI/L3_AER_AI", "absorbing_aerosol_index",
                        baselineStart, baselineEnd));

var envStress = ee.Image.cat(
  lstDiff.unitScale(-5, 5),
  soilDiff.unitScale(-0.02, 0.02),
  gppDiff.unitScale(-5, 5)
).reduce('mean');

var humanStress = ee.Image.cat(
  nlDiff.unitScale(-20, 20),
  so2Diff.unitScale(-0.001, 0.001),
  aaiDiff.unitScale(-0.1, 0.1)
).reduce('mean');

var resilience = ee.Image(1)
  .subtract(envStress.add(humanStress).multiply(0.5))
  .pow(0.5)
  .rename('cri');

// --------------------------------------------------------------------
// 4. Load IT and simplify geometries at 1 km tolerance
// --------------------------------------------------------------------
var table4 = ee.FeatureCollection("projects/tda-reserva/assets/RAISG-IT");

// Simplify: reduces vertex count, aligns with 5 km CRI resolution.
// maxError applies to the ee.Algorithms.If inside geometry operators
// but simplify() takes its own tolerance argument directly.
var simplifyPoly = function(f) {
  return f.setGeometry(f.geometry().simplify(1000)); // 1 km tolerance
};

var itSimplified = table4.filterBounds(amazonBasin).map(simplifyPoly);

// --------------------------------------------------------------------
// 5. Attach shape metrics AFTER simplification
// --------------------------------------------------------------------
var addShapeMetrics = function(f) {
  var geom  = f.geometry();
  var area  = geom.area({maxError: 500});
  var perim = geom.perimeter({maxError: 500});
  var shapeIndex = perim.divide(
    area.multiply(Math.PI).sqrt().multiply(2)
  );
  return f.set({
    gov_type:     'IT',
    area_km2:     area.divide(1e6),
    perimeter_km: perim.divide(1e3),
    shape_index:  shapeIndex
  });
};

var itWithShape = itSimplified
  .map(addShapeMetrics)
  .filter(ee.Filter.gte('area_km2', 1));   // drop slivers <1 km²

print('IT polygon count after simplify + sliver filter:', itWithShape.size());

// --------------------------------------------------------------------
// 6. Per-country chunked exports
//
// Country list drawn from RAISG-IT 'pais' field. Each gets its own
// export task. Countries with no ITs will error the export silently;
// in practice the 9 countries below cover the entire RAISG basin.
// --------------------------------------------------------------------
var countries = [
  'Brasil',        // most TIs
  'Peru',
  'Colombia',
  'Bolivia',
  'Venezuela',
  'Ecuador',
  'Guyana',
  'Suriname',
  'Guayana Francesa'
];

var reducer = ee.Reducer.mean().combine({
  reducer2: ee.Reducer.stdDev(),
  sharedInputs: true
});

var exportCols = ['gov_type', 'pais', 'codigo_tis', 'nombre',
                  'area_km2', 'perimeter_km', 'shape_index',
                  'mean', 'stdDev'];

// Diagnostic: print per-country counts so you can see the split
// BEFORE submitting all tasks. Useful for deciding task order.
countries.forEach(function(ctry) {
  var subset = itWithShape.filter(ee.Filter.eq('pais', ctry));
  print('IT count — ' + ctry + ':', subset.size());
});

// Build and queue one export per country
countries.forEach(function(ctry) {
  var subset = itWithShape.filter(ee.Filter.eq('pais', ctry));

  var reduced = resilience.reduceRegions({
    collection: subset,
    reducer:    reducer,
    scale:      10000,   // 10 km — consistent with PA_* exports
    tileScale:  8
  });

  // Country suffix for filename: replace spaces with underscores
  var tag = ctry.replace(/ /g, '_');

  Export.table.toDrive({
    collection:  reduced,
    description: 'FractalCRI_IT_' + tag,
    fileFormat:  'CSV',
    selectors:   exportCols
  });
});

// --------------------------------------------------------------------
// Submission strategy (what to do in the Tasks panel):
//
// 1. Submit small countries first: Guyana, Suriname, Guayana Francesa,
//    Ecuador. These will finish in a few minutes each and confirm the
//    pipeline works.
// 2. Then: Venezuela, Bolivia, Colombia. Medium size.
// 3. Last: Peru, Brasil. These are the biggest. Let them run overnight.
//
// If any single country hangs past 2 hours, kill it. You can decide
// later whether to report missing coverage for that country or
// re-attempt with tighter simplification (2 km tolerance in step 4).
// --------------------------------------------------------------------
