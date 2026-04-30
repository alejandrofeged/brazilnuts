/***************************************************************
 * Brazil Nut Resilience & Governance — FRACTAL BOUNDARY ONLY
 *
 * Standalone script. Paste-and-run AFTER killing all previously
 * running tasks in the GEE Tasks panel.
 *
 * What this does and nothing else:
 *   - Rebuilds the CRI (same pipeline as v3, identical values)
 *   - Computes, for each governance polygon:
 *       area (km²), perimeter (km), shape index, CRI mean, CRI sd
 *   - Exports FOUR separate CSVs, one per governance type.
 *
 * Why chunked exports:
 *   One monolithic export over 7,289 polygons hung for >8 hours.
 *   Splitting by gov type means:
 *     (a) if one chunk fails, the others still finish
 *     (b) each chunk is small enough that GEE can plan and cache
 *     (c) failures are diagnosable from the console
 *
 * Why scale = 10 km (vs 5 km in v3):
 *   For polygon-level aggregation of a 5 km-native index, 10 km
 *   pixels are statistically appropriate and ~4× cheaper. Moving
 *   from 5 km to 10 km does not affect the fractal-geography test
 *   (the hypothesis is about polygon shape vs within-polygon mean
 *   and sd; both are robust to modest resolution coarsening).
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
// 3. Rebuild CRI (same pipeline as v3)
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
// 4. Governance layers
// --------------------------------------------------------------------
var table  = ee.FeatureCollection("projects/tda-reserva/assets/PA-Dept");
var table2 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Nat");
var table3 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Reserve");
var table4 = ee.FeatureCollection("projects/tda-reserva/assets/RAISG-IT");

// --------------------------------------------------------------------
// 5. Attach shape metrics (server-side, cheap)
// --------------------------------------------------------------------
var addShapeMetrics = function(typeName) {
  return function(poly) {
    var geom  = poly.geometry();
    var area  = geom.area({maxError: 500});       // m²  (500 m ok for 10 km scale)
    var perim = geom.perimeter({maxError: 500});  // m
    var shapeIndex = perim.divide(
      area.multiply(Math.PI).sqrt().multiply(2)
    );
    return ee.Feature(geom, {
      gov_type:     typeName,
      area_km2:     area.divide(1e6),
      perimeter_km: perim.divide(1e3),
      shape_index:  shapeIndex
    });
  };
};

// --------------------------------------------------------------------
// 6. Build per-type governance collections, filtered to basin,
//    with sliver polygons (<1 km²) dropped.
// --------------------------------------------------------------------
var prepGov = function(fc, typeName) {
  return fc.filterBounds(amazonBasin)
           .map(addShapeMetrics(typeName))
           .filter(ee.Filter.gte('area_km2', 1));
};

var govIT    = prepGov(table4, 'IT');
var govPANat = prepGov(table2, 'PA_Nat');
var govPARes = prepGov(table3, 'PA_Reserve');
var govPADep = prepGov(table,  'PA_Dept');

print('Polygon counts — IT:',        govIT.size());
print('Polygon counts — PA_Nat:',    govPANat.size());
print('Polygon counts — PA_Reserve:',govPARes.size());
print('Polygon counts — PA_Dept:',   govPADep.size());

// --------------------------------------------------------------------
// 7. Fractal + CRI stats: ONE reduceRegions per governance type
// --------------------------------------------------------------------
var reducer = ee.Reducer.mean().combine({
  reducer2: ee.Reducer.stdDev(),
  sharedInputs: true
});

var fractalIT = resilience.reduceRegions({
  collection: govIT,
  reducer:    reducer,
  scale:      10000,     // 10 km — appropriate for polygon-level stats
  tileScale:  8          // higher tileScale = more parallel tiles, safer on memory
});

var fractalPANat = resilience.reduceRegions({
  collection: govPANat,
  reducer:    reducer,
  scale:      10000,
  tileScale:  8
});

var fractalPARes = resilience.reduceRegions({
  collection: govPARes,
  reducer:    reducer,
  scale:      10000,
  tileScale:  8
});

var fractalPADep = resilience.reduceRegions({
  collection: govPADep,
  reducer:    reducer,
  scale:      10000,
  tileScale:  8
});

// --------------------------------------------------------------------
// 8. FOUR chunked exports. If any one hangs, kill just that one.
// --------------------------------------------------------------------
var exportCols = ['gov_type', 'area_km2', 'perimeter_km',
                  'shape_index', 'mean', 'stdDev'];

Export.table.toDrive({
  collection:  fractalIT,
  description: 'FractalCRI_IT',
  fileFormat:  'CSV',
  selectors:   exportCols
});

Export.table.toDrive({
  collection:  fractalPANat,
  description: 'FractalCRI_PA_Nat',
  fileFormat:  'CSV',
  selectors:   exportCols
});

Export.table.toDrive({
  collection:  fractalPARes,
  description: 'FractalCRI_PA_Reserve',
  fileFormat:  'CSV',
  selectors:   exportCols
});

Export.table.toDrive({
  collection:  fractalPADep,
  description: 'FractalCRI_PA_Dept',
  fileFormat:  'CSV',
  selectors:   exportCols
});
