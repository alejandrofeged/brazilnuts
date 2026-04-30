/***************************************************************
 * Brazil Nut Resilience & Governance — GEE script v3
 *
 * Adds to v2:
 *   1. Biophysical + accessibility covariates at each tree point
 *      (elevation, slope, precipitation, distance to built-up)
 *      → enables propensity score matching in R
 *   2. Per-indicator export for mechanistic decomposition
 *      (6 stress layers + EnvDeg + HumanFoot + CRI)
 *   3. Fine-grained governance classification
 *      (IT / PA-Nat / PA-Reserve / PA-Dept / Unprotected)
 *   4. Longitude / latitude columns for Moran’s I + GWR in R
 *   5. Fractal boundary analysis per governance polygon
 *      (shape index vs. within-polygon CRI mean & SD)
 ***************************************************************/

// --------------------------------------------------------------------
// 1. Define AOI: Amazon Basin
// --------------------------------------------------------------------
var amazonBasin = ee.FeatureCollection('users/alejandrofeged/AmazonBasinLimits-master').geometry();
var geometry = amazonBasin;
Map.centerObject(amazonBasin, 5);
Map.addLayer(amazonBasin, {color: 'blue'}, 'Amazon Basin');

// --------------------------------------------------------------------
// 2. Periods
// --------------------------------------------------------------------
var baselineStart = '2016-01-01';
var baselineEnd   = '2022-12-31';
var newPeriodStart = '2023-01-01';
var newPeriodEnd   = '2025-12-31';

// --------------------------------------------------------------------
// 3. Helper functions
// --------------------------------------------------------------------
function getStdDev(collectionId, bandName, startDate, endDate) {
  var ic = ee.ImageCollection(collectionId)
            .filterDate(startDate, endDate)
            .filterBounds(geometry)
            .select(bandName);
  return ic.reduce(ee.Reducer.stdDev());
}

function getStdDevWithFallback(collectionId, bandName, newStart, newEnd, fallbackStart, fallbackEnd) {
  var newColl = ee.ImageCollection(collectionId)
                  .filterDate(newStart, newEnd)
                  .filterBounds(geometry)
                  .select(bandName);
  var newCount = newColl.size();
  var newStd = ee.Image(ee.Algorithms.If(
    newCount.gt(0),
    newColl.reduce(ee.Reducer.stdDev()),
    getStdDev(collectionId, bandName, fallbackStart, fallbackEnd)
  ));
  return newStd;
}

function normalizeDiff(image, minVal, maxVal) {
  return image.subtract(minVal)
              .divide(maxVal - minVal)
              .clamp(0, 1);
}

// --------------------------------------------------------------------
// 4. Standard-deviation differences (new vs baseline)
// --------------------------------------------------------------------
var lstDiff = getStdDevWithFallback("MODIS/006/MOD11A2", "LST_Day_1km", newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
                .subtract(getStdDev("MODIS/006/MOD11A2", "LST_Day_1km", baselineStart, baselineEnd));

var soilDiff = getStdDevWithFallback("NASA_USDA/HSL/soil_moisture", "ssm", newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
                 .subtract(getStdDev("NASA_USDA/HSL/soil_moisture", "ssm", baselineStart, baselineEnd));

var gppDiff = getStdDevWithFallback("MODIS/006/MOD17A2H", "Gpp", newPeriodStart, newPeriodEnd, baselineStart, baselineEnd)
                .subtract(getStdDev("MODIS/006/MOD17A2H", "Gpp", baselineStart, baselineEnd));

var nlDiff = getStdDev("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG", "avg_rad", newPeriodStart, newPeriodEnd)
               .subtract(getStdDev("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG", "avg_rad", baselineStart, baselineEnd))
               .focal_max(5000, 'circle', 'meters');

var so2Diff = getStdDev("COPERNICUS/S5P/NRTI/L3_SO2", "SO2_column_number_density", newPeriodStart, newPeriodEnd)
                .subtract(getStdDev("COPERNICUS/S5P/NRTI/L3_SO2", "SO2_column_number_density", baselineStart, baselineEnd));

var aaiDiff = getStdDev("COPERNICUS/S5P/NRTI/L3_AER_AI", "absorbing_aerosol_index", newPeriodStart, newPeriodEnd)
                .subtract(getStdDev("COPERNICUS/S5P/NRTI/L3_AER_AI", "absorbing_aerosol_index", baselineStart, baselineEnd));

// --------------------------------------------------------------------
// 5. Biosocial Heterogeneity Index
// --------------------------------------------------------------------
var lstNorm = normalizeDiff(lstDiff, -10, 10);
var soilNorm = normalizeDiff(soilDiff, -0.05, 0.05);
var gppNorm = normalizeDiff(gppDiff, -5, 5);
var envDegradation = lstNorm.add(soilNorm).add(gppNorm).divide(3).rename('EnvDegradation');

var nlNorm = normalizeDiff(nlDiff, -20, 20);
var so2Norm = normalizeDiff(so2Diff, -0.001, 0.001);
var aaiNorm = normalizeDiff(aaiDiff, -0.1, 0.1);
var humanFootprint = nlNorm.add(so2Norm).add(aaiNorm).divide(3).rename('HumanFootprint');

// --------------------------------------------------------------------
// 6. Composite Resilience
// --------------------------------------------------------------------
var envStress = ee.Image.cat(lstDiff.unitScale(-5, 5),
                             soilDiff.unitScale(-0.02, 0.02),
                             gppDiff.unitScale(-5, 5)).reduce('mean');
var humanStress = ee.Image.cat(nlDiff.unitScale(-20, 20),
                               so2Diff.unitScale(-0.001, 0.001),
                               aaiDiff.unitScale(-0.1, 0.1)).reduce('mean');
var resilience = ee.Image(1).subtract(envStress.add(humanStress).multiply(0.5))
                            .pow(0.5).rename('CompositeResilience');

Map.addLayer(resilience, {min: 0, max: 1,
  palette: ['red','orange','yellow','lightgreen','darkgreen']},
  'Composite Resilience');

// --------------------------------------------------------------------
// 7. Assets — protected-area and tree layers
// --------------------------------------------------------------------
var bactrisPoints = ee.FeatureCollection('projects/tda-reserva/assets/Bactris_points');
var bexelsa       = ee.Image('projects/tda-reserva/assets/Bexelsa');
var brazilnuts    = ee.FeatureCollection('projects/tda-reserva/assets/brazilnuts');

var table  = ee.FeatureCollection("projects/tda-reserva/assets/PA-Dept");
var table2 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Nat");
var table3 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Reserve");
var table4 = ee.FeatureCollection("projects/tda-reserva/assets/RAISG-IT");

Map.addLayer(bexelsa.updateMask(bexelsa.select('b1').gt(0)),
  {bands:['b1'],min:0,max:255,palette:['white','green']},'Bexelsa (>0 Mask)');
Map.addLayer(brazilnuts, {color:'orange'},'Brazilnut Trees');
Map.addLayer(bactrisPoints,{color:'yellow'},'Bactris Points');
Map.addLayer(table,{color:'purple'},'PA Dept',false);
Map.addLayer(table2,{color:'green'},'PA Nat',false);
Map.addLayer(table3,{color:'cyan'},'PA Reserve',false);
Map.addLayer(table4,{color:'pink'},'RAISG IT',false);

// ====================================================================
// NEW — SECTION A. ACCESSIBILITY & BIOPHYSICAL COVARIATES
// Purpose: build per-tree covariates for propensity score matching.
// This directly addresses the "remoteness, not governance" confound.
// ====================================================================

// Terrain (SRTM 30 m; resampled on-the-fly when sampled at 5 km)
var srtm      = ee.Image('USGS/SRTMGL1_003');
var elevation = srtm.rename('elevation_m');
var slope     = ee.Terrain.slope(srtm).rename('slope_deg');

// Mean annual precipitation over baseline period (CHIRPS pentad, mm)
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/PENTAD')
               .filterDate(baselineStart, '2023-01-01')
               .select('precipitation');
var nYears = 7;  // 2016–2022
var meanAnnualPrecip = chirps.sum().divide(nYears).rename('precip_mm_yr');

// Accessibility proxy: distance (m) to nearest built-up pixel
// GHSL 2023A built surface, 2020 epoch, 100 m resolution
var builtSurface = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/2020')
                     .select('built_surface');
// Threshold: >100 m² built per 100×100 m pixel = a bona fide settlement cell
var builtMask    = builtSurface.gt(100).selfMask();
var costSurface  = ee.Image(1);  // uniform cost → cumulativeCost returns Euclidean m
var distToBuilt  = costSurface.cumulativeCost({
  source: builtMask,
  maxDistance: 200000   // cap at 200 km (covers basin interior)
}).unmask(200000)       // points beyond cap get sentinel value, not masked
  .rename('dist_to_built_m');

Map.addLayer(distToBuilt, {min:0, max:150000, palette:['white','gray','black']},
             'Distance to Built-up (m)', false);

// ====================================================================
// NEW — SECTION B. MULTI-BAND STACK FOR MECHANISTIC DECOMPOSITION
// Each of the six raw std-dev difference layers is exported alongside
// the composites so the R-side analysis can redo PCA, weighting
// sensitivity, and radar decomposition without returning to GEE.
// ====================================================================
// Unmask each std-dev diff layer at 0 so that points where a given
// collection has no coverage (e.g., soil moisture post-2022, sparse
// S5P days) are retained with "no change" rather than dropped by
// sampleRegions. Also defensively unmask elevation and slope.
var lstStd  = lstDiff.unmask(0).rename('lst_stdev_diff');
var soilStd = soilDiff.unmask(0).rename('soil_stdev_diff');
var gppStd  = gppDiff.unmask(0).rename('gpp_stdev_diff');
var nlStd   = nlDiff.unmask(0).rename('nl_stdev_diff');
var so2Std  = so2Diff.unmask(0).rename('so2_stdev_diff');
var aaiStd  = aaiDiff.unmask(0).rename('aai_stdev_diff');
var elevU   = elevation.unmask(0);
var slopeU  = slope.unmask(0);

var fullStack = ee.Image.cat([
  resilience,
  envDegradation,
  humanFootprint,
  lstStd, soilStd, gppStd,
  nlStd, so2Std, aaiStd,
  elevU, slopeU, meanAnnualPrecip, distToBuilt
]);

// ====================================================================
// NEW — SECTION C. SAMPLE STACK AT BRAZIL NUT POINTS
// Scale 5 km matches the CRI kernel; accessibility values are thus
// neighborhood-averaged, which is the right grain for matching on
// landscape context rather than exact tree location.
// ====================================================================
// DIAGNOSTIC: compare these two numbers.
// If they match → no masking dropouts, asset is your true n.
// If sampled < total → masking is dropping points; report the gap
// so we know which bands still need defensive unmasking.
print('Brazil nut asset size (total):', brazilnuts.size());

var nutsSampled = fullStack.sampleRegions({
  collection: brazilnuts,
  scale: 5000,
  geometries: true,
  tileScale: 4
});

print('Sampled point count (post-sampleRegions):', nutsSampled.size());

// ====================================================================
// NEW — SECTION D. FINE-GRAINED GOVERNANCE CLASSIFICATION
// Priority (overlap handled hierarchically):
//   IT > PA-Nat > PA-Reserve > PA-Dept > Unprotected
// Rationale: Indigenous Territories have primacy under ILO 169 / UNDRIP
// and tend to reflect the functional governance regime on the ground.
// ====================================================================
var assignGovernance = function(point) {
  var inIT       = table4.filterBounds(point.geometry()).size().gt(0);
  var inPANat    = table2.filterBounds(point.geometry()).size().gt(0);
  var inPAReserv = table3.filterBounds(point.geometry()).size().gt(0);
  var inPADept   = table.filterBounds(point.geometry()).size().gt(0);

  var govType = ee.Algorithms.If(inIT, 'IT',
                ee.Algorithms.If(inPANat, 'PA_Nat',
                ee.Algorithms.If(inPAReserv, 'PA_Reserve',
                ee.Algorithms.If(inPADept, 'PA_Dept', 'Unprotected'))));

  var inAnyRA = inIT.or(inPANat).or(inPAReserv).or(inPADept);

  return point.set({
    in_IT:         inIT,
    in_PA_Nat:     inPANat,
    in_PA_Reserve: inPAReserv,
    in_PA_Dept:    inPADept,
    in_RA_any:     inAnyRA,
    governance_type: govType
  });
};
var nutsWithGovernance = nutsSampled.map(assignGovernance);

// ====================================================================
// NEW — SECTION E. EXTRACT LON/LAT FOR SPATIAL ANALYSIS IN R
// Required for Moran's I, GWR, and spatial regression.
// ====================================================================
var addCoords = function(feature) {
  var coords = feature.geometry().coordinates();
  return feature.set({
    longitude: ee.List(coords).get(0),
    latitude:  ee.List(coords).get(1)
  });
};
var nutsFinal = nutsWithGovernance.map(addCoords);

print('Enriched tree sample (first 5):', nutsFinal.limit(5));

// ====================================================================
// NEW — SECTION F. EXPORT ENRICHED TREE-LEVEL TABLE
// This CSV is the input for the R pipeline:
//   (1) MatchIt PSM on elevation+slope+precip+dist_to_built
//   (2) Wilcoxon + Levene on matched pairs, by quintile
//   (3) Kruskal–Wallis + Dunn across the 5 governance categories
//   (4) GWR (GWmodel or spgwr) with InsideRA + covariates
//   (5) Moran's I on residuals (spdep)
// ====================================================================
Export.table.toDrive({
  collection: nutsFinal,
  description: 'BrazilNuts_Enriched_PSM',
  fileFormat: 'CSV',
  selectors: [
    'longitude', 'latitude',
    'CompositeResilience', 'EnvDegradation', 'HumanFootprint',
    'lst_stdev_diff', 'soil_stdev_diff', 'gpp_stdev_diff',
    'nl_stdev_diff',  'so2_stdev_diff',  'aai_stdev_diff',
    'elevation_m', 'slope_deg', 'precip_mm_yr', 'dist_to_built_m',
    'governance_type', 'in_RA_any',
    'in_IT', 'in_PA_Nat', 'in_PA_Reserve', 'in_PA_Dept'
  ]
});

// ====================================================================
// NEW — SECTION G. FRACTAL BOUNDARY ANALYSIS  (OPTIMIZED v2)
//
// For each governance polygon, compute:
//   - Area (km²)
//   - Perimeter (km)
//   - Shape index  SI = P / (2 · √(π·A))
//        1.0 for a perfect circle; higher values = more irregular /
//        fractal-like boundary; a proxy for fractal dimension of the
//        outline at the resolution of the polygon geometry.
//   - Within-polygon CRI mean and standard deviation
//
// Hypothesis (to test in R): polygons with higher shape index —
// i.e. more complex, edge-heavy boundaries — show lower mean CRI
// and/or higher CRI variance due to increased exposure to spillover
// degradation from neighboring unprotected land. This directly
// operationalizes the fractal-geography framing in §4.3 of the MS.
//
// Optimization notes (v2 vs v1):
//   - Replaces per-polygon map(reduceRegion) with a single native
//     reduceRegions(plural) call over the merged collection.
//     Expected speed-up: ~10×.
//   - Pre-filters each governance layer to the basin (filterBounds)
//     to drop any polygons outside the AOI.
//   - Drops sliver polygons (< 1 km²) that produce unstable shape
//     indices and waste compute.
//   - Uses CRI renamed to 'cri' so reduceRegions output columns are
//     'cri_mean' and 'cri_stdDev' (note camelCase on the second).
// ====================================================================

// Attach geometric shape metrics to each polygon (server-side, cheap)
var addShapeMetrics = function(typeName) {
  return function(poly) {
    var geom  = poly.geometry();
    var area  = geom.area({maxError: 100});       // m²
    var perim = geom.perimeter({maxError: 100});  // m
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

// Filter each governance layer to the basin and attach shape metrics
var govIT    = table4.filterBounds(amazonBasin).map(addShapeMetrics('IT'));
var govPANat = table2.filterBounds(amazonBasin).map(addShapeMetrics('PA_Nat'));
var govPARes = table3.filterBounds(amazonBasin).map(addShapeMetrics('PA_Reserve'));
var govPADep = table.filterBounds(amazonBasin).map(addShapeMetrics('PA_Dept'));

// Merge all governance polygons into one collection
var govAll = govIT.merge(govPANat).merge(govPARes).merge(govPADep);

// Drop sliver polygons (< 1 km²). These produce extreme shape indices
// and rarely contain enough CRI pixels for stable stats anyway.
govAll = govAll.filter(ee.Filter.gte('area_km2', 1));

print('Governance polygon count (post-filter):', govAll.size());

// BATCHED CRI reduction — native reduceRegions, one call, all polygons.
// Output property names from the combined reducer are: cri_mean, cri_stdDev
var criForStats = resilience.rename('cri');

var fractalAll = criForStats.reduceRegions({
  collection: govAll,
  reducer: ee.Reducer.mean().combine({
    reducer2: ee.Reducer.stdDev(),
    sharedInputs: true
  }),
  scale: 5000,
  tileScale: 4
});

print('Fractal-boundary sample (first 10):', fractalAll.limit(10));

Export.table.toDrive({
  collection: fractalAll,
  description: 'Governance_FractalBoundary_CRI',
  fileFormat: 'CSV',
  selectors: ['gov_type', 'area_km2', 'perimeter_km',
              'shape_index', 'cri_mean', 'cri_stdDev']
});

// --------------------------------------------------------------------
// Legacy exports kept for compatibility with previous runs
// --------------------------------------------------------------------
var nutsWithResilience = resilience.sampleRegions({
  collection: brazilnuts,
  properties: [],
  scale: 5000,
  geometries: true
});
var nutsWithFlags = nutsWithResilience.map(function(point) {
  var isInRAISG = table4.filterBounds(point.geometry()).size().gt(0);
  return point.set('in_RA', isInRAISG);
});
Export.table.toDrive({
  collection: nutsWithFlags,
  description: 'BrazilNuts_Resilience_RA_legacy',
  fileFormat: 'CSV'
});

// --------------------------------------------------------------------
// Diagnostic prints
// --------------------------------------------------------------------
print('Environmental Degradation Index:', envDegradation);
print('Human Footprint Index:', humanFootprint);
print('Composite Resilience:', resilience);
print('StdDev Diff Layers:', {LST: lstDiff, Soil: soilDiff, GPP: gppDiff,
                              NL: nlDiff, SO2: so2Diff, AAI: aaiDiff});
