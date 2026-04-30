/***************************************************************
 * Brazil Nut Resilience & Governance — POWER-LAW STRESS TEST
 *
 * Test C: does the distribution of environmental/anthropogenic
 * stress follow a power law, and does governance modify this?
 *
 *   Null in classical statistics: stress values are Gaussian or
 *   log-normal around a mean (characteristic scale exists).
 *
 *   Fractal-process hypothesis: stress propagation is scale-free,
 *   so the complementary CDF decays as
 *       P(stress > x) ~ x^(-α)
 *
 *   Governance hypothesis: governance imposes a characteristic
 *   scale, cutting the heavy tail. Tested by fitting power-law,
 *   log-normal, and exponential candidates to stress distributions
 *   inside vs outside governance units. If the outside distribution
 *   is power-law but the inside distribution is log-normal or
 *   truncated, governance is literally breaking scale symmetry.
 *
 * Sampling strategy:
 *   - 20,000 stratified random points across the Amazon basin
 *   - 10,000 inside RAISG (any governance type)
 *   - 10,000 outside
 *   - Each point carries CRI, EnvDeg, HumanFoot, and each of the
 *     six raw std-dev difference layers — so we can fit
 *     distributions on stress *components*, not just the composite
 *
 * Output is one CSV — tractable, fast (expect <10 min).
 ***************************************************************/

// --------------------------------------------------------------------
// 1. AOI and periods (identical to other scripts)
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

function normalizeDiff(image, minVal, maxVal) {
  return image.subtract(minVal).divide(maxVal - minVal).clamp(0, 1);
}

// --------------------------------------------------------------------
// 3. Rebuild stress layers + CRI (same pipeline as v3)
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

var lstNorm  = normalizeDiff(lstDiff,  -10, 10);
var soilNorm = normalizeDiff(soilDiff, -0.05, 0.05);
var gppNorm  = normalizeDiff(gppDiff,  -5, 5);
var envDegradation = lstNorm.add(soilNorm).add(gppNorm).divide(3)
                            .rename('EnvDegradation');

var nlNorm  = normalizeDiff(nlDiff,  -20, 20);
var so2Norm = normalizeDiff(so2Diff, -0.001, 0.001);
var aaiNorm = normalizeDiff(aaiDiff, -0.1, 0.1);
var humanFootprint = nlNorm.add(so2Norm).add(aaiNorm).divide(3)
                           .rename('HumanFootprint');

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
  .rename('CompositeResilience');

// Unmask raw layers so sampling doesn't drop points
var lstStd  = lstDiff.unmask(0).rename('lst_stdev_diff');
var soilStd = soilDiff.unmask(0).rename('soil_stdev_diff');
var gppStd  = gppDiff.unmask(0).rename('gpp_stdev_diff');
var nlStd   = nlDiff.unmask(0).rename('nl_stdev_diff');
var so2Std  = so2Diff.unmask(0).rename('so2_stdev_diff');
var aaiStd  = aaiDiff.unmask(0).rename('aai_stdev_diff');

// --------------------------------------------------------------------
// 4. Build an "inside RAISG" mask image for stratified sampling
// --------------------------------------------------------------------
var table  = ee.FeatureCollection("projects/tda-reserva/assets/PA-Dept");
var table2 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Nat");
var table3 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Reserve");
var table4 = ee.FeatureCollection("projects/tda-reserva/assets/RAISG-IT");

var allRA = table.merge(table2).merge(table3).merge(table4);

// Rasterize: 1 = inside any RAISG designation, 0 = outside
var insideRA = ee.Image.constant(0)
  .paint(allRA, 1)
  .clip(amazonBasin)
  .rename('inside_RA')
  .toByte();

// --------------------------------------------------------------------
// 5. Multi-band stack for sampling
// --------------------------------------------------------------------
var stack = ee.Image.cat([
  resilience,
  envDegradation,
  humanFootprint,
  lstStd, soilStd, gppStd,
  nlStd, so2Std, aaiStd,
  insideRA
]);

// --------------------------------------------------------------------
// 6. Stratified random sample
//
// 10,000 points inside RAISG + 10,000 outside = 20,000 total.
// Scale 5 km matches the native CRI kernel. Seed fixed for
// reproducibility.
// --------------------------------------------------------------------
var sample = stack.stratifiedSample({
  numPoints:  10000,     // per stratum
  classBand:  'inside_RA',
  region:     amazonBasin,
  scale:      5000,
  seed:       42,
  geometries: true,
  tileScale:  4
});

print('Sample size (total):', sample.size());

// --------------------------------------------------------------------
// 7. Add lon/lat for R-side spatial diagnostics
// --------------------------------------------------------------------
var addCoords = function(f) {
  var c = f.geometry().coordinates();
  return f.set({
    longitude: ee.List(c).get(0),
    latitude:  ee.List(c).get(1)
  });
};
var sampleFinal = sample.map(addCoords);

// --------------------------------------------------------------------
// 8. Export
// --------------------------------------------------------------------
Export.table.toDrive({
  collection:  sampleFinal,
  description: 'PowerLaw_StressSample_20k',
  fileFormat:  'CSV',
  selectors:   [
    'longitude', 'latitude',
    'inside_RA',
    'CompositeResilience', 'EnvDegradation', 'HumanFootprint',
    'lst_stdev_diff', 'soil_stdev_diff', 'gpp_stdev_diff',
    'nl_stdev_diff',  'so2_stdev_diff',  'aai_stdev_diff'
  ]
});

// --------------------------------------------------------------------
// R-side analysis (notes, not GEE code):
//
// library(poweRlaw)
// df <- read.csv('PowerLaw_StressSample_20k.csv')
//
// For each variable X in c('EnvDegradation', 'HumanFootprint',
// 'lst_stdev_diff', ..., 'aai_stdev_diff'), and for each stratum
// (inside_RA == 1 vs 0):
//
//   1. Work with strictly positive values. For stress components
//      that can be negative, take abs() or shift by minimum.
//
//   2. Fit continuous power-law:  m_pl  <- conpl$new(x)
//      xmin_opt <- estimate_xmin(m_pl)
//      m_pl$setXmin(xmin_opt)
//      alpha <- m_pl$pars
//
//   3. Fit log-normal:  m_ln <- conlnorm$new(x); m_ln$setXmin(xmin_opt)
//      estimate_pars(m_ln)
//
//   4. Fit exponential:  m_exp <- conexp$new(x); similarly.
//
//   5. Likelihood-ratio test:  compare_distributions(m_pl, m_ln)
//      Returns statistic and p-value; positive statistic favors
//      power-law, negative favors log-normal.
//
//   6. Bootstrap goodness of fit:  bootstrap_p(m_pl, no_of_sims=1000)
//      p > 0.1 indicates power-law is not rejected.
//
// Report table with columns: variable, stratum, n, xmin, alpha,
// LR_vs_lognormal, p_bootstrap_pl. Look for the pattern:
//
//   - Outside RAISG: alpha significant, p_bootstrap_pl > 0.1
//   - Inside RAISG:  log-normal wins the LR test
//
// If that pattern holds for any stress component, the claim
// "governance breaks scale symmetry" is empirically grounded and
// can go in a results subsection. Even if only HumanFootprint
// shows this (very plausible — anthropogenic activity is known
// to be heavy-tailed across many systems), that alone is a
// publishable finding.
// --------------------------------------------------------------------
