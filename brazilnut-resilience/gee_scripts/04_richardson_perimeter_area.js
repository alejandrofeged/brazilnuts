/***************************************************************
 * Brazil Nut Resilience & Governance — RICHARDSON P-A REGRESSION
 *
 * Test A: classical Mandelbrot/Richardson fractal-dimension test
 * on governance-polygon boundaries.
 *
 *   For a set of shapes with fractal boundaries:
 *     P ∝ A^(D/2)
 *     log(P) = (D/2) · log(A) + const
 *
 *   Euclidean shapes (circle, square): D = 1, slope = 0.5
 *   Fractal shapes:                    D > 1, slope > 0.5
 *
 * Run the regression per governance type. Recover D from the
 * slope and compare across IT / PA_Nat / PA_Reserve / PA_Dept.
 * A significant difference in D across governance categories
 * means governance type imprints a distinct geometric signature
 * on the Amazonian landscape.
 *
 * This script does NOT reduce CRI over polygons. It only extracts
 * area and perimeter. Compute cost is trivial — expect <5 minutes
 * total for all four exports combined.
 ***************************************************************/

// --------------------------------------------------------------------
// 1. AOI
// --------------------------------------------------------------------
var amazonBasin = ee.FeatureCollection(
  'users/alejandrofeged/AmazonBasinLimits-master'
).geometry();

// --------------------------------------------------------------------
// 2. Governance layers
// --------------------------------------------------------------------
var table  = ee.FeatureCollection("projects/tda-reserva/assets/PA-Dept");
var table2 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Nat");
var table3 = ee.FeatureCollection("projects/tda-reserva/assets/PA-Reserve");
var table4 = ee.FeatureCollection("projects/tda-reserva/assets/RAISG-IT");

// --------------------------------------------------------------------
// 3. Extract P and A at two measurement scales
//
// Richardson's original argument: perimeter depends on the
// measurement rod. We report P measured at two tolerances:
//   - fine scale:  maxError =   500 m  (native RAISG resolution)
//   - coarse scale: 1 km simplification (aligned with CRI grain)
//
// Differing slopes between the two scales would be direct
// empirical evidence of scale-dependent fractal behavior.
// --------------------------------------------------------------------
var extractPA = function(typeName) {
  return function(f) {
    var g    = f.geometry();
    var gSim = g.simplify(1000);   // 1 km tolerance

    var areaFine  = g.area({maxError: 500});
    var perimFine = g.perimeter({maxError: 500});

    var areaCoarse  = gSim.area({maxError: 500});
    var perimCoarse = gSim.perimeter({maxError: 500});

    // Shape index at both scales, for completeness
    var siFine   = perimFine.divide(areaFine.multiply(Math.PI).sqrt().multiply(2));
    var siCoarse = perimCoarse.divide(areaCoarse.multiply(Math.PI).sqrt().multiply(2));

    return ee.Feature(null, {
      gov_type:         typeName,
      pais:             f.get('pais'),         // null for non-IT layers; safe
      area_km2_fine:    areaFine.divide(1e6),
      perim_km_fine:    perimFine.divide(1e3),
      shape_idx_fine:   siFine,
      area_km2_coarse:  areaCoarse.divide(1e6),
      perim_km_coarse:  perimCoarse.divide(1e3),
      shape_idx_coarse: siCoarse
    });
  };
};

// --------------------------------------------------------------------
// 4. Build per-type P-A tables (basin-filtered, sliver-dropped)
// --------------------------------------------------------------------
var prep = function(fc, typeName) {
  return fc.filterBounds(amazonBasin)
           .map(extractPA(typeName))
           .filter(ee.Filter.gte('area_km2_fine', 1));
};

var paIT    = prep(table4, 'IT');
var paPANat = prep(table2, 'PA_Nat');
var paPARes = prep(table3, 'PA_Reserve');
var paPADep = prep(table,  'PA_Dept');

print('Polygon counts — IT:',         paIT.size());
print('Polygon counts — PA_Nat:',     paPANat.size());
print('Polygon counts — PA_Reserve:', paPARes.size());
print('Polygon counts — PA_Dept:',    paPADep.size());

// --------------------------------------------------------------------
// 5. Merge all four into single CSV — small payload, one task
// --------------------------------------------------------------------
var paAll = paIT.merge(paPANat).merge(paPARes).merge(paPADep);

print('Total polygons for Richardson test:', paAll.size());

var cols = ['gov_type', 'pais',
            'area_km2_fine',   'perim_km_fine',   'shape_idx_fine',
            'area_km2_coarse', 'perim_km_coarse', 'shape_idx_coarse'];

Export.table.toDrive({
  collection:  paAll,
  description: 'Richardson_PerimArea_AllGov',
  fileFormat:  'CSV',
  selectors:   cols
});

// --------------------------------------------------------------------
// R-side analysis (not for GEE, notes only):
//
// 1. Read CSV. Filter area_km2_fine >= 1 (already done server-side).
// 2. For each gov_type, fit:
//      lm(log(perim_km_fine) ~ log(area_km2_fine))
//      lm(log(perim_km_coarse) ~ log(area_km2_coarse))
//    Report slope b, 95 % CI, adjusted R², n.
//    Fractal dimension D = 2 * b.
// 3. Test H0: slope_i = 0.5 (Euclidean) with a t-test on
//    (b - 0.5) / SE(b). Reject → polygon set is fractal.
// 4. Test H0: slope_IT = slope_PA_Nat etc. via interaction term:
//      lm(log(P) ~ log(A) * gov_type)
//    Interaction coefficients test governance-level differences
//    in fractal dimension.
// 5. Report fine vs coarse slopes. If coarse < fine, the boundary
//    is scale-dependent — direct Richardson-coastline evidence.
// --------------------------------------------------------------------
