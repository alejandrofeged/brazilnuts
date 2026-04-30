# Brazil Nut Resilience & Fractal Governance — Amazon Basin

Replication materials for:

**Lozano, E., Feged-Rivadeneira, A., Escobedo, F. J., Thomas, E. H. (2026). Composite Resilience and Fractal Governance of Brazil Nut Landscapes: A Multi-Indicator and Geometric Assessment of Protected-Area Effectiveness Across the Amazon Basin.** *(under submission)*

## Overview

This repository contains the Google Earth Engine scripts, exported datasets, Python analysis code, and outputs used to build a multi-indicator Composite Resilience Index (CRI) for Brazil nut (*Bertholletia excelsa*) landscapes across the Amazon basin, and to evaluate the relationship between governance regime and resilience through propensity score matching and a basin-scale fractal analysis of 1,786 governance polygons.

Three headline findings:

1. After propensity score matching on accessibility covariates, the inside–outside difference in CRI disappears in the upper four quintiles of the resilience distribution.
2. In the lowest-resilience quintile, a significant variance asymmetry (Levene's *p* = 0.017; variance ratio ≈ 3.5×) indicates that formal protected-area designation is associated with bifurcated outcomes — some arrangements effectively buffer against stress, others function as paper parks.
3. Governance boundaries are demonstrably fractal, with regime-specific fractal dimensions (Indigenous Territories *D* = 1.111, National PAs *D* = 1.083, Departmental PAs *D* = 1.066; all *p* < 10⁻⁴). Boundary irregularity predicts within-polygon CRI variance (*p* = 0.005), consistent with edge-driven spillover of degradation.

## Repository structure

```
brazilnut-resilience/
├── README.md                    ← this file
├── LICENSE
├── requirements.txt             ← Python dependencies
├── manuscript/
│   └── Brazil_Nut_Resilience_v3_submit.docx
├── gee_scripts/                 ← Google Earth Engine JavaScript (paste into code editor)
│   ├── 01_composite_resilience_index.js    ← builds CRI, extracts covariates, exports
│   ├── 02_fractal_PA_exports.js            ← shape-index + CRI for PA polygons
│   ├── 03_fractal_IT_chunked.js            ← IT polygons, per-country chunked export
│   ├── 04_richardson_perimeter_area.js     ← perimeter-area extraction for Richardson test
│   └── 05_powerlaw_stress_sample.js        ← stratified sample of CRI/stress at 20k points
├── analysis/
│   └── analyze.py               ← Python pipeline: PSM, Richardson, shape-index, Levene, Moran's I
├── data/                        ← raw exports from GEE
│   ├── BrazilNuts_Enriched_PSM.csv
│   ├── FractalCRI_PA_{Nat,Dept,Reserve}.csv
│   └── FractalCRI_IT_{Bolivia,Brasil,Colombia,Ecuador,Guyana}.csv
├── figures/                     ← publication figures
│   ├── Figure2_PSM_Quintiles.png
│   ├── Figure4_Richardson.png
│   └── FigureS1_ShapeIndex.png
└── results/                     ← derived outputs referenced in manuscript
    ├── fractal_combined.csv
    ├── psm_matched.csv
    ├── richardson_results.csv
    └── levene_results.csv
```

## Dependencies

### Google Earth Engine

An Earth Engine account is required to run the scripts in `gee_scripts/`. The scripts read from the following user assets, which need to be present (or substituted with equivalent RAISG layers):

- `users/alejandrofeged/AmazonBasinLimits-master` — basin boundary
- `projects/tda-reserva/assets/RAISG-IT` — Indigenous Territories
- `projects/tda-reserva/assets/PA-Nat` — National PAs
- `projects/tda-reserva/assets/PA-Reserve` — Extractive reserves
- `projects/tda-reserva/assets/PA-Dept` — Departmental PAs
- `projects/tda-reserva/assets/brazilnuts` — Brazil nut tree locations

Public EE collections used (no auth beyond EE itself): MODIS MOD11A2, MOD17A2H; NASA-USDA HSL soil moisture; VIIRS DNB monthly; Sentinel-5P NRTI SO₂ and AER_AI; SRTM GL1; CHIRPS pentad; JRC GHSL Built Surface 2023A.

### Python

```bash
pip install -r requirements.txt
```

Requirements: `pandas`, `numpy`, `statsmodels`, `scikit-learn`, `scipy`, `matplotlib`, `seaborn`.

## Reproducing the analysis

### 1. Regenerate the exports from GEE

In the Earth Engine code editor, paste each script in turn and run `Export.table.toDrive()`:

- `01_composite_resilience_index.js` → `BrazilNuts_Enriched_PSM.csv`
- `02_fractal_PA_exports.js` → three files `FractalCRI_PA_{Nat,Dept,Reserve}.csv`
- `03_fractal_IT_chunked.js` → one file per country

Country names in the IT `pais` field must match exactly. Known-working strings: `Bolivia`, `Brasil`, `Colombia`, `Ecuador`, `Guyana`, `Venezuela`. The strings for Peru, Suriname, and French Guiana differ in the RAISG asset — run `print(table4.aggregate_array('pais').distinct())` to enumerate before editing the script's country list.

Expected export wall-clock: step 1 ≈ 1 min. Step 2 ≈ 10–20 min per file. Step 3 varies by country size; Brasil is longest.

### 2. Run the Python pipeline

```bash
cd analysis
python analyze.py
```

Reads from `../data/`, writes results to `../results/` and figures to `../figures/`. Run time: ~1 min on a modern laptop.

### 3. Outputs

`analyze.py` prints and saves:

- Richardson regression slopes and fractal dimensions by governance type (Table 2 in the manuscript).
- Shape-index regressions on CRI mean and variance (Section 3.6).
- Propensity score matching: pre- and post-matching covariate balance, 30 matched pairs.
- Quintile-stratified Wilcoxon and Levene's tests on the matched sample (Table 1).
- Kruskal-Wallis + pairwise Wilcoxon across governance types.
- Moran's I on CRI residuals with 999-draw permutation inference.

## Data

Raw exports in `data/` are GEE `Export.table.toDrive()` outputs, already cleaned of unnecessary attributes. Units:

- Areas in km²
- Perimeters in km
- Distances in meters
- Shape index is dimensionless (SI = P / (2√(πA)))
- CRI values are bounded approximately in [0, 1.8]

## Figures

All figures are saved at 300 DPI PNG and vector PDF.

- **Figure 2** — CRI quintile boxplot, full sample (a) and PSM-matched sample (b)
- **Figure 4** — Richardson perimeter-area regression per governance type with Euclidean reference
- **Figure S1** — Shape index vs within-polygon CRI mean and variance

Figures 1 (basin-scale composite map) and 3 (governance-signatures radar) are retained from the v2 manuscript draft and are not regenerated by `analyze.py`; see the accompanying manuscript for citations.

## Known limitations

Documented in Section 4.4 of the manuscript. The primary ones:

1. **Analytical sample n = 96** for the PSM analysis. The 96-point sample is a subset of the full Brazil nut inventory, restricted to locations with complete multi-sensor and covariate coverage. A defensive-unmasking refinement is expected to expand the analytical sample to ~400 locations in a forthcoming update.
2. **Missing IT countries** in the fractal analysis (Peru, Suriname, French Guiana). Consequence of a string-match issue in the RAISG `pais` field.
3. **Significant spatial autocorrelation** in CRI residuals (Moran's I = 0.175, *p* = 0.001). Treated here with cluster-robust reporting; spatial-lag modeling is deferred to a follow-up.

## License

Code under MIT License (see `LICENSE`). Data released under Creative Commons CC-BY-4.0, subject to any upstream licensing constraints from the original data providers (RAISG, MODIS, NASA-USDA, VIIRS, Sentinel-5P, SRTM, CHIRPS, JRC GHSL).

## Contact

Corresponding author: Alejandro Feged-Rivadeneira (alejandrofeged@tec.mx).
