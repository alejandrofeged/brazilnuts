<p align="center"><img src="assets/banner.svg" alt="Brazil nut resilience and fractal governance in the Amazon basin" width="100%"></p>

<p align="center">
<img src="https://img.shields.io/badge/status-under%20review-000000?style=flat-square" alt="Status: under review">
<img src="https://img.shields.io/badge/code-Earth%20Engine%20%C2%B7%20Python-000000?style=flat-square" alt="Code: Earth Engine and Python">
<img src="https://img.shields.io/badge/license-MIT%20code%20%C2%B7%20CC%20BY%204.0%20data-000000?style=flat-square" alt="License: MIT code, CC BY 4.0 data">
</p>

Replication materials for **Lozano, Feged-Rivadeneira, Escobedo and Thomas (2026). Composite Resilience and Fractal Governance of Brazil Nut Landscapes: a multi-indicator and geometric assessment of protected-area effectiveness across the Amazon basin** (under review).

A multi-indicator Composite Resilience Index for Brazil nut (*Bertholletia excelsa*) landscapes, built in Google Earth Engine, and two tests of whether governance regime matters: propensity score matching inside and outside protected areas, and a basin-scale fractal analysis of 1,786 governance polygons.

Headline findings:

1. After matching on accessibility, the inside-outside difference in resilience disappears in the upper four quintiles.
2. In the lowest quintile, protected areas show about 3.5 times the variance (Levene p = 0.017): some arrangements buffer stress, others behave as paper parks.
3. Governance boundaries are fractal, with regime-specific dimensions (Indigenous Territories D = 1.111, national protected areas 1.083, departmental 1.066), and boundary irregularity predicts within-polygon variance in resilience (p = 0.005).

## Contents

Everything lives in [`brazilnut-resilience/`](brazilnut-resilience/), with its own [detailed README](brazilnut-resilience/README.md): five Earth Engine scripts, the Python analysis pipeline, the exported data, figures and results. Known limitations are listed there.

## License

Code MIT; data CC BY 4.0, subject to the terms of the upstream providers.

<p><img src="https://raw.githubusercontent.com/alejandrofeged/alejandrofeged/main/assets/remolinos-banda.jpg" alt="" width="100%"></p>
<p align="center">Part of <a href="https://github.com/alejandrofeged">github.com/alejandrofeged</a> · <a href="https://alejandrofeged.netlify.app/">alejandrofeged.netlify.app</a></p>
