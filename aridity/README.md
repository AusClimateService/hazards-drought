# Future Changes in Australian Aridity

This directory contains the analysis scripts used to
investigate projected changes in aridity across Australia.

The analysis uses high-resolution (5 km) dynamically
downscaled CMIP6 regional climate projections from the
Australian Climate Service (ACS).

## Analysis overview

The workflow includes:

1. Calculation of reference evapotranspiration (ET0).
2. Calculation of the UNEP aridity index.
3. Assessment of changes at global warming levels.
4. Analysis of aridity-class transitions.
5. Regional agricultural case studies.
6. Sensitivity to ET0 formulation and bias adjustment.

## Climate projections

The analysis uses regional projections from:

- BARPA-R
- CCAM-ACS
- NARCliM2.0
- Queensland Future Climate Projections

Two emissions scenarios are considered:

- SSP1-2.6
- SSP3-7.0

Changes are assessed at global warming levels of
1.5, 2 and 3 degrees Celsius.

## Reference evapotranspiration

Two formulations are evaluated:

- Standard FAO-56 Penman-Monteith.
- CO2-responsive Penman-Monteith following Yang et al. (2019).

The PET calculation scripts are located in `../pet/`.

## Bias adjustment

The analysis compares two bias-adjustment approaches:

- Quantile Mapping for Extremes (QME).
- Multivariate Recursive Nested Bias Correction (MRNBC).

## Reference datasets

Historical evaluations use:

- BARRA-R2
- Australian Water Outlook

## Reproducing the analysis

The scripts were developed for execution on the
NCI Gadi high-performance computing system.

[Add execution order, required datasets and environment.]

## Associated publication

Hoffmann et al. (in preparation).

Future changes in Australian aridity.

Journal of Southern Hemisphere Earth Systems Science.

## Previous NCRA workflow

The aridity workflow associated with Australia's first
National Climate Risk Assessment (2025) is preserved
under the Git tag:

`ncra-2025-aridity-v1.0`

## Citation

[Add publication DOI and software release DOI when available.]
