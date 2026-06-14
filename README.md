# TMB and MSI Precision Stratification

Pan-cancer analysis of tumour mutational burden (TMB) thresholds and microsatellite instability (MSI) using the MSK-IMPACT 50K clinical sequencing cohort.

## Repository Contents

| File | Description |
|---|---|
| `02_tmb_thresholds_and_stratification.R` | Cancer-type-specific TMB threshold optimization and four-group TMB/MSI stratification |
| `03_figure_generation.R` | Publication-quality figures for TMB/MSI combined biomarker analysis |

## Key Features

- Cancer-specific TMB threshold optimization (beyond universal TMB≥10 cutoff)
- Four-group stratification: TMB-H/MSI-H, TMB-H/MSS, TMB-L/MSI-H, TMB-L/MSS
- Combined TMB + mutational signature Cox models
- Pan-cancer forest plots of TMB prognostic effects

## Data Source

MSK-IMPACT 50K (Bandlamudi et al., *Cancer Cell* 2026)
- cBioPortal: https://www.cbioportal.org/study/summary?id=msk_impact_50k_2026

## Author

Wenjie Cai (蔡文杰), Department of Radiation Oncology, First Hospital of Quanzhou Affiliated to Fujian Medical University
