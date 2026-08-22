# Transcriptomic Risk Score Improves Survival Stratification Across Cytogenetic Groups in AML

[![R](https://img.shields.io/badge/R-4.3+-blue.svg)](https://www.r-project.org/)
[![Dataset](https://img.shields.io/badge/Dataset-TCGA--LAML-green.svg)](https://portal.gdc.cancer.gov/projects/TCGA-LAML)
[![ASCO](https://img.shields.io/badge/ASCO-2024%20Abstract-red.svg)](https://www.researchgate.net/publication/405345540)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Submitted to Journal of Clinical Oncology (JCO)**  
> Presented at **ASCO 2024**  
> [ResearchGate preprint →](https://www.researchgate.net/publication/405345540_Can_transcriptome-based_risk_modeling_improve_survival_stratification_across_cytogenetic_groups_in_acute_myeloid_leukemia)

---

## Overview

Cytogenetic risk stratification (Favorable / Intermediate / Poor) is the cornerstone of AML prognostication under ELN guidelines, yet survival outcomes vary substantially *within* each cytogenetic group — suggesting unexploited biological heterogeneity. This project derives a **LASSO-based transcriptomic risk score** from the TCGA-LAML cohort (n=172) and demonstrates that it:

- Significantly stratifies survival **independently within each cytogenetic subgroup**
- Improves the concordance index from **0.69 → 0.82** over clinical variables alone
- Yields a likelihood ratio test χ² = 98.7 (p < 2.2×10⁻¹⁶)
- Identifies immune dysregulation (leukocyte differentiation, T-cell activation, LPS response) as a hallmark of high transcriptomic risk

---

## Key Results

### Model Performance

| Model | C-index | LRT χ² | p-value |
|---|---|---|---|
| Clinical only (age + gender + cytogenetics) | 0.69 | — | — |
| Clinical + transcriptomic risk score | 0.82 | 98.7 | <2.2×10⁻¹⁶ |

### Subgroup Kaplan-Meier Results

| Cytogenetic Group | Log-rank p | Direction |
|---|---|---|
| Poor | 0.0075 | High score → worse OS |
| Intermediate/Normal | <0.0001 | High score → worse OS |
| Favorable | 0.00072 | High score → worse OS |

### Top GOBP Terms Enriched in High-Risk AML

| Pathway | Key genes |
|---|---|
| Regulation of leukocyte differentiation | ZC3H12A, VNN1, HCLS1 |
| Negative regulation of immune response | LGALS9, PTPN6, FGL2 |
| CD4+ T-cell activation | STAT6, IL12RB1, ZBTB7B |
| Response to LPS / bacterial molecules | NLRP3, MYD88, CASP1 |

---

## Figures

<p align="center">
  <img src="figures/Fig1_KM_Poor_Cytogenetic_Risk.jpg" width="500"/>
  <br><em>Figure 1: Kaplan-Meier curves within Poor cytogenetic risk AML (p=0.0075)</em>
</p>

<p align="center">
  <img src="figures/Fig2_KM_Intermediate_Normal_Cytogenetic_Risk.jpg" width="500"/>
  <br><em>Figure 2: Kaplan-Meier curves within Intermediate/Normal cytogenetic risk AML (p<0.0001)</em>
</p>

<p align="center">
  <img src="figures/Fig3_KM_Favorable_Cytogenetic_Risk.jpg" width="500"/>
  <br><em>Figure 3: Kaplan-Meier curves within Favorable cytogenetic risk AML (p=0.00072)</em>
</p>

<p align="center">
  <img src="figures/Fig4_GO_Enrichment_High_Risk_AML.jpg" width="600"/>
  <br><em>Figure 4: GO Biological Process enrichment in high-risk vs low-risk AML</em>
</p>

---

## Repository Structure

```
aml-transcriptomic-risk/
├── README.md
├── requirements.R
├── LICENSE
├── .gitignore
│
├── R/
│   ├── 00_config.R              # Packages, seed, output directory
│   ├── 01_build_risk_score.R    # Adjusted Cox screen + LASSO risk score
│   ├── 02_survival_models.R     # KM plots + Cox model comparison
│   ├── 03_deg_go.R              # DEG analysis + GOBP enrichment
│   └── 04_nested_cv.R           # Nested CV for unbiased C-index estimate
│
├── data/
│   ├── README.md                # Data access instructions (no patient data uploaded)
│   ├── expression.csv           # [NOT INCLUDED — see data/README.md]
│   └── clinical.csv             # [NOT INCLUDED — see data/README.md]
│
├── figures/
│   ├── Fig1_KM_Poor_Cytogenetic_Risk.jpg
│   ├── Fig2_KM_Intermediate_Normal_Cytogenetic_Risk.jpg
│   ├── Fig3_KM_Favorable_Cytogenetic_Risk.jpg
│   └── Fig4_GO_Enrichment_High_Risk_AML.jpg
│
└── results/
    └── summary_statistics.csv
```

---

## Methods

### Dataset
- **TCGA-LAML**: 172 AML patients, gene expression microarray
- Access via GDC Data Portal (dbGaP phs000178) or cBioPortal
- Endpoint: Overall survival (days)
- Cytogenetic risk: CALGB classification (Favorable / Intermediate / Poor)

### Pipeline

**Step 1 — Adjusted Cox gene screen**
Each gene tested in a multivariable Cox model adjusted for age, gender, and cytogenetic risk. Top 500 genes by p-value passed to LASSO.

**Step 2 — LASSO survival regression**
10-fold cross-validated LASSO (lambda.1se) applied to scaled expression of pre-screened genes. Non-zero coefficients form the transcriptomic signature.

**Step 3 — Risk scoring**
Patient-level transcriptomic risk score = linear predictor from LASSO model. Patients split at median into High/Low risk.

**Step 4 — Survival analysis**
- Kaplan-Meier curves + log-rank test (overall + per cytogenetic subgroup)
- Cox model: clinical-only vs clinical + transcriptomic score
- C-index and likelihood ratio test for model comparison

**Step 5 — DEG + GOBP enrichment**
limma DEG analysis (High vs Low risk). clusterProfiler GOBP enrichment on significant DEGs (FDR<0.05, |logFC|≥1).

**Step 6 — Nested cross-validation**
5-fold outer / 10-fold inner nested CV for unbiased C-index estimation.

---

## Getting Started

### 1. Clone
```bash
git clone https://github.com/Amith-paruchuri/aml-transcriptomic-risk.git
cd aml-transcriptomic-risk
```

### 2. Install packages
```r
source("requirements.R")
```

### 3. Add data
Download TCGA-LAML from GDC or cBioPortal and format as described in `data/README.md`.

### 4. Run pipeline
```r
source("R/01_build_risk_score.R")
source("R/02_survival_models.R")
source("R/03_deg_go.R")
source("R/04_nested_cv.R")   # optional — slower
```

---

## Citation

```bibtex
@article{paruchuri2024aml,
  title   = {Can transcriptome-based risk modeling improve survival stratification
             across cytogenetic groups in acute myeloid leukemia?},
  author  = {Paruchuri, Amith},
  journal = {Journal of Clinical Oncology},
  year    = {2024},
  url     = {https://www.researchgate.net/publication/405345540}
}
```

---

## Author

**Amith Paruchuri**  
MBBS Intern, All India Institute of Medical Sciences (AIIMS), New Delhi  
Remote Researcher, Madabhushi Lab, Emory University  
Khorana Scholar, Harvard Medical School  
Co-founder, Aterenex

---

## Important Notes

- This repository contains the **analytical pipeline** only
- Patient-level data is controlled-access via dbGaP — do not upload to public repos
- The pipeline is a reproducible reconstruction of the reported methods

---

## License

MIT License — see [LICENSE](LICENSE) for details.
