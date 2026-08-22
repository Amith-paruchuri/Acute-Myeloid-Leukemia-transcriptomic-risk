# Data

This directory is intentionally empty. Do NOT upload controlled-access or patient-level data to a public GitHub repository.

## Required inputs

### expression.csv
- Rows: genes (HGNC symbols)
- Columns: patient/sample IDs
- First column name: `gene`
- Values: normalized, log-transformed expression values

### clinical.csv
Required columns:
```
patient_id
os_time_days
os_event          (1 = death, 0 = censored)
age
gender
cytogenetic_risk  (Favorable / Intermediate / Poor)
```

## Data access
TCGA-LAML data is available via:
- [GDC Data Portal](https://portal.gdc.cancer.gov/projects/TCGA-LAML)
- [dbGaP phs000178](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000178)
- [cBioPortal TCGA AML](https://www.cbioportal.org/study/summary?id=laml_tcga)
