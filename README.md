# PER2–TP53 Circadian–Oncogenic Axis: Integrative In Silico Analysis

**Manuscript:** An Integrative In Silico Analysis of the PER2–TP53 Axis in Circadian–Oncogenic Regulation in Breast Carcinogenesis  
**Journal:** BEU Fen Bilimleri Dergisi  
**Author:** İlkay Civelek  

---

## Overview

This repository contains all Python scripts used in the manuscript. The analysis integrates:
- Protein–protein interaction (PPI) network analysis via STRING v12.0
- Network centrality metrics (degree, betweenness, closeness, eigenvector)
- Permutation testing for statistical robustness
- TCGA-BRCA transcriptomic validation
- Pathway enrichment analysis via Enrichr

---

## Repository Structure

```
├── scripts/
│   ├── 01_biomart_annotation.py       # Ensembl/BioMart GO and phenotype annotation
│   ├── 02_ppi_network.py              # STRING PPI network construction and visualization
│   ├── 03_centrality_metrics.py       # Network centrality metrics (4 metrics + community detection)
│   ├── 04_permutation_test.py         # Permutation test for PER2 centrality significance
│   ├── 05_tcga_analysis.py            # TCGA-BRCA mRNA expression and survival analysis
│   ├── 06_pathway_enrichment.py       # Enrichr pathway enrichment analysis
│   └── 07_cna_analysis.py             # Copy-number alteration analysis (TCGA-BRCA)
├── data/
│   └── string_network_data.json       # STRING v12.0 PPI data (14-gene panel)
├── results/
│   └── pathway_enrichment_results.csv # Pathway enrichment results
└── README.md
```

---

## Software Requirements

```
Python 3.x
networkx==3.x
pandas>=1.5
numpy>=1.23
matplotlib>=3.6
seaborn>=0.12
scipy>=1.9
lifelines>=0.27
requests>=2.28
```

Install all dependencies:
```bash
pip install networkx pandas numpy matplotlib seaborn scipy lifelines requests
```

---

## Data Sources

| Data | Source | Version/Date |
|------|--------|-------------|
| Gene annotations | Ensembl BioMart | v110 (GRCh38) |
| PPI interactions | STRING-DB | v12.0 |
| mRNA expression | TCGA-BRCA via cBioPortal | RNA-Seq V2 RSEM |
| Somatic mutations | TCGA-BRCA via cBioPortal | MAF |
| Clinical data | TCGA-BRCA via cBioPortal | — |
| Pathway databases | Enrichr | KEGG 2021, Reactome 2022, GO BP 2023, WikiPathways 2023 |

### Downloading TCGA-BRCA Data

1. Go to: https://www.cbioportal.org/study/summary?id=brca_tcga
2. Query genes: `PER2 TP53 BRCA1 BRCA2 CHEK2 PER1 PER3 CLOCK ARNTL CRY1 CRY2 MYC CCND1 CDKN1A`
3. Download:
   - `mRNA expression (RNA Seq V2 RSEM)` → Tab Delimited Format
   - `Mutations` → Tab Delimited Format
   - Clinical data from: https://www.cbioportal.org/study/clinicalData?id=brca_tcga

---

## Reproducibility

All analyses use a fixed random seed (`seed = 42`) for reproducibility.  
Results may vary slightly depending on Enrichr database version at time of query.

---

## Citation

If you use this code, please cite:  
Civelek İ. An Integrative In Silico Analysis of the PER2–TP53 Axis in Circadian–Oncogenic Regulation in Breast Carcinogenesis. *BEU Fen Bilimleri Dergisi*, 2026.

---

## License

MIT License — free to use with attribution.
