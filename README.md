# Integrative analysis of ATAC-seq and RNA-seq through machine learning identifies 10 signature genes for breast cancer intrinsic subtypes

> *Conducted as an M.S. student in the **Biomedical Data Science Lab**, **Department of Bioinformatics & Life Science**, Soongsil University.*

[![Biology](https://img.shields.io/badge/MDPI-Biology%202024-6C63FF?style=flat-square)](https://doi.org/10.3390/biology13100799)
[![DOI](https://img.shields.io/badge/DOI-10.3390%2Fbiology13100799-3EC6E0?style=flat-square)](https://doi.org/10.3390/biology13100799)
![R](https://img.shields.io/badge/R-4.4.1-276DC3?style=flat-square&logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-3.9.12-3776AB?style=flat-square&logo=python&logoColor=white)

<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="./assets/graphical_abstract_dark.svg">
  <img src="./assets/graphical_abstract_light.svg" width="900" alt="RNA-seq and ATAC-seq analyzed with machine learning algorithms to classify Luminal A, Luminal B, Her2-enriched, and Basal-like subtypes">
</picture>

</div>

## Background

- Breast cancer is categorized into four main intrinsic subtypes (Luminal A, Luminal B, Her2-enriched, and Basal-like), and distinguishing between them is crucial for providing personalized treatment to patients.
- Systematic analyses exploring the connections between gene expression and chromatin accessibility, using bulk RNA-seq and ATAC-seq data together with machine learning algorithms, are lacking.
- **Goal**: develop a classification model for the intrinsic subtypes based on the integrative analysis of RNA-seq and ATAC-seq, identify the signature genes associated with the subtypes, and explore potential transcription factor binding sites (motif discovery).

## Repository Structure

| Folder | Language | Content |
|---|---|---|
| `01_integration_analysis` | R | Data integration, preprocessing, and integrative analysis of RNA-seq and ATAC-seq |
| `02_feature_selection` | Python | Feature selection |
| `03_model_selection` | Python | Model training and selection |
| `04_external_validation` | Python | External validation |
| `05_gene_enrichment_analysis` | R | Gene enrichment analysis |
| `06_motif_discovery` | R | Motif discovery |
| `environment.yaml` | – | Environment file |

> [!NOTE]
> Since some of the data files are limited to 25MB or less, the data used for the analysis has been uploaded as the gz file. Please decompress them before use.

## Data

Four bulk RNA-seq datasets and one bulk ATAC-seq peak dataset were used.

| Dataset | Data | Source | Used for |
|---|---|---|---|
| GDC TCGA-BRCA | Bulk RNA-seq, bulk ATAC-seq (peak) | [UCSC Xena](https://xenabrowser.net/datapages/) | Integrative analysis (68 matched patients); additional validation |
| [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) | Bulk RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/) | Model construction and evaluation (GPL11154); external validation (GPL18573) |
| [GSE81538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) | Bulk RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/) | External validation |
| [GSE135298](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135298) | Bulk RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/) | External validation |

## Analysis

- **R**: data integration, preprocessing, and integrative analysis between RNA-seq and ATAC-seq, gene enrichment analysis, and motif discovery
- **Python (Jupyter Notebook)**: feature selection, training, and external validation

The scripts, along with the input and output files for this analysis, have been uploaded to this repository.

## Installation

All analyses were implemented using R version 4.4.1 and Python 3.9.12 on a MacBook Pro 14 (M1).

<details>
<summary><b>Python dependencies</b></summary>

```
scikit-learn==1.5.1
matplotlib==3.9.2
pandas==2.2.2
probatus==3.1.0
numpy==1.26.1
shap==0.43.0
imbalanced-learn==0.12.3
yellowbrick==1.5
umap-learn==0.5.6
```

</details>

## Citation

If you use this code, please cite:

Jeong-Woon Park, Je-Keun Rhee (2024). *Integrative Analysis of ATAC-Seq and RNA-Seq through Machine Learning Identifies 10 Signature Genes for Breast Cancer Intrinsic Subtypes.* Biology, 13(10), 799. [https://doi.org/10.3390/biology13100799](https://doi.org/10.3390/biology13100799)

<details>
<summary><b>BibTeX</b></summary>

```bibtex
@article{park2024integrative,
  title   = {Integrative Analysis of ATAC-Seq and RNA-Seq through Machine Learning Identifies 10 Signature Genes for Breast Cancer Intrinsic Subtypes},
  author  = {Park, Jeong-Woon and Rhee, Je-Keun},
  journal = {Biology},
  year    = {2024},
  volume  = {13},
  number  = {10},
  pages   = {799},
  doi     = {10.3390/biology13100799}
}
```

</details>
