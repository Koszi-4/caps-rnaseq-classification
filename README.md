# Detection of Informative Genes in RNA-seq Data and Classification of Patients with CAPS

> Bachelor thesis project — University of Ioannina, Department of Biological Applications and Technologies.
> An end-to-end R pipeline that finds differentially expressed genes in RNA-seq data and uses them to
> classify patients with **CAPS** (Cryopyrin-Associated Periodic Syndromes) against healthy controls.

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![Bioinformatics](https://img.shields.io/badge/field-Bioinformatics-1f8a4c)
![Machine Learning](https://img.shields.io/badge/ML-Random%20Forest%20%7C%20SVM-orange)
![License](https://img.shields.io/badge/license-MIT-blue)

---

## Overview

CAPS is a group of rare autoinflammatory diseases driven by mutations in the *NLRP3* gene. This project
analyses public RNA-seq expression data to answer two questions:

1. **Which genes best distinguish CAPS patients from healthy controls?**
   (differential expression analysis)
2. **Can those genes be used to correctly classify a patient's status?**
   (supervised machine learning)

The complete workflow — data download, cleaning, statistics, visualization and classification — is
automated and reproducible from a single command.

## Dataset

| | |
|---|---|
| **Source** | NCBI Gene Expression Omnibus (GEO) |
| **Accession** | [GSE57253](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57253) |
| **Measurement** | RPKM (Reads Per Kilobase of transcript per Million mapped reads) |
| **Samples used** | 12 total — 6 CAPS patients, 6 healthy controls |

The expression matrix is downloaded automatically by the pipeline (see `R/01_download_data.R`).

## Methods

**Differential expression**
- Per-gene **t-test** and **Wilcoxon rank-sum test**
- **Benjamini–Hochberg (FDR)** correction for multiple testing
- **log2 fold change** and **Cohen's d** effect size
- Selection of the **top 30** most differentially expressed genes

**Visualization**
- Volcano plot, MA plot, row-scaled heatmap, PCA (with 95% confidence ellipses), violin/box plots

**Classification** (features = top 30 genes)
- **Random Forest** and **linear SVM**
- **5-fold cross-validation** reporting Accuracy, Sensitivity, Specificity, ROC-AUC and PR-AUC
- Random Forest **gene-importance** ranking (Mean Decrease in Gini)

## Repository structure

```
caps-rnaseq-classification/
├── R/
│   ├── 00_install_packages.R        # one-time dependency install
│   ├── 01_download_data.R           # fetch GSE57253 from GEO
│   ├── 02_differential_expression.R # cleaning + DE statistics
│   ├── 03_visualization.R           # volcano, MA, heatmap, PCA, violin
│   ├── 04_classification.R          # Random Forest & SVM + cross-validation
│   └── run_all.R                    # runs the whole pipeline
├── reference/
│   └── gene_id_mapping.csv          # Entrez ID <-> HGNC symbol (thesis Appendix A)
├── data/                            # downloaded data (git-ignored)
├── results/                         # generated tables & figures
├── LICENSE
└── README.md
```

## How to run

**Requirements:** [R](https://cran.r-project.org/) 4.x (RStudio optional).

```r
# 1. Install dependencies (only needed once)
source("R/00_install_packages.R")

# 2. Run the full pipeline
source("R/run_all.R")
```

Or from a terminal:

```bash
Rscript R/00_install_packages.R
Rscript R/run_all.R
```

All tables (`.csv`) and figures (`.png`) are written to the `results/` folder.

## Outputs

| File | Description |
|------|-------------|
| `differential_expression_full.csv` | All genes ranked by significance |
| `top30_differential_genes.csv` | The 30 selected marker genes with full statistics |
| `volcano_plot.png`, `ma_plot.png` | Differential-expression overview |
| `heatmap_top30.png` | Expression of the top 30 genes across samples |
| `pca_plot.png` | Sample separation on the first two principal components |
| `violin_top6.png` | Expression distribution of the 6 strongest genes |
| `cv_metrics.csv` | Cross-validated Random Forest vs SVM performance |
| `rf_gene_importance.png` / `.csv` | Most informative genes per the Random Forest |

## Results

The top 30 genes cleanly separate the two groups, and both classifiers reach perfect
cross-validated accuracy on this dataset.

| PCA of the top 30 genes | Volcano plot |
|:---:|:---:|
| ![PCA](results/pca_plot.png) | ![Volcano](results/volcano_plot.png) |
| **Expression heatmap** | **Random Forest gene importance** |
| ![Heatmap](results/heatmap_top30.png) | ![Gene importance](results/rf_gene_importance.png) |

> The top-ranked genes (LYPLA1, C7orf60, RNF11, GNA13, KBTBD2, ...) match the marker list in the
> thesis. With only 12 samples and genes pre-selected on the same data, the 100% classification
> accuracy is optimistic; a fully independent validation cohort would be needed to confirm it.

## Tech stack

**Language:** R · **Domain:** Bioinformatics / RNA-seq · **ML:** Random Forest, SVM
**Key packages:** `dplyr`, `tidyr`, `ggplot2`, `pheatmap`, `randomForest`, `e1071`, `pROC`, `PRROC`

## Author

**Georgios Zikos**
Department of Biological Applications and Technologies, University of Ioannina
Supervisor: Prof. Konstantinos Papaloukas · June 2026

## License

Released under the [MIT License](LICENSE).
