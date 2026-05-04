# FGRF-CHD: Family-Based Genetic Association Test for Obstructive Congenital Heart Defects

This repository is an application of the Family-Based Genetic Random Field (FGRF) method, originally published in [Li et al. (2018), *Genetics*](https://academic.oup.com/genetics/article/210/2/463/5931092?login=false). The method detects gene-phenotype associations in family cohorts by decomposing the model into between-family and within-family components.

## Overview

FGRF (Family-Based Genetic Random Field) implements region-level association tests that decompose the model into:

- **Between-family component**: captures genetic similarity between different families
- **Within-family component**: captures genetic similarity within same families 

Two main variants are provided:

| Variant | Files | Description |
|---------|-------|-------------|
| **FGRF-O** | `FGRF-O_method.R`, `FGRF-O_functions.R`, `FGRF-O_analysis.R` | Overall test |
| **FGRF-F** | `FGRF-F_method.R`, `FGRF-F_functions.R`, `FGRF-F_analysis.R` | Fisher combined test |


## Workflow

**Step 0 - Data Preprocessing (`data preprocessing/`)**
Prepare genotype, phenotype and covariate data before running FGRF. 

| Script | Description |
|--------|-------------|
| `01_QC_plink.sh` | Quality control on raw genotype data |
| `02_define_study_cohorts.R` | Separates families into discovery and replication cohorts |
| `03_prepare_phenotype.R` | Assigns case/control phenotype per family member including parental CHD status|
| `04_pca.R` | Kinship-adjusted principal component analysis for population stratification control|
| `05_covariates_imputation.R` | Recodes and imputes covariates|
| `06_combine_cov_pca.R` | Merges imputed covariates with top PCs|

**Step 1 - PCA (`related_pca.R`)**
LD-prune genotypes and compute kinship-adjusted PCA using PC-AiR (GENESIS). Outputs `discv_pca_pruned.RData`.

**Step 2 - Association Analysis (`FGRF-O_analysis.R` or `FGRF-F_analysis.R`)**
Load phenotype and covariate data, fit the null model, and run gene-region tests across all regions defined in `refGene.merged.rm.bed`. Core statistical functions are implemented in `FGRF-O_method.R` / `FGRF-F_method.R`, with region-level application wrappers in `FGRF-O_functions.R` / `FGRF-F_functions.R`.

**Step 3 - Results (`FGRF_O_results_analysis.R` or `FGRF-F_results_analysis.R`)**
Parse results from discovery and replication cohorts, combine p-values, and generate QQ and Manhattan plots.

## Dependencies

Install the required R packages before running:

```r
install.packages(c(
  "SKAT", "CompQuadForm", "kinship2", "BEDMatrix",
  "Matrix", "SPAtest", "quadprog", "survcomp",
  "qqman", "devtools"
))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("GENESIS", "GWASTools", "SNPRelate", "GenABEL"))
```

## Input Data Format

| File | Description |
|------|-------------|
| `Y_family.RData` | Phenotype and family structure |
| `COV_PCA.RData` | Covariate matrix including kinship-adjusted PCA vectors |
| `refGene.merged.rm.bed` | BED-format gene region definitions |
| PLINK BED/BIM/FAM files | Genotype data |

## Downstream Functional Annotation

Gene-level association results were submitted to the **GENE2FUNC** function within the [Functional Mapping and Annotation of Genome-Wide Association Studies (FUMA)](https://fuma.ctglab.nl/) platform for functional annotation and pathway enrichment analysis.

Gene Set Enrichment Analysis (GSEA) was conducted using gene sets from the [Molecular Signatures Database (MSigDB)](https://www.gsea-msigdb.org/gsea/msigdb).
