# Post-Mortem Ischemic Time and Gene Expression in Human Skeletal Muscle

Group 7 | ICS 4301 Computing for Bioinformatics

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Vinit-Rabadiya/pmi-gene-expression-analysis/blob/main/bioinformatics_pmi_gene_expression_analysis.ipynb)

## Overview

When a person dies, their tissues do not stop changing straight away. Cells run out of oxygen, stress responses switch on, and RNA starts to break down. The time between death and the moment a tissue sample is preserved is called the **post-mortem (ischemic) interval**.

This matters for research. Large biobanks such as GTEx collect tissue from donors after death, so every sample has a different ischemic time. If that time changes gene expression, it can distort the biology a study is trying to measure. The usual quality check, the RNA Integrity Number (RIN), is meant to capture RNA degradation, but it may not capture the whole story.

This project uses **bulk RNA-seq from GTEx v11 skeletal muscle** to ask two questions:

1. Does post-mortem ischemic time systematically change gene expression in skeletal muscle?
2. Can gene expression predict ischemic time better than RNA quality (RIN) alone?

## Key results

| Question | Result |
|---|---|
| Data | 818 skeletal muscle samples from 818 donors, 74,628 genes |
| Genes kept after filtering | 14,612 |
| Genes associated with ischemic time (FDR < 0.05, training set) | 10,596 (4,662 rise, 5,934 fall) |
| How well does RIN alone predict ischemic time? | R² = 0.059, RMSE = 335.9 min |
| How well do the significant genes predict it (Ridge)? | R² = 0.563, RMSE = 229.0 min |
| Random Forest on the same genes | R² = 0.461, RMSE = 254.2 min |
| Genes that rise with ischemic time are enriched for | Oxidative phosphorylation and mitochondrial ATP synthesis |
| Genes that fall are enriched for | Ubiquitin-dependent and proteasomal protein catabolism |

**In simple terms:** the longer a muscle sample sits after death, the more its gene activity shifts, and those shifts carry far more information about elapsed time than the RNA quality score does. On samples the models had never seen, Ridge regression cut the typical error from about 336 minutes to about 229 minutes.

All test-set numbers are on 164 held-out donors that were never used for gene selection, tuning or training.

## Data

| Item | Detail |
|---|---|
| Source | [GTEx](https://gtexportal.org) v11, tissue "Muscle - Skeletal" |
| Expression | Gene-level bulk RNA-seq TPM (`gene_tpm_adult_gtex_v11_muscle_skeletal.gct.gz`), 74,628 genes x 818 samples |
| Sample attributes | `GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt` |
| Target | `SMTSISCH`, ischemic time in minutes (range 35 to 2,075, median 573) |
| Quality measure | `SMRIN`, RNA integrity number (range 5.5 to 9.9, median 8.0) |
| Other columns used | `SAMPID` (join key), `SMCENTER` (collection site), `SMGEBTCH` (batch), `SMTSD` (tissue) |

Samples are matched between the expression file and the attributes file on `SAMPID`. Every sample had both RIN and ischemic time, so none were dropped. Each donor contributes exactly one muscle sample.

The raw data is not stored in this repository because of its size. The attributes file is downloaded automatically by the notebook, and the expression file has to be downloaded from the GTEx portal (see [Reproducing the analysis](#reproducing-the-analysis)).

![Ischemic time, RIN and their relationship](figures/01_variable_overview.png)

## Methods

The notebook is organised into stages. Each stage reads files written by the previous one.

### Stage 1: Data acquisition
Load the sample attributes, keep skeletal muscle, read the expression matrix, align samples by `SAMPID`, and run integrity checks (no duplicate genes, no missing values, positive ischemic times). Save the clean matrix, metadata and a short data card.

### Shared train/test split
A single 80/20 split is created once with seed 42 and saved, then reused by every later stage: **654 training samples and 164 test samples**. Because each donor has only one sample, splitting by sample is also a split by donor, and the notebook asserts that no sample or donor appears in both sets. Anything learned from the data, such as which genes are significant, is learned from the training samples only.

### Stages 2 and 3: Preprocessing and quality control
- Transform expression to **log2(TPM + 1)** to reduce the effect of very large values.
- Remove low-expression genes: keep a gene only if TPM > 1 in at least 20% of **training** samples. This leaves **14,612 of 74,628 genes**. The rule does not use ischemic time.
- Quality checks confirm there are no missing or infinite values and that sample order matches the metadata.

![Genes before and after filtering](figures/02_gene_filtering.png)

### Stage 4: Exploratory analysis
- Distributions of ischemic time and RIN.
- PCA of the samples, coloured by ischemic time, RIN and collection site. PC1 explains 29.9% of variance and PC2 explains 11.1%.
- Correlation of RIN with ischemic time.

![PCA of samples](figures/03_pca.png)

RIN and ischemic time are only weakly related (Pearson r = -0.152), which is the first hint that RIN alone is a poor stand-in for elapsed time.

![RIN versus ischemic time](figures/04_rin_vs_ischemic_time.png)

### Stage 5: Differential expression
For each of the 14,612 genes, an ordinary least squares regression of log2 expression on ischemic time is fitted on the **training samples** (df = 652). P-values are corrected for multiple testing with the **Benjamini-Hochberg** procedure.

- 10,831 genes have a nominal p < 0.05.
- **10,596 genes pass FDR < 0.05**: 4,662 increase and 5,934 decrease with ischemic time.
- The effect size is reported as the change in log2(TPM + 1) per hour of ischemia.

![Volcano plot of the ischemic time effect](figures/05_volcano.png)

Top genes by significance include LSMEM2, CLCN1, XPO4, TAL2 and FAM131B (rising), and ZBTB7B, HK1, C1orf198, ECPAS and ACACB (falling).

### Stage 6: Predicting ischemic time
All models predict `SMTSISCH` in minutes and are scored on the same 164 held-out donors with R², RMSE and MAE. Hyperparameters are tuned with 5-fold `GroupKFold` cross-validation inside the training set only.

| Model | Features | Notes |
|---|---|---|
| Baseline: linear regression | `SMRIN` only (1 feature) | The question being tested: is RNA quality enough? |
| Ridge regression | 10,596 FDR-significant genes | Standardised inputs, best alpha = 1000 |
| Random Forest | 10,596 FDR-significant genes | 200 trees, `max_features="sqrt"`, best `max_depth` = 20, `min_samples_leaf` = 5 |

Ridge suits this data because there are far more genes than samples and many genes are correlated. Its penalty shrinks the coefficients and spreads weight across correlated genes instead of letting any one of them dominate.

| Model | R² | RMSE (min) | MAE (min) |
|---|---|---|---|
| RIN-only linear regression | 0.059 | 335.9 | 284.5 |
| Ridge regression (10,596 genes) | **0.563** | **229.0** | **165.7** |
| Random Forest (10,596 genes) | 0.461 | 254.2 | 196.4 |

![Predicted versus actual ischemic time for the three models](figures/06_model_comparison.png)

The RIN baseline predicts roughly the same value for every sample, which is why its points form a flat band. Ridge follows the diagonal much more closely, although it still under-predicts the longest ischemic times.

### Stage 7: Biological interpretation
Genes that rise and genes that fall with ischemic time were tested separately for enrichment in Gene Ontology Biological Process (2023) and KEGG (2021 Human) using `gseapy` and the Enrichr libraries. The background was all 14,597 tested gene symbols.

- **Rising genes** are enriched for oxidative phosphorylation (adjusted p = 4.07e-21), proton motive force-driven ATP synthesis, aerobic electron transport and cellular respiration.
- **Falling genes** are enriched for ubiquitin-dependent protein catabolism (adjusted p = 1.62e-16), proteasomal degradation, intracellular protein transport and regulation of transcription.

![Top enriched pathways for rising and falling genes](figures/07_pathway_enrichment.png)

### Stage 8: Synthesis
Summary of findings, limitations, conclusions, next steps and a check that every output file was produced.

## Interpretation

Ischemic time leaves a large, structured imprint on skeletal muscle gene expression, and that imprint is far more informative about elapsed time than RIN. The rising signal is dominated by energy metabolism genes, and the falling signal by protein turnover and transcription regulation, which fits a tissue that is running out of oxygen and winding down.

## Limitations

- **Observational data.** Ischemic time can co-vary with donor factors such as cause of death (Hardy scale), age, sex and agonal duration. None of these were modelled, so the associations are not purely causal.
- **Batch and site effects.** Samples come from several collection centres (`SMCENTER`) and sequencing batches (`SMGEBTCH`). In the PCA, mean PC1 for centre D1 is far from that of B1 and C1, so site effects are visible and were not corrected.
- **TPM is relative.** TPM values sum to a fixed total per sample, so a gene that appears to rise may simply be decaying more slowly than the rest. "Up" and "down" describe relative expression.
- **Very large gene lists.** With 10,596 of 14,612 genes significant, the enrichment analysis compares two very large lists against a background, so enriched terms describe broad trends rather than a tight gene signature.
- **Gene selection and tuning.** The FDR-significant genes were chosen using all 654 training samples, so cross-validation scores inside the training set are slightly optimistic. The test-set results are not affected, because the test donors were never used for selection.
- **Single tissue, single cohort, bulk RNA-seq.** Results are not validated for other tissues and average over several cell types. The model is not validated for forensic use.

## Next steps

1. Refit the differential expression and prediction models while adjusting for age, sex, Hardy scale and collection centre.
2. Repeat the pipeline on other GTEx tissues (for example brain cortex, liver and lung) to separate shared from tissue-specific post-mortem signatures.
3. Use Elastic Net or L1 regularisation to shrink the gene set to a compact panel of 10 to 20 genes.

## Repository structure

```
.
├── bioinformatics_pmi_gene_expression_analysis.ipynb   Main analysis notebook (stages 1 to 8)
├── pmi_gene_expression.ipynb                           Earlier exploratory notebook, superseded
├── figures/                                            Figures exported from the main notebook
└── README.md
```

When the notebook runs, it also writes intermediate files (the clean matrix, split file, filter log, DE results, model metrics and enrichment tables) to `data/processed/`. These are large and are kept in Google Drive, not in this repository.

## Reproducing the analysis

The notebook is written to run in Google Colab with the project folder in Google Drive, and it also runs locally.

1. Create a folder named `pmi-gene-expression-analysis` in Google Drive (My Drive or a shared drive) with two subfolders, `data/raw` and `data/processed`.
2. Download the skeletal muscle TPM file `gene_tpm_adult_gtex_v11_muscle_skeletal.gct.gz` from the [GTEx portal](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression) and upload it to `data/raw`. The sample attributes file is downloaded by the notebook.
3. Open the notebook in Colab with the badge above and run it from top to bottom.

To run locally, set the `PROJECT_DIR` environment variable to the project folder.

Libraries used: `numpy`, `pandas`, `matplotlib`, `scipy`, `statsmodels`, `scikit-learn`, `pyarrow` (for parquet) and `gseapy`. Results are reproducible because every random step uses seed 42.

## Data and credit

Expression and sample data come from the Genotype-Tissue Expression (GTEx) Project, release v11. Please follow the GTEx data use terms if you reuse the data.
