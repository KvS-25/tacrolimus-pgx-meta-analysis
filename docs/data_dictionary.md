# Input workbook format

One sheet (default name `Meta_Data_Extraction`), **one row per genotype group per timepoint per study**. Column names are cleaned automatically (lower-cased, non-alphanumerics become `_`), so small spelling changes in headers are tolerated, but these must exist:

| Column | Used for |
|---|---|
| Study ID | Random-effects cluster. Convention `FirstAuthor_Year_PrimaryGene_Organ` (add `a`/`b` for same author+year). |
| First Author, Year | Labels |
| Ethnicity | Free text; keyword-classified into ancestry groups (East Asian, European, South Asian, MENA, Southeast Asian, Latin American, African, Mixed, Unspecified) |
| Organ Type | Kidney / Liver / Heart / Lung / other (other becomes "Mixed") |
| Population (Adult/Pediatric) | Contains "Pediatric" for the age subgroup |
| Sample Size | **Per-genotype group size.** Where the value varies between the genotype rows of the same study, SNP and timepoint it is read as the count for that genotype group; where one number repeats down every row of a study it is treated as the cohort total and not used. A count can also be written into the genotype label as `n=47`. Rows for which no per-genotype count can be recovered do not enter the models and are listed in `rows_missing_per_genotype_n.csv` |
| Gene, SNP rsID | One of the six target rsIDs. A row naming more than one target SNP is set aside |
| Genotype Groups | e.g. `*1/*3`, `*3/*3`, `Expressers (*1/*1 + *1/*3)`, `CC`, `CT`, `TT`, `GG`, `*1/*22` |
| Tacrolimus Timepoint | Free text; matched for the early (<3 mo) vs stable (>=6 mo) split |
| C0 Mean, C0 SD, C0/D Mean, C0/D SD | Numeric. The mean and the SD of a row are always taken from the same outcome: a C0/D mean is never paired with a C0 SD. Which scale enters the models is set by `outcome_mode` (`C0D` for the primary analysis) |
| Data Type (Mean/SD or Median/IQR) | Rows containing "median" are flagged. `mediqr_mode` decides whether they are carried at face value, dropped, or converted with the Wan (2014) and Luo (2018) estimators |
| NOS Quality Score | Optional, carried through to the per-study contrast table |
| Notes | Free text |

Other columns (Country, Study Design, Zotero Key, Acute Rejection, ...) are ignored by the analysis.

## Special Study ID flags
- `DUPLICATE-RISK` in the Study ID: always excluded (same cohort as another included study).
- `OVERLAP-RISK` in the Study ID: kept in the `main` run, dropped in the `sensitivity` run.
- Anything in `manual_exclude` (config) is dropped in both.

## Cleaning rules applied before pooling
- Rows without a positive mean and SD on the same outcome scale are dropped: the sampling variance is `SD^2 / (n * mean^2)` and needs all three.
- Rows naming no target SNP, or more than one, are set aside.
- Both arms of a contrast must be on the same outcome scale; contrasts that would mix C0 with C0/D are counted in the log and skipped.
- A dispersion column holding a standard error rather than a standard deviation is converted as `SD = SE * sqrt(n)` when `sem_mode: convert`.
- Genotype labels mentioning a donor or graft are dropped (liver graft genotype is a different exposure).
- Grouped or ambiguous ABCB1 labels (`CT+TT`, `carrier`, `vs`) are written to `abcb1_ambiguous_labels_set_aside.csv` and not pooled.
- CYP3A5 phenotype labels (expresser / non-expresser, extensive / poor metaboliser) are read **only** to work out which genotypes a study pooled. They never become a data label: `*1/*1 + *1/*3` is the dominant-model group, not a fourth genotype.
- Dominant and recessive arms are built by combining two genotype cells with the standard two-group formula, which needs a sample size in both. A study reporting only one of the two cells is skipped rather than treated as though its single cell described the pooled group.

## Output columns worth knowing

`results/<run>/tables/genetic_models_table.csv` carries one row per variant and genetic model:

| Column | Meaning |
|---|---|
| fold_change, ci_lower, ci_upper | Pooled fold-change, comparison genotype divided by reference genotype, with the cluster-robust 95% confidence interval |
| pi_lower, pi_upper | 95% prediction interval: where the effect in a new, exchangeable cohort would be expected to fall. Wider than the confidence interval, and equal to it when tau2 is estimated as zero |
| p_value | Cluster-robust p value for that contrast |
| q_value_BH | Benjamini-Hochberg false discovery rate across the fitted contrasts in the table. The dominant CYP3A5 contrast is the primary analysis; read every other row against the q value |
| tau2, I2 | Heterogeneity in the size of the genotype effect between studies. Not comparable with the near-99% values a group-level model of this literature produces |
| k_studies, k_comparisons | Contributing studies, and within-study comparisons |
| fitted | FALSE where fewer than three comparisons from two studies were available |
