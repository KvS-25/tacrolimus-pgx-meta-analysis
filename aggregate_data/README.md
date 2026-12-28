# Analysis-ready aggregate data

The data behind the published estimates, released so that every number in the manuscript can be recomputed without the full text-derived extraction workbook. All of it is aggregate data taken from published papers: group means, standard deviations and group sizes. No individual patient data is involved, and no ethical approval was required for the review that produced it.

These files come from the primary run, `outcome_mode: C0D`, `mediqr_mode: asis`, `sem_mode: convert`, OVERLAP-RISK studies retained.

| File | What it holds |
|---|---|
| `analysis_rows_audit.csv` | The 572 rows from 78 studies that entered the primary models, one row per genotype group per timepoint, with the outcome scale, the median flag and how the dispersion column was handled |
| `per_study_contrasts.csv` | Every within-study contrast behind a pooled estimate: both arms' means, standard deviations and genotype-group sizes, the resulting log fold-change `yi`, its variance `vi`, and the model and contrast it belongs to |
| `allele_slopes_<rsid>.csv` | The within-study slope per additional variant allele, with its standard error, for the allelic model |
| `genetic_models_table.csv` | The published results: fold-change, 95% confidence interval, 95% prediction interval, p, Benjamini-Hochberg q, tau2, I2 and counts for every variant and genetic model |
| `subgroups_cyp3a5_dominant.csv` | The dominant CYP3A5 model refitted within each stratum of organ, age group, time window and ancestry |
| `leave_one_out_cyp3a5_dominant.csv` | The dominant CYP3A5 model refitted with each contributing study omitted in turn |
| `small_study_tests.csv` | Egger's regression and the rank correlation test for each contrast |

Of the 78 studies contributing rows, 67 yield at least one estimable contrast; the other 11 contribute rows whose comparison arm did not survive genotype classification, so they appear in `analysis_rows_audit.csv` but not in `per_study_contrasts.csv`.

Study identifiers follow the convention `FirstAuthor_Year_PrimaryGene_Organ`, with `OVERLAP-RISK` and `DUPLICATE-RISK` suffixes where they apply. The figures and the manuscript use the compact `SurnameYear` form, derived from the same identifier.

The full extraction workbook, which also holds the screening decisions, the exclusion log and the records that were never pooled, is held for release on publication.

To refit everything from these files rather than from a workbook, read `per_study_contrasts.csv` and fit, per variant and model:

```r
library(metafor)
d   <- read.csv("aggregate_data/per_study_contrasts.csv")
sub <- subset(d, snp == "rs776746" & model == "dominant")
fit <- rma.mv(yi, vi, random = ~ 1 | study_id, data = sub, method = "REML", test = "t")
robust(fit, cluster = sub$study_id)      # the intervals quoted in the manuscript
```
