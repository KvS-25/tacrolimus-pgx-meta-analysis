# Deviations from the original plan

This review's protocol was registered retrospectively on the Open Science Framework ([10.17605/OSF.IO/XAPBR](https://doi.org/10.17605/OSF.IO/XAPBR)), after searching, screening, data extraction and the main analyses were complete. It is not a preregistration. It lists every known difference between the original project plan and the methods actually carried out, so that readers can judge the risk of bias from analytic flexibility. This page repeats that list as it applies to the code in this repository, and adds the changes made after the protocol was registered.

Because nothing here was prespecified in the sense a prospective registration would give, the dominant CYP3A5 comparison on dose-adjusted trough concentration is treated as the primary analysis and everything else as exploratory. False discovery rate q values are reported beside the p values so that the distinction is visible in the output rather than only in the prose.

## Deviations listed in the registered protocol

| # | Original plan | What was done | Note |
|---|---|---|---|
| 1 | Pooled combined multi-gene model (CYP3A4 + CYP3A5 + ABCB1) as the novelty claim | Combined multi-gene evidence is reported narratively only. An earlier pooled combined model was run, found invalid and discarded | No mean/SD for joint genotype cells |
| 2 | DerSimonian-Laird random effects, weighted mean difference of C0/D | Multilevel REML model on log C0/D with fold-changes and cluster-robust CIs | Fold-changes are within-study ratios, so comparable across differing dose and assay scales |
| 3 | Weighting by sample size | Superseded: see deviation 12 | Per-genotype n has since been recovered |
| 4 | Funnel plot and Egger test | Superseded: see deviation 12 | Per-arm standard errors are now available |
| 5 | Ethnicity: Asian vs Caucasian (and others) | Ancestry classified by keyword from the free-text ethnicity field; analysis added after the main analyses | Post hoc; no African cohorts available |
| 6 | Time window: early under 1 month vs stable over 3 months | Early (under 3 months) vs stable (6 months or more), classified by keyword from the reported time-point labels; time points that fit neither are left unspecified | Reason not recorded at the time |
| 7 | Median/IQR converted to mean/SD (Wan 2014, Luo 2018) | Median rows are carried at face value in the primary run; exclusion and Wan/Luo conversion are both available as sensitivity runs | `mediqr_mode` in the config |
| 8 | Donor-genotype confound in liver transplants flagged separately | Donor-genotype rows excluded from pooled models; no donor vs recipient subgroup | Liver estimate less precise |
| 9 | Consortium and duplicate cohorts excluded | Master publication used; overlap-risk studies kept in the primary analysis, with a sensitivity run excluding them | Results unchanged materially |
| 10 | Acute rejection and nephrotoxicity as outcomes | Extracted where reported, not meta-analysed | Sparse and inconsistent reporting |
| 11 | Full in-silico toolset | DANN, MutationTaster, PROVEAN and I-Mutant not run | Listed as a limitation |

## Further departures, made after the protocol was registered

| # | Protocol | What is done now | Reason |
|---|---|---|---|
| 12 | Group-level model on each genotype arm's mean, variance as the squared coefficient of variation | Contrast-level model: within each study and time point the log mean of the reference genotype is subtracted from that of the comparison genotype, and the sampling variance uses the per-genotype sample size, SD² / (n × mean²) | Taking the contrast inside a study cancels the between-study differences in baseline exposure that the group-level model had to absorb, which is why I² fell from about 99% to 84%. Recovering per-genotype counts also made proper weighting, per-study confidence intervals and the standard small-study diagnostics possible for the first time |
| 13 | A single comparison per variant | Four genetic models per variant: codominant, dominant, recessive and allelic | A reader cannot tell whether an association is a property of the variant or of one particular grouping unless all four are shown. It is also the form in which pharmacogenetic meta-analyses are normally reported |
| 14 | C0/D where usable, otherwise C0 | C0/D only in the primary analysis; the rows usable only as raw troughs are analysed separately and never pooled with C0/D, and both arms of a contrast must be on the same scale | C0 and C0/D are different quantities: a genotype that needs a higher dose can reach a similar raw trough, so mixing them understates a genotype effect |
| 15 | Confidence intervals and p values only | 95% prediction intervals for every fitted contrast and subgroup, and Benjamini-Hochberg q values across the twenty fitted contrasts | Added in response to peer review. With heterogeneity this large a confidence interval around the mean is not what a reader needs in order to anticipate a new cohort, and twenty contrasts make one nominal result expected by chance |

## Where each deviation lives in the code

| # | Script behaviour |
|---|---|
| 1 | No combined multi-gene model is fitted. Combined evidence is narrative only |
| 2, 12 | `rma.mv(yi, vi, random = ~ 1 \| study_id, method = "REML")` on contrast-level effects in `scripts/01_genetic_models.R`, with cluster-robust intervals via `robust()` |
| 4, 15 | Funnel plots against the standard error with pseudo-confidence contours, Egger's regression and the rank correlation test in `small_study_tests.csv`; `pi_lower` / `pi_upper` and `q_value_BH` in `genetic_models_table.csv` |
| 5 | The ancestry keyword rule, reported in `subgroups_cyp3a5_dominant.csv` |
| 6 | The `time_window` keyword rule in the cleaning step |
| 7 | `mediqr_mode: asis \| exclude \| convert` in `config/config.yaml`, with `scripts/mediqr_conversion.R` |
| 8 | Donor and graft genotype labels are dropped before pooling |
| 9 | `OVERLAP-RISK` Study IDs are kept in the `main` run and dropped in the `sensitivity` run |
| 13 | `fit_contrast()` and `fit_allelic()` |
| 14 | `outcome_mode: C0D \| C0 \| mixed` in `config/config.yaml`; contrasts whose arms differ in scale are counted and skipped |
| 3, 10, 11 | Not part of this code |

## Two defects in the superseded pipeline

The earlier pipeline is kept in `legacy/` for provenance. It should not be used, and two defects in it are the reason:

1. **Mean and standard deviation were coalesced independently.** A row could therefore pair a C0/D mean with a C0 standard deviation. Fourteen rows across four studies were affected; the worst produced an apparent coefficient of variation of 1.6%, which no clinical cohort produces, and it dominated the leave-one-out analysis.
2. **A single-genotype arm matching several rows was dropped rather than pooled.**

Both are fixed in `scripts/01_genetic_models.R`. Any result produced by the legacy scripts should be regarded as superseded.
