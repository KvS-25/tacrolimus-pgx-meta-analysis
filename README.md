# tacrolimus-pgx-meta-analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-2.0.0-blue)](CHANGELOG.md)
[![Protocol: OSF](https://img.shields.io/badge/protocol-OSF%2010.17605%2FOSF.IO%2FXAPBR-1f6feb)](https://doi.org/10.17605/OSF.IO/XAPBR)
[![Software DOI](https://img.shields.io/badge/software-10.5281%2Fzenodo.23726873-1f6feb)](https://doi.org/10.5281/zenodo.23726873)
[![Language: R](https://img.shields.io/badge/language-R-276DC3?logo=r)](https://www.r-project.org/)

An R pipeline for a meta-analysis of how CYP3A4, CYP3A5 and ABCB1 polymorphisms affect tacrolimus dose-adjusted trough concentration (C0/D) in solid organ transplant recipients. One command fits four genetic models per variant, runs the subgroup, ancestry, leave-one-out and sensitivity analyses, and writes the tables; a second draws the manuscript figures.

Developed for an MSc advanced project at Umeå University (course 5MO134), supervised by Dr. Naushad Rais (MAHE Dubai). The review protocol is registered on OSF: [10.17605/OSF.IO/XAPBR](https://doi.org/10.17605/OSF.IO/XAPBR). The six target SNPs are CYP3A5 rs776746 (*3), CYP3A4 rs35599367 (*22) and rs2242480 (*1G), and ABCB1 rs1045642 (3435C>T), rs2032582 (2677G>T/A) and rs1128503 (1236C>T).

**Contact:** kvs.ms.2512@gmail.com | GitHub: [KvS-25](https://github.com/KvS-25)

> **Version 2.0.0 supersedes 1.x.** The analysis moved from a group-level model to a contrast-level one, per-genotype sample sizes are now used, and four genetic models are fitted per variant. The 1.x pipeline is kept in `legacy/` for provenance only: it contains two defects described in [docs/deviations.md](docs/deviations.md), and results produced with it should not be used.

---

## Table of Contents

- [What it does](#what-it-does)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start (example data)](#quick-start-example-data)
- [Using your own data](#using-your-own-data)
- [Running steps separately](#running-steps-separately)
- [Output structure](#output-structure)
- [Methods in brief](#methods-in-brief)
- [Protocol registration](#protocol-registration)
- [Known limitations](#known-limitations)
- [Citation](#citation)
- [License](#license)

---

## What it does

1. Reads a data workbook (one row per genotype group per timepoint per study).
2. Cleans and classifies genotype labels, drops donor, graft and duplicate-cohort rows, and recovers the per-genotype sample size from the Sample Size column or from a count written into the genotype label.
3. Builds **within-study contrasts**: for each study and timepoint the log mean C0/D of the reference genotype is subtracted from that of the comparison genotype, with sampling variance SD² / (n × mean²).
4. Fits **four genetic models per variant** — codominant, dominant, recessive and allelic — as multilevel random-effects models (`metafor::rma.mv`) with cluster-robust intervals at the study level.
5. Reports a **95% prediction interval** for every fitted contrast and subgroup, and **Benjamini-Hochberg q values** across the family of fitted contrasts.
6. Stratifies the dominant CYP3A5 model by organ, age group, time window and ancestry; runs leave-one-out; tests for small-study effects with Egger's regression and the rank correlation test.
7. Repeats everything without `OVERLAP-RISK` studies (sensitivity run), and offers alternative handling of median rows and of a dispersion column holding a standard error.
8. Draws eight figures from the CSV output.

![Pooled fold-change under four genetic models, synthetic example data](images/example_genetic_models.png)

*Output from the synthetic example data, not real results.*

---

## Requirements

- R 4.3 or newer (developed on 4.6.1 with metafor 5.2.1; also tested on R 4.3.3 with metafor 4.4.0, which gives identical results)
- CRAN packages, installed by the pipeline on first run: readxl, dplyr, tidyr, stringr, metafor, purrr, tibble, yaml
- For the figures only: Python 3 with pandas, numpy and matplotlib

Runtime on the example data is about a minute. On a larger dataset the leave-one-out step takes several minutes.

---

## Installation

```
git clone https://github.com/KvS-25/tacrolimus-pgx-meta-analysis.git
cd tacrolimus-pgx-meta-analysis
Rscript scripts/00_install_packages.R
```

`run_all.R` also does the install step for you, so the last line is optional.

---

## Quick start (example data)

From the repo root:

```
Rscript run_all.R
python3 scripts/03_figures.py
```

This creates `config/config.yaml` from the template (pointing at `test_data/example_workbook.xlsx`), runs the main and sensitivity analyses, and writes everything to `results/`.

The example workbook is **synthetic**. Author names, Study IDs and values are invented, and effect sizes were simulated around plausible values. It exists so you can see the expected input layout and check the pipeline runs; its numbers are not the study's results. Regenerate it with:

```
Rscript test_data/make_example_data.R
```

---

## The published data

[`aggregate_data/`](aggregate_data/) holds the data behind the published estimates: the 572 rows that entered the primary models with their group means, standard deviations and genotype-group sizes, the within-study contrasts derived from them, the allelic slopes, and the results tables. It is aggregate data from published papers only. Every number in the manuscript can be recomputed from these files without the full extraction workbook; `aggregate_data/README.md` shows how.

---

## Using your own data

1. Put your workbook anywhere (it is gitignored if you place it in `data/`).
2. Edit `config/config.yaml`:

```yaml
workbook: data/my_extraction.xlsx
sheet: Meta_Data_Extraction
output_dir: results
seed: 20260913
outcome_mode: C0D        # C0D (primary) | C0 | mixed
mediqr_mode: asis        # asis | exclude | convert
sem_mode: convert        # convert | asis
manual_exclude: []
```

3. Run `Rscript run_all.R`.

Every row needs a **per-genotype sample size** to enter the models: either the Sample Size column varying between the genotype rows of a study, or a count written into the genotype label as `n=47`. Rows without one are listed in `rows_missing_per_genotype_n.csv` and re-enter the models automatically once the count is added, with no change to the code.

Required columns, the Study ID flags (`OVERLAP-RISK`, `DUPLICATE-RISK`) and the cleaning rules are described in [docs/data_dictionary.md](docs/data_dictionary.md). If a required column is missing the script stops and prints the column names it found.

---

## Running steps separately

```
Rscript scripts/01_genetic_models.R main          config/config.yaml
Rscript scripts/01_genetic_models.R sensitivity   config/config.yaml
python3 scripts/03_figures.py
```

Each run writes to its own folder named after its settings, so runs cannot overwrite one another. If a run stops with an error, the log sink may stay open in an interactive R session; run `sink()` before retrying.

---

## Output structure

```
results/
├── C0D_asis_main/                    # primary analysis
│   ├── run_log_C0D_asis_main.txt     # full log
│   ├── tables/
│   │   ├── genetic_models_table.csv      # every contrast: fold-change, CI, PI, p, q, tau2, I2, k
│   │   ├── per_study_contrasts.csv       # the within-study contrast behind each estimate
│   │   ├── allele_slopes_<rsid>.csv      # per-study slopes for the allelic model
│   │   ├── subgroups_cyp3a5_dominant.csv # organ, age, time window, ancestry
│   │   ├── leave_one_out_cyp3a5_dominant.csv
│   │   ├── small_study_tests.csv         # Egger and rank correlation
│   │   ├── analysis_rows_audit.csv       # every pooled row: scale, median flag, SD handling
│   │   ├── rows_missing_per_genotype_n.csv
│   │   ├── n_coverage.csv
│   │   └── studies_excluded.csv
│   └── plots/                        # per-contrast forest and funnel plots from R
├── C0D_asis_sensitivity/             # same, OVERLAP-RISK studies removed
└── figures/                          # manuscript figures from scripts/03_figures.py
```

---

## Methods in brief

- **Effect measure:** the within-study contrast in log mean C0/D, comparison genotype minus reference genotype, so a fold-change below one means the comparison genotype reached the lower dose-adjusted concentration. Taking the difference inside a study cancels the between-study differences in assay, formulation, units and sampling time.
- **Variance:** SD² / (n × mean²), the first-order delta method applied to the logarithm of a mean.
- **Model:** `rma.mv(yi, vi, random = ~ 1 | study_id, method = "REML")`, with cluster-robust intervals at the study level because rows from one study are not independent.
- **Genetic models:** codominant (each variant genotype against the reference homozygote), dominant (carriers against the reference homozygote), recessive (variant homozygote against everyone else) and allelic (the within-study slope per additional variant allele, pooled). Dominant and recessive arms are built by combining genotype cells with the standard two-group formula; a study reporting only one of the two cells is skipped rather than treated as the pooled group.
- **Prediction intervals:** exp(b ± t√(SE² + τ²)) with the cluster-robust standard error and degrees of freedom from the number of contributing studies, after IntHout et al. (2016).
- **Multiplicity:** Benjamini-Hochberg q values across the fitted contrasts in `genetic_models_table.csv`. The dominant CYP3A5 comparison is the primary analysis; everything else is exploratory.
- **Funnel plots:** against the standard error of the study-level estimate, with pseudo-90%, 95% and 99% contours.

---

## Protocol registration

The systematic review and meta-analysis this code belongs to has a registered protocol on OSF Registries:

- DOI: [10.17605/OSF.IO/XAPBR](https://doi.org/10.17605/OSF.IO/XAPBR)
- OSF project: [osf.io/jb8af](https://osf.io/jb8af)

It is a **retrospective** registration. It was written after searching, screening, data extraction and the main analyses were complete, so it is not a preregistration. It sets out the methods as planned and as carried out, and lists the deviations between the two. Attached to the registration are the protocol document and the exact PubMed, Scopus and Embase search strings. This repository holds the analysis code referred to there. The deviations from the original plan, including the four made after registration, and where each shows up in the code, are on [docs/deviations.md](docs/deviations.md).

---

## Known limitations

- Screening, full-text assessment and data extraction were carried out by a single reviewer, so no inter-rater agreement can be reported.
- Rows without a per-genotype sample size are excluded rather than down-weighted; they are listed in the output and re-enter unchanged once the count is extracted.
- ABCB1 models are not adjusted for CYP3A5 genotype.
- Combined multi-gene evidence is handled narratively: joint-genotype cells are rarely reported with a mean and a standard deviation, so no pooled combined model is fitted.
- Small strata (fewer than about six studies) give unreliable robust intervals, and no prediction interval is reported below five studies. Treat them as indicative.
- The full extraction workbook is not distributed. The analysis-ready aggregate data behind every published estimate is in [`aggregate_data/`](aggregate_data/), and the synthetic example workbook stands in for the full extraction so the pipeline can be run end to end.

---

## Citation

See [CITATION.cff](CITATION.cff) for the software. The protocol has its own DOI, [10.17605/OSF.IO/XAPBR](https://doi.org/10.17605/OSF.IO/XAPBR), and is listed as a related reference in the same file. Archived releases are deposited on Zenodo: [10.5281/zenodo.23726873](https://doi.org/10.5281/zenodo.23726873) (concept DOI, always resolving to the latest version).

<sub>P.S. GitHub's "Cite this repository" button uses this file.</sub>

---

## License

MIT License. Free to use and modify with attribution.
