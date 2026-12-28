# Changelog

## 2.0.0 (2026-12-28)

The analysis behind the manuscripts moved from the group-level model of 1.x to a contrast-level one, and this release makes the repository match. Results produced with 1.x are superseded.

- Added: `scripts/01_genetic_models.R`, the current pipeline. It builds within-study contrasts, uses the per-genotype sample size in the sampling variance, and fits four genetic models per variant (codominant, dominant, recessive, allelic).
- Added: 95% prediction intervals for every fitted contrast and subgroup (`pi_lower`, `pi_upper`), and Benjamini-Hochberg false discovery rate q values across the family of fitted contrasts (`q_value_BH`). Both were added in response to peer review.
- Added: `scripts/03_figures.py`, which draws the manuscript figures from the CSV output.
- Added: config settings for the outcome scale (`outcome_mode`), the handling of rows reported as medians (`mediqr_mode`) and of a dispersion column holding a standard error (`sem_mode`). Each combination writes to its own results folder.
- Added: `analysis_rows_audit.csv`, giving the outcome scale, median flag and dispersion handling of every row that enters a model.
- Changed: funnel plots are drawn against the per-arm standard error with pseudo-confidence contours, and small-study effects are tested with Egger's regression and the rank correlation test. 1.x used total study sample size as a precision proxy because no per-arm standard error was available.
- Changed: both arms of a contrast must be on the same outcome scale; contrasts that would mix C0 with C0/D are counted and skipped.
- Changed: `run_all.R` now runs the main and sensitivity analyses of the new pipeline.
- Moved: the 1.x scripts to `legacy/`. They are kept for provenance and should not be used. Two defects in them are documented in `docs/deviations.md`: mean and standard deviation were coalesced independently, so a C0/D mean could be paired with a C0 standard deviation, and a single-genotype arm matching several rows was dropped rather than pooled.
- Documented: four further departures from the registered protocol (contrast-level model, per-genotype weighting, four genetic models, C0/D-only primary analysis, prediction intervals and multiplicity) in `docs/deviations.md`.

## Unreleased
- Added the Zenodo software DOI (10.5281/zenodo.23726874, version DOI for v1.1.0; concept DOI 10.5281/zenodo.23726873) to the README and `CITATION.cff`.
- Corrected the description in `zenodo.json`: the analyses were not prespecified, in line with the retrospective protocol.

## 1.1.0 (2026-10-28)
- Archived on Zenodo (release v1.1.0).
- Changed: the combined multi-gene model no longer runs by default, matching the registered protocol (multi-gene evidence is narrative only). It can be switched on with `run_combined_model: true` in the config as a diagnostic; its output is kept out of the pooled tables and figures.
- Added: `docs/deviations.md`, the list of deviations from the original plan and where each appears in the code.

## 1.0.1 (2026-10-22)
- Added the OSF protocol registration (DOI 10.17605/OSF.IO/XAPBR) to the README (badge and a Protocol registration section) and to `CITATION.cff` as a related reference.

## 1.0.0 (2026-10-17)
- First public version. Analysis script is the v6 + plots + ancestry version used for the MSc project (Umeå University, 5MO134), plus the F7 and F8 figures ported to R.
- Added: config file, `run_all.R` entry point, package installer, Excel table builder, synthetic example workbook and generator.
- Changed: hard-coded Windows paths and the manual `drop_overlap_risk` switch replaced by `config/config.yaml` and a `main` / `sensitivity` command-line argument; outputs go to `results/main` and `results/sensitivity`.
- Model, filters and exclusion rules unchanged from the v6 script.
