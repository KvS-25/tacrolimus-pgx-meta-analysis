# =============================================================================
# TACROLIMUS PHARMACOGENETICS - GENETIC MODELS (v3, 2026-12-28)
#
# v3 = v2 plus the two quantities asked for in peer review, and nothing else.
# Every estimate, interval, p value and count that v2 produced is unchanged;
# v3 only adds columns. Running v3 and v2 on the same workbook gives identical
# fold_change / ci_lower / ci_upper / p_value / tau2 / I2 / k columns.
#
#   (a) PREDICTION INTERVALS. A confidence interval describes the precision of
#       the pooled mean effect. With heterogeneity this large it is not the
#       interval a reader wants for "what should I expect in the next cohort".
#       The 95% prediction interval is added for every fitted contrast and every
#       subgroup: exp(b +/- t(df) * sqrt(SE^2 + tau^2)), with SE the cluster-robust
#       standard error and df the number of contributing studies minus two
#       (IntHout et al. 2016, BMJ Open 6:e010247). Where metafor's own predict()
#       returns a prediction interval for the fitted object it is used instead,
#       and any disagreement beyond 0.001 is printed.
#
#   (b) MULTIPLICITY. Twenty contrasts are fitted across four variants and four
#       genetic models, so a nominal p < 0.05 somewhere is expected by chance.
#       Benjamini-Hochberg false discovery rate q values are added across the
#       family of fitted contrasts (tables/genetic_models_table.csv, column
#       q_value_BH). The CYP3A5 dominant model is the prespecified primary
#       comparison; everything else in that table is exploratory and should be
#       read against the q value, not the p value.
#
# ---- v2 header follows ------------------------------------------------------
# TACROLIMUS PHARMACOGENETICS - GENETIC MODELS, REVISION (v2, 2026-11-25)
#
# Copy of genetic_models_v1.R (left untouched in genetic-models-v1/) changed only
# to answer the written comments on the v13-4 manuscript:
#   (1) the contrast is log(comparison) - log(reference); this was always what the
#       code did (v1 line 359), only the manuscript wording said the opposite.
#   (2) outcome_mode - which outcome scale enters the models:
#         "C0D"   only rows with a C0/D mean AND SD (the primary analysis)
#         "C0"    only rows analysed on the C0 scale because C0/D was not usable
#                 (disjoint from "C0D"; reported separately)
#         "mixed" v1 behaviour (C0/D where usable, else C0) - reproduces v1
#       In every mode both arms of a contrast must be on the same scale; v1 did
#       not check this.
#   (3) mediqr_mode - rows whose summary statistics are medians:
#         "asis"    carried as if mean/SD (v1 behaviour)
#         "exclude" dropped
#         "convert" converted where Q1 and Q3 are recoverable (Wan 2014 SD,
#                   Luo 2018 mean); medians that cannot be converted are dropped
#   Each combination writes to its own outputs-gm2_<outcome>_<mediqr>_<main|sensitivity>
#   folder. Contrast tables also carry the metric and median flag of each arm.
#
# ---- original v1 header follows ---------------------------------------------
# TACROLIMUS PHARMACOGENETICS - GENETIC MODELS (v1, 2026-11-09)
#
# Built in response to Dr Rais's feedback of 09 Nov 2026:
#   - genotype notation everywhere; "expresser"/"non-expresser" is never a data label
#   - dominant / recessive / allelic models alongside the codominant one
#   - forest plots with per-study confidence intervals
#   - allele-level forest plot as well as the genotype-level one
#   - funnel plots with pseudo-95% confidence contours (the "triangle")
#
# Relationship to meta_analysis_v6_with_plots.R:
#   Same workbook, same exclusions, same rma.mv structure, same cluster-robust CIs.
#   What is new is (a) per-genotype sample sizes are used, (b) the variance of each
#   log mean is divided by n, (c) genotype cells are pooled to build the dominant and
#   recessive models, (d) contrast-level analysis drives the plots.
#
# Usage (VS Code):  source("genetic_models_v1.R", echo = TRUE)
#   variance_mode    "n"  -> vi = sd^2 / (n * mean^2)   [default; needs per-genotype n]
#                    "v6" -> vi = (sd / mean)^2          [v6 behaviour, ignores n]
#   drop_overlap_risk  FALSE = main run, TRUE = sensitivity run
#
# RERUNNING AFTER MORE EXTRACTION:
#   Nothing in this script needs editing when you add per-genotype sample sizes to
#   the workbook. Put the number either in the Sample Size column (one row per
#   genotype group) or inside the Genotype Groups label as "n=47". The script picks
#   up both, and every model widens automatically. Check n_coverage.csv after a run
#   to see what it found.
# =============================================================================

# ---- 0. SETUP ---------------------------------------------------------------
# Repository entry point. Settings come from config/config.yaml; the run mode
# ("main" or "sensitivity") is the first command-line argument.
#
#   Rscript scripts/01_genetic_models.R main          [config/config.yaml]
#   Rscript scripts/01_genetic_models.R sensitivity   [config/config.yaml]
#
# config keys used here:
#   workbook, sheet, output_dir, seed
#   outcome_mode   "C0D" (primary) | "C0" | "mixed"
#   mediqr_mode    "asis" | "exclude" | "convert"
#   sem_mode       "convert" | "asis"
#   manual_exclude list of Study IDs to drop
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "main"
cfg_path <- if (length(args) >= 2) args[2] else "config/config.yaml"
if (!mode %in% c("main", "sensitivity"))
  stop("First argument must be 'main' or 'sensitivity'.")
if (!file.exists(cfg_path)) {
  tmpl <- "config/config.yaml.template"
  if (!file.exists(tmpl)) stop("No config file and no template found: ", cfg_path)
  file.copy(tmpl, cfg_path)
  message("Created ", cfg_path, " from the template.")
}
if (!requireNamespace("yaml", quietly = TRUE))
  install.packages("yaml", repos = "https://cloud.r-project.org")
cfg <- yaml::read_yaml(cfg_path)

wb_path <- cfg$workbook
if (is.null(wb_path) || !file.exists(wb_path))
  stop("Workbook not found: ", wb_path, " (set 'workbook' in ", cfg_path, ")")
sheet_name <- if (is.null(cfg$sheet)) "Meta_Data_Extraction" else cfg$sheet
script_dir <- "scripts"

variance_mode     <- "n"
outcome_mode      <- if (is.null(cfg$outcome_mode)) "C0D"     else cfg$outcome_mode
mediqr_mode       <- if (is.null(cfg$mediqr_mode))  "asis"    else cfg$mediqr_mode
sem_mode          <- if (is.null(cfg$sem_mode))     "convert" else cfg$sem_mode
drop_overlap_risk <- identical(mode, "sensitivity")
manual_exclude    <- if (is.null(cfg$manual_exclude)) character(0) else unlist(cfg$manual_exclude)
stopifnot(outcome_mode %in% c("C0D", "C0", "mixed"),
          mediqr_mode %in% c("asis", "exclude", "convert"),
          sem_mode %in% c("convert", "asis"))

run_tag  <- paste0(outcome_mode, "_", mediqr_mode,
                   if (sem_mode == "asis") "_semasis" else "", "_", mode)
out_dir  <- file.path(if (is.null(cfg$output_dir)) "results" else cfg$output_dir, run_tag)
plot_dir <- file.path(out_dir, "plots")
tab_dir  <- file.path(out_dir, "tables")
for (d in c(out_dir, plot_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, paste0("run_log_", run_tag, ".txt")), split = TRUE)

required_packages <- c("readxl", "dplyr", "tidyr", "stringr", "metafor", "purrr", "tibble")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, repos = "https://cloud.r-project.org")
  library(pkg, character.only = TRUE)
}
set.seed(if (is.null(cfg$seed)) 20260913 else cfg$seed)
options(stringsAsFactors = FALSE, width = 150)
cat("Run:", run_tag, "| mode:", mode, "\n")
cat("outcome_mode:", outcome_mode, "| mediqr_mode:", mediqr_mode, "| sem_mode:", sem_mode,
    "| drop_overlap_risk:", drop_overlap_risk, "\n")
cat("outputs ->", out_dir, "\n")
cat("metafor:", as.character(packageVersion("metafor")), "| R:", R.version.string, "\n")

# ---- 1. IMPORT AND TIDY -----------------------------------------------------
safe_clean <- function(df) {
  nm <- names(df)
  nm <- str_replace_all(nm, "[\u00A0\u2007\u202F\uFEFF]", " ")
  nm <- str_squish(nm)
  nm <- str_replace_all(nm, "[^A-Za-z0-9]+", "_")
  nm <- str_to_lower(nm)
  nm <- str_replace_all(nm, "^_+|_+$", "")
  nm <- ifelse(nm == "", paste0("col_", seq_along(nm)), nm)
  names(df) <- make.unique(nm, sep = "_")
  df
}

extraction <- read_excel(wb_path, sheet = sheet_name) %>% safe_clean()
cat("\nRows imported:", nrow(extraction), "\n")

extraction <- extraction %>%
  rename_with(~ "snp_rsid",        .cols = any_of(c("snp_rsid","snp_rs_id","snp_id","rsid","snp"))) %>%
  rename_with(~ "gene",            .cols = any_of(c("gene","gene_name","target_gene"))) %>%
  rename_with(~ "genotype_groups", .cols = any_of(c("genotype_groups","genotype_group","genotypes","genotype"))) %>%
  rename_with(~ "sample_size",     .cols = any_of(c("sample_size","n","n_total"))) %>%
  rename_with(~ "population_adult_pediatric",
              .cols = any_of(c("population_adult_pediatric","population_adult_paediatric","population","age_group"))) %>%
  rename_with(~ "organ_type",      .cols = any_of(c("organ_type","organ","transplant_type"))) %>%
  rename_with(~ "ethnicity",       .cols = any_of(c("ethnicity","ancestry","ethnicity_ancestry"))) %>%
  rename_with(~ "c0_mean",         .cols = any_of(c("c0_mean","c0","trough_mean"))) %>%
  rename_with(~ "c0_sd",           .cols = any_of(c("c0_sd","sd_c0","trough_sd"))) %>%
  rename_with(~ "c0_d_mean",       .cols = any_of(c("c0_d_mean","c0d_mean","c0_d"))) %>%
  rename_with(~ "c0_d_sd",         .cols = any_of(c("c0_d_sd","c0d_sd","sd_c0_d"))) %>%
  rename_with(~ "nos_quality_score", .cols = any_of(c("nos_quality_score","nos_score","nos"))) %>%
  rename_with(~ "study_id",        .cols = any_of(c("study_id","studyid","id"))) %>%
  rename_with(~ "tacrolimus_timepoint", .cols = any_of(c("tacrolimus_timepoint","timepoint","time_point")))

required_cols <- c("study_id","first_author","year","gene","snp_rsid","genotype_groups",
                   "sample_size","organ_type","population_adult_pediatric",
                   "c0_mean","c0_sd","c0_d_mean","c0_d_sd","nos_quality_score","notes")
if (!"ethnicity" %in% names(extraction)) extraction$ethnicity <- NA_character_
missing_cols <- setdiff(required_cols, names(extraction))
if (length(missing_cols) > 0) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

num_cols <- c("c0_mean","c0_sd","c0_d_mean","c0_d_sd","sample_size","nos_quality_score")
extraction <- extraction %>%
  mutate(
    across(any_of(num_cols), ~ suppressWarnings(as.numeric(.x))),
    year  = suppressWarnings(as.integer(year)),
    notes = coalesce(as.character(notes), ""),
    genotype_groups = str_squish(as.character(genotype_groups)),
    gl    = str_to_lower(coalesce(genotype_groups, "")),
    is_pediatric = str_detect(str_to_lower(coalesce(population_adult_pediatric, "")), "pediatric|paediatric"),
    eth_l = str_to_lower(coalesce(as.character(ethnicity), "")),
    ancestry = case_when(
      str_detect(eth_l, "chinese|han|japan|korea|taiwan|east asian|mongol") ~ "East Asian",
      str_detect(eth_l, "indian|pakistan|sri lanka|bangladesh|south asian|nepal") ~ "South Asian",
      str_detect(eth_l, "thai|malay|indonesi|vietnam|filipin|myanmar|burm|southeast asian") ~ "Southeast Asian",
      str_detect(eth_l, "caucasian|white|europ|spanish|polish|italian|french|german|dutch|serbian|romanian|hungarian|czech|greek|turkish|norweg|swedish|belg|portug") ~ "European",
      str_detect(eth_l, "egypt|tunisia|moroc|saudi|iran|persian|arab|emirat|jordan|leban|kuwait|mena|north african") ~ "MENA",
      str_detect(eth_l, "african|black|nigeria|ghana|kenya|ethiop|south africa") ~ "African",
      str_detect(eth_l, "brazil|mexic|hispanic|latin|colomb|argentin|chile|peru") ~ "Latin American",
      TRUE ~ "Mixed / unspecified"),
    organ_clean = case_when(
      str_detect(str_to_lower(coalesce(organ_type, "")), "kidney") ~ "Kidney",
      str_detect(str_to_lower(coalesce(organ_type, "")), "liver")  ~ "Liver",
      str_detect(str_to_lower(coalesce(organ_type, "")), "heart")  ~ "Heart",
      str_detect(str_to_lower(coalesce(organ_type, "")), "lung")   ~ "Lung",
      TRUE ~ "Mixed"),
    time_window = case_when(
      str_detect(str_to_lower(coalesce(tacrolimus_timepoint, "")),
                 "day|1\\s*mo|1\\s*month|early|discharge|post-?op") ~ "Early (<3 mo)",
      str_detect(str_to_lower(coalesce(tacrolimus_timepoint, "")),
                 "6\\s*mo|6\\s*month|12\\s*mo|year|stable|maintenance") ~ "Stable (>=6 mo)",
      TRUE ~ "Unspecified")
  )

# ---- 2. SNP ASSIGNMENT AND STUDY-LEVEL EXCLUSIONS ---------------------------
targets <- c("rs776746","rs2242480","rs35599367","rs1045642","rs2032582","rs1128503")
hits  <- sapply(targets, function(t) str_detect(coalesce(as.character(extraction$snp_rsid), ""), t))
n_hit <- rowSums(hits)
extraction$snp_clean <- case_when(
  n_hit == 1 ~ targets[max.col(hits * 1, ties.method = "first")],
  n_hit >  1 ~ "MULTI",
  TRUE       ~ NA_character_)
cat("Rows naming >1 target SNP (set aside):", sum(n_hit > 1), "\n")

extraction <- extraction %>%
  mutate(excl_reason = case_when(
    str_detect(study_id, "DUPLICATE-RISK") ~ "Study ID flag: DUPLICATE-RISK",
    drop_overlap_risk & str_detect(study_id, "OVERLAP-RISK") ~ "Study ID flag: OVERLAP-RISK (sensitivity run)",
    study_id %in% manual_exclude ~ "manual exclusion",
    TRUE ~ NA_character_))
write.csv(extraction %>% filter(!is.na(excl_reason)) %>% count(study_id, excl_reason, name = "rows"),
          file.path(tab_dir, "studies_excluded.csv"), row.names = FALSE)

dat <- extraction %>% filter(is.na(excl_reason), !is.na(snp_clean), snp_clean != "MULTI")

n_before <- nrow(dat)
dat <- dat %>% filter(!str_detect(gl, "donor|graft"))
cat("Rows dropped (donor/graft genotype labels):", n_before - nrow(dat), "\n")

# ---- 3. GENOTYPE CLASSIFICATION - GENOTYPE NOTATION ONLY --------------------
# Phenotype words ("expresser", "non-expresser", "extensive/poor metaboliser") are
# read here ONLY to work out which genotypes a study pooled together. They never
# become a label. A study that reported only the pooled *1 carriers group is
# labelled "*1/*1 + *1/*3", which is the dominant-model group, not a fourth genotype.
dat <- dat %>%
  mutate(geno = case_when(
    # --- CYP3A5 rs776746 -----------------------------------------------------
    snp_clean == "rs776746" & str_detect(gl, "non-?\\s*express|poor\\s*metab") ~ "*3/*3",
    snp_clean == "rs776746" & (str_detect(gl, "express|extensive\\s*metab|\\*1\\s*carrier") |
                               str_detect(gl, "\\*1/\\*1\\s*(\\+|or|and|,|/)\\s*\\*1/\\*3") |
                               str_detect(gl, "\\*1/\\*3\\s*(\\+|or|and|,|/)\\s*\\*1/\\*1")) ~ "*1/*1 + *1/*3",
    snp_clean == "rs776746" & str_detect(gl, "\\*1/\\*1") ~ "*1/*1",
    snp_clean == "rs776746" & str_detect(gl, "\\*1/\\*3") ~ "*1/*3",
    snp_clean == "rs776746" & str_detect(gl, "\\*3/\\*3") ~ "*3/*3",
    # --- ABCB1 3435C>T and 1236C>T ------------------------------------------
    snp_clean %in% c("rs1045642","rs1128503") &
      str_detect(gl, "\\+|carrier|\\bor\\b|\\bvs\\b|&|haplotype") ~ NA_character_,
    snp_clean %in% c("rs1045642","rs1128503") & str_detect(gl, "\\bcc\\b|c/c") ~ "CC",
    snp_clean %in% c("rs1045642","rs1128503") & str_detect(gl, "\\bct\\b|\\btc\\b|c/t") ~ "CT",
    snp_clean %in% c("rs1045642","rs1128503") & str_detect(gl, "\\btt\\b|t/t") ~ "TT",
    # --- ABCB1 2677G>T/A -----------------------------------------------------
    snp_clean == "rs2032582" & str_detect(gl, "\\bgg\\b|g/g|wild") ~ "GG",
    snp_clean == "rs2032582" & str_detect(gl, "gt|ga|g/t|g/a") ~ "GT/GA",
    snp_clean == "rs2032582" & str_detect(gl, "tt|ta|aa|t/t|a/a") ~ "TT/TA/AA",
    # --- CYP3A4*22 and *1G (two groups only) ---------------------------------
    snp_clean %in% c("rs35599367","rs2242480") &
      str_detect(gl, "\\bvs\\b|\\bversus\\b|not stated") ~ NA_character_,
    snp_clean == "rs35599367" & str_detect(gl, "\\*22|\\bct\\b|\\bga\\b") ~ "*22 carrier",
    snp_clean == "rs35599367" & str_detect(gl, "\\*1/\\*1|\\bcc\\b|\\bgg\\b") ~ "*1/*1",
    snp_clean == "rs2242480" & str_detect(gl, "\\*1g|\\bct\\b|\\btt\\b|\\bga\\b|\\baa\\b") ~ "*1G carrier",
    snp_clean == "rs2242480" & str_detect(gl, "\\*1/\\*1|\\bcc\\b") ~ "*1/*1",
    TRUE ~ NA_character_),
    # copies of the variant / expressed allele, for the allelic model
    allele_n = case_when(
      snp_clean == "rs776746"  & geno == "*3/*3" ~ 0,
      snp_clean == "rs776746"  & geno == "*1/*3" ~ 1,
      snp_clean == "rs776746"  & geno == "*1/*1" ~ 2,
      snp_clean %in% c("rs1045642","rs1128503") & geno == "CC" ~ 0,
      snp_clean %in% c("rs1045642","rs1128503") & geno == "CT" ~ 1,
      snp_clean %in% c("rs1045642","rs1128503") & geno == "TT" ~ 2,
      snp_clean == "rs2032582" & geno == "GG" ~ 0,
      snp_clean == "rs2032582" & geno == "GT/GA" ~ 1,
      snp_clean == "rs2032582" & geno == "TT/TA/AA" ~ 2,
      TRUE ~ NA_real_))

dat <- dat %>% filter(!is.na(geno))
cat("Rows after genotype classification:", nrow(dat),
    "| studies:", n_distinct(dat$study_id), "\n")

# ---- 4. PER-GENOTYPE SAMPLE SIZE -------------------------------------------
# Source 1: an "n=47" written inside the Genotype Groups label.
# Source 2: the Sample Size column, but ONLY where it varies between the genotype
#   rows of the same study x SNP x timepoint - if every row carries the same number
#   it is the study total repeated, not a per-genotype n, and is not used.
# Timepoint key used only for pairing arms within a study. "Early post-op
# (median 3.5d)" and "Early post-op (median 3.5d, range 2-8d)" are the same
# timepoint written twice; without this they never pair and the study is lost.
dat <- dat %>%
  mutate(tp_key = str_squish(str_to_lower(
           str_replace_all(str_replace(coalesce(tacrolimus_timepoint, ""), ";.*$", ""),
                           "\\([^)]*\\)", "")))) %>%
  mutate(n_label = suppressWarnings(as.numeric(coalesce(
           str_match(gl, "total\\s*n\\s*=\\s*(\\d{1,5})")[, 2],     # v2: "... n=1 + ... n=8, total n=9"
           str_match(gl, "n\\s*=\\s*(\\d{1,5})")[, 2])))) %>%
  group_by(study_id, snp_clean, tp_key) %>%
  mutate(col_is_per_geno = n() >= 2 & all(!is.na(sample_size)) & n_distinct(sample_size) > 1) %>%
  ungroup() %>%
  mutate(
    n_geno   = case_when(!is.na(n_label) ~ n_label,
                         col_is_per_geno ~ sample_size,
                         TRUE ~ NA_real_),
    n_source = case_when(!is.na(n_label) ~ "label n=",
                         col_is_per_geno ~ "Sample Size column",
                         TRUE ~ "missing"))

cat("\nPer-genotype n coverage:\n"); print(table(dat$n_source))
write.csv(
  dat %>% count(snp_clean, n_source, name = "rows") %>% arrange(snp_clean, n_source),
  file.path(tab_dir, "n_coverage.csv"), row.names = FALSE)
write.csv(
  dat %>% filter(n_source == "missing") %>%
    select(study_id, first_author, year, snp_clean, genotype_groups,
           tacrolimus_timepoint, sample_size) %>% arrange(study_id),
  file.path(tab_dir, "rows_missing_per_genotype_n.csv"), row.names = FALSE)
cat("Rows still needing a per-genotype n are listed in tables/rows_missing_per_genotype_n.csv\n")

# ---- 5. EFFECT SIZE ---------------------------------------------------------
# The mean and the SD must come from the SAME metric. Falling back on the two
# columns independently (coalesce(c0_d_mean, c0_mean) alongside coalesce(c0_d_sd,
# c0_sd)) pairs a C0/D central value with the SD of C0 whenever a study reports
# C0/D without a dispersion - different quantity, different units. Fernando 2019
# is the clearest case: C0/D 181.3 (a median, no SD reported) was being paired
# with the C0 SD of 2.99, a 1.6% CV, which gave that study enormous weight.
dat <- dat %>%
  mutate(use_cd      = !is.na(c0_d_mean) & !is.na(c0_d_sd) & c0_d_mean > 0 & c0_d_sd > 0,
         use_c0      = !use_cd & !is.na(c0_mean) & !is.na(c0_sd) & c0_mean > 0 & c0_sd > 0,
         eff_metric  = case_when(use_cd ~ "C0/D", use_c0 ~ "C0", TRUE ~ NA_character_),
         mean_val    = case_when(use_cd ~ c0_d_mean, use_c0 ~ c0_mean, TRUE ~ NA_real_),
         sd_val      = case_when(use_cd ~ c0_d_sd,   use_c0 ~ c0_sd,   TRUE ~ NA_real_))

# v2: summary-statistic type of each row, read from the Data Type column (free
# text). A row is a median row when "median" is named and either no mean is named
# or the median is named first (e.g. "Median (range) for dose-normalised Tac;
# mean+/-SD for eGFR"). Notes that say the stored value is a median count too.
dt_col <- intersect(c("data_type_mean_sd_or_median_iqr", "data_type"), names(dat))[1]
dat <- dat %>%
  mutate(dt_l = str_to_lower(coalesce(as.character(.data[[dt_col]]), "")),
         notes_l = str_to_lower(notes),
         pos_med  = str_locate(dt_l, "median")[, 1],
         pos_mean = str_locate(dt_l, "mean")[, 1],
         is_median = (!is.na(pos_med) & (is.na(pos_mean) | pos_med < pos_mean)) |
                     str_detect(notes_l, "stored as median|median,? not mean|values are medians"),
         median_kind = case_when(!is_median ~ NA_character_,
                                 str_detect(dt_l, "iqr|q1|quartile|interquartile|25") ~ "IQR",
                                 str_detect(dt_l, "range") ~ "range",
                                 TRUE ~ "unspecified")) %>%
  select(-pos_med, -pos_mean)
# A "Median (range)" label can refer to C/D only while C0 is printed as mean+/-SD
# (Jabbari Hagh 2023: "C=9+/-4.35 ng/mL. C/D=1.2 (median, range ...)"). Such rows
# are not medians on the C0 scale they are analysed on.
dat <- dat %>%
  mutate(is_median = is_median &
           !(eff_metric %in% "C0" &
             (str_detect(notes_l, "\\bc\\s*=\\s*[0-9.]+\\s*(\u00b1|\\+/-)") |
              (!is.na(c0_d_mean) & is.na(c0_d_sd)))))   # the median is the C/D, which has no spread
cat("\nRows flagged as medians on the scale analysed:", sum(dat$is_median, na.rm = TRUE), "\n")

# v2: dispersion type. "SEM"/"SE" in the Data Type column means the SD column
# holds a standard error; "geometric mean/SD" means a geometric SD (a factor).
dat <- dat %>%
  mutate(is_sem = str_detect(dt_l, "\\bsem\\b|\\bse\\b|standard error|\\+sem|\u00b1se") &
                  !str_detect(dt_l, "sd vs sem not stated"),
         is_geo_sd = str_detect(dt_l, "geometric mean/sd|geo sd") & !is_sem,
         sd_handling = case_when(is_sem & sem_mode == "convert" ~ "SE x sqrt(n)",
                                 is_sem ~ "SE used as SD (asis)",
                                 is_geo_sd & sem_mode == "convert" ~ "geometric SD -> mean x ln(GSD)",
                                 is_geo_sd ~ "geometric SD used as SD (asis)",
                                 TRUE ~ "as reported"))
if (sem_mode == "convert") {
  dat <- dat %>%
    mutate(sd_val = case_when(is_sem & !is.na(n_geno) ~ sd_val * sqrt(n_geno),
                              is_geo_sd & !is.na(sd_val) & sd_val > 1 ~ mean_val * log(sd_val),
                              TRUE ~ sd_val))
}
cat("Rows with SE in the SD column:", sum(dat$is_sem), "| geometric-SD rows:", sum(dat$is_geo_sd),
    "| sem_mode =", sem_mode, "\n")
n_mismatch <- sum(!is.na(dat$c0_d_mean) & is.na(dat$c0_d_sd) & !is.na(dat$c0_sd))
cat("\nRows where C0/D has no SD and the C0 SD was previously borrowed:", n_mismatch,
    "- now taken from C0, or dropped if C0 is incomplete\n")
write.csv(dat %>% filter(!is.na(c0_d_mean), is.na(c0_d_sd), !is.na(c0_sd)) %>%
            select(study_id, snp_clean, genotype_groups, tacrolimus_timepoint,
                   c0_mean, c0_sd, c0_d_mean, c0_d_sd, eff_metric),
          file.path(tab_dir, "metric_mismatch_rows.csv"), row.names = FALSE)
dat <- dat %>% filter(!is.na(mean_val), !is.na(sd_val), mean_val > 0, sd_val > 0)
cat("Effect metric used:\n"); print(table(dat$eff_metric))

# v2: median handling (before the n filter so the audit sees every candidate row)
source_if <- file.path(script_dir, "mediqr_conversion.R")
if (mediqr_mode == "convert") {
  if (!file.exists(source_if)) stop("mediqr_conversion.R not found next to the script")
  source(source_if)            # defines convert_medians(dat) -> dat
}
dat$median_handling <- ifelse(dat$is_median, mediqr_mode, "not a median")
if (mediqr_mode == "exclude") {
  cat("mediqr_mode = 'exclude': dropping", sum(dat$is_median), "median rows\n")
  dat <- dat %>% filter(!is_median)
} else if (mediqr_mode == "convert") {
  dat <- convert_medians(dat)  # converts what it can, sets median_handling, drops the rest
}

# v2: outcome scale
if (outcome_mode == "C0D") dat <- dat %>% filter(eff_metric == "C0/D")
if (outcome_mode == "C0")  dat <- dat %>% filter(eff_metric == "C0")
cat("outcome_mode =", outcome_mode, "-> rows kept by metric:\n"); print(table(dat$eff_metric))

if (variance_mode == "n") {
  n_drop <- sum(is.na(dat$n_geno))
  cat("\nvariance_mode = 'n': dropping", n_drop,
      "rows with no per-genotype n (they return automatically once extracted)\n")
  dat <- dat %>% filter(!is.na(n_geno), n_geno > 0) %>%
    mutate(yi = log(mean_val), vi = sd_val^2 / (n_geno * mean_val^2))
} else {
  dat <- dat %>% mutate(yi = log(mean_val), vi = (sd_val / mean_val)^2)
}
dat <- dat %>% filter(is.finite(yi), is.finite(vi), vi > 0) %>% mutate(sei = sqrt(vi))
cat("Analysis rows:", nrow(dat), "| studies:", n_distinct(dat$study_id), "\n")
print(table(dat$snp_clean))
write.csv(dat %>% select(study_id, first_author, year, snp_clean, genotype_groups, geno,
                         tacrolimus_timepoint, n_geno, eff_metric, mean_val, sd_val,
                         is_median, median_kind, median_handling, sd_handling,
                         data_type = all_of(dt_col), c0_mean, c0_sd, c0_d_mean, c0_d_sd, notes),
          file.path(tab_dir, "analysis_rows_audit.csv"), row.names = FALSE)
cat("Row-level audit (metric, median flag) -> tables/analysis_rows_audit.csv\n")
cat("Median rows entering the models:", sum(dat$is_median), "from",
    n_distinct(dat$study_id[dat$is_median]), "studies\n")

# ---- 6. POOLING TWO GENOTYPE CELLS ------------------------------------------
# Standard combination of two independent groups (Cochrane Handbook 6.5.2.10).
# Used to build the dominant and recessive groups from studies that reported the
# three genotypes separately. Needs a per-genotype n in both cells.
pool_cells <- function(n1, m1, s1, n2, m2, s2) {
  n <- n1 + n2
  m <- (n1 * m1 + n2 * m2) / n
  s <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2 + (n1 * n2 / n) * (m1 - m2)^2) / (n - 1))
  list(n = n, mean = m, sd = s)
}

# Build one analysis frame for a given SNP and genetic model.
#   ref_levels / cmp_levels : genotype labels going into each arm
#   reported  : a label a study may have reported already as the pooled arm
build_model_data <- function(d, snp, ref_levels, cmp_levels, reported = NA_character_) {
  sub <- d %>% filter(snp_clean == snp)
  if (nrow(sub) == 0) return(NULL)
  keys <- sub %>% distinct(study_id, tp_key)
  out <- list()
  for (i in seq_len(nrow(keys))) {
    k  <- keys[i, ]
    ce <- sub %>% filter(study_id == k$study_id, tp_key == k$tp_key)
    arm <- function(levels_vec, pooled_label) {
      # single-genotype arm. Usually one row, but several source labels can
      # collapse to one class (*1/*1G and *1G/*1G both become "*1G carrier",
      # *1/*22 and *22/*22 both become "*22 carrier"), in which case the rows are
      # combined into the one arm the class describes.
      if (length(levels_vec) == 1) {
        direct <- ce %>% filter(geno == levels_vec)
        if (nrow(direct) == 1)
          return(list(mean = direct$mean_val, sd = direct$sd_val,
                      n = direct$n_geno, src = "reported",
                      metric = direct$eff_metric, med = direct$is_median))
        if (nrow(direct) >= 2 && all(!is.na(direct$n_geno)) && all(direct$n_geno > 0) &&
            n_distinct(direct$genotype_groups) == nrow(direct) &&
            (!strict_metric || n_distinct(direct$eff_metric) == 1)) {
          acc <- list(n = direct$n_geno[1], mean = direct$mean_val[1], sd = direct$sd_val[1])
          for (j in 2:nrow(direct))
            acc <- pool_cells(acc$n, acc$mean, acc$sd,
                              direct$n_geno[j], direct$mean_val[j], direct$sd_val[j])
          return(list(mean = acc$mean, sd = acc$sd, n = acc$n, src = "synthesised",
                      metric = direct$eff_metric[1], med = any(direct$is_median)))
        }
        return(NULL)
      }
      # pooled arm: take the study's own pooled group if it reported one ...
      if (!is.na(pooled_label)) {
        rep_row <- ce %>% filter(geno == pooled_label)
        if (nrow(rep_row) == 1)
          return(list(mean = rep_row$mean_val, sd = rep_row$sd_val,
                      n = rep_row$n_geno, src = "reported pooled",
                      metric = rep_row$eff_metric, med = rep_row$is_median))
      }
      # ... otherwise build it, but ONLY when every constituent genotype is
      # present with an n. A study reporting just one of the two cells tells us
      # nothing about the pooled group and is skipped rather than guessed at.
      parts <- ce %>% filter(geno %in% levels_vec)
      if (nrow(parts) == length(levels_vec) && all(!is.na(parts$n_geno)) &&
          all(parts$n_geno > 0) && length(levels_vec) == 2 &&
          (!strict_metric || n_distinct(parts$eff_metric) == 1)) {
        p <- pool_cells(parts$n_geno[1], parts$mean_val[1], parts$sd_val[1],
                        parts$n_geno[2], parts$mean_val[2], parts$sd_val[2])
        return(list(mean = p$mean, sd = p$sd, n = p$n, src = "synthesised",
                    metric = parts$eff_metric[1], med = any(parts$is_median)))
      }
      NULL
    }
    a_ref <- arm(ref_levels, NA_character_)
    a_cmp <- arm(cmp_levels, reported)
    if (is.null(a_ref) || is.null(a_cmp)) next
    # v2: both arms must be on the same outcome scale
    if (a_ref$metric != a_cmp$metric) {
      n_mixed_metric <<- n_mixed_metric + 1
      mixed_log[[length(mixed_log) + 1]] <<- tibble(study_id = k$study_id, snp = snp,
        timepoint = ce$tacrolimus_timepoint[1], metric_ref = a_ref$metric, metric_cmp = a_cmp$metric,
        ref = paste(ref_levels, collapse = "+"), cmp = paste(cmp_levels, collapse = "+"))
      if (strict_metric) next
    }
    if (is.na(a_ref$mean) || is.na(a_cmp$mean) || a_ref$mean <= 0 || a_cmp$mean <= 0) next
    if (is.na(a_ref$sd) || is.na(a_cmp$sd) || a_ref$sd <= 0 || a_cmp$sd <= 0) next
    meta1 <- ce[1, ]
    v_of <- function(a) if (variance_mode == "n") {
      if (is.na(a$n) || a$n <= 0) NA_real_ else a$sd^2 / (a$n * a$mean^2)
    } else (a$sd / a$mean)^2
    v_ref <- v_of(a_ref); v_cmp <- v_of(a_cmp)
    if (is.na(v_ref) || is.na(v_cmp)) next
    out[[length(out) + 1]] <- tibble(
      study_id = k$study_id, first_author = meta1$first_author, year = meta1$year,
      timepoint = meta1$tacrolimus_timepoint, snp = snp,
      organ_clean = meta1$organ_clean, time_window = meta1$time_window,
      ancestry = meta1$ancestry,
      is_pediatric = meta1$is_pediatric, nos = meta1$nos_quality_score,
      n_ref = a_ref$n, mean_ref = a_ref$mean, sd_ref = a_ref$sd, src_ref = a_ref$src,
      n_cmp = a_cmp$n, mean_cmp = a_cmp$mean, sd_cmp = a_cmp$sd, src_cmp = a_cmp$src,
      metric = if (a_ref$metric == a_cmp$metric) a_ref$metric else "mixed", median_ref = a_ref$med, median_cmp = a_cmp$med,
      yi = log(a_cmp$mean) - log(a_ref$mean),      # log fold-change vs reference
      vi = v_cmp + v_ref)
  }
  if (length(out) == 0) return(NULL)
  bind_rows(out) %>% filter(is.finite(yi), is.finite(vi), vi > 0) %>% mutate(sei = sqrt(vi))
}

# ---- 6b. PREDICTION INTERVALS (v3) ------------------------------------------
# pred_interval() returns the 95% prediction interval on the log scale for a
# fitted model. metafor's predict() is tried first; the explicit IntHout form is
# the fallback and the cross-check.
pred_interval <- function(fit, use, tau2, k_studies) {
  b    <- as.numeric(coef(use))
  se   <- as.numeric(use$se)
  dfpi <- max(k_studies - 2, 1)
  man  <- b + c(-1, 1) * qt(0.975, dfpi) * sqrt(se^2 + tau2)
  pr   <- tryCatch(predict(use), error = function(e) NULL)
  if (!is.null(pr) && !is.null(pr$pi.lb) && is.finite(as.numeric(pr$pi.lb))) {
    mf <- c(as.numeric(pr$pi.lb), as.numeric(pr$pi.ub))
    if (max(abs(exp(mf) - exp(man))) > 0.001)
      cat(sprintf("   note: predict() PI %.3f-%.3f vs IntHout PI %.3f-%.3f (metafor used)\n",
                  exp(mf[1]), exp(mf[2]), exp(man[1]), exp(man[2])))
    return(mf)
  }
  man
}

# ---- 7. FITTING -------------------------------------------------------------
strict_metric  <- outcome_mode != "mixed"   # "mixed" reproduces v1 exactly
mixed_log      <- list()
n_mixed_metric <- 0       # v2: contrasts skipped because the arms were on different scales
gm_results <- list()      # per-contrast summary rows
gm_data    <- list()      # per-contrast analysis frames, for the plots

fit_contrast <- function(d, snp, model, contrast_label, ref_levels, cmp_levels,
                         reported = NA_character_) {
  md <- build_model_data(d, snp, ref_levels, cmp_levels, reported)
  key <- paste(snp, model, sep = " | ")
  cat("\n--", snp, "|", model, "|", contrast_label, "--\n")
  if (is.null(md) || nrow(md) < 3 || n_distinct(md$study_id) < 2) {
    cat("   not fitted (needs >=3 comparisons from >=2 studies)\n")
    if (!is.null(md)) cat("   available:", nrow(md), "comparisons /",
                          n_distinct(md$study_id), "studies\n")
    gm_results[[paste(key, contrast_label)]] <<- tibble(
      snp = snp, model = model, contrast = contrast_label,
      k_comparisons = if (is.null(md)) 0L else nrow(md),
      k_studies = if (is.null(md)) 0L else n_distinct(md$study_id),
      fold_change = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
      pi_lower = NA_real_, pi_upper = NA_real_,
      p_value = NA_real_, tau2 = NA_real_, I2 = NA_real_, fitted = FALSE)
    return(invisible(NULL))
  }
  cat("   comparisons:", nrow(md), "| studies:", n_distinct(md$study_id),
      "| reference arm sources:", paste(names(table(md$src_ref)), table(md$src_ref),
                                        collapse = ", "), "\n")
  fit <- tryCatch(rma.mv(yi, vi, random = ~ 1 | study_id, data = md,
                         method = "REML", test = "t"),
                  error = function(e) { cat("   error:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) return(invisible(NULL))
  fitr <- tryCatch(robust(fit, cluster = md$study_id), error = function(e) NULL)
  use  <- if (is.null(fitr)) fit else fitr
  b    <- as.numeric(coef(use))
  tau2 <- sum(as.numeric(fit$sigma2), na.rm = TRUE)
  vbar <- fit$k / sum(1 / fit$vi, na.rm = TRUE)
  I2   <- 100 * tau2 / (tau2 + vbar)
  cat(sprintf("   fold-change %.3f (95%% CI %.3f-%.3f), p = %s | tau2 %.3f, I2 %.1f%%\n",
              exp(b), exp(as.numeric(use$ci.lb)), exp(as.numeric(use$ci.ub)),
              format.pval(as.numeric(use$pval), digits = 3), tau2, I2))
  cat(sprintf("   inverted (reference / comparison): %.3f\n", exp(-b)))
  pivec <- pred_interval(fit, use, tau2, n_distinct(md$study_id))
  cat(sprintf("   95%% prediction interval %.3f-%.3f\n", exp(pivec[1]), exp(pivec[2])))
  gm_results[[paste(key, contrast_label)]] <<- tibble(
    snp = snp, model = model, contrast = contrast_label,
    k_comparisons = nrow(md), k_studies = n_distinct(md$study_id),
    fold_change = exp(b), ci_lower = exp(as.numeric(use$ci.lb)),
    ci_upper = exp(as.numeric(use$ci.ub)),
    pi_lower = exp(pivec[1]), pi_upper = exp(pivec[2]),
    p_value = as.numeric(use$pval),
    tau2 = tau2, I2 = I2, fitted = TRUE)
  gm_data[[paste(key, contrast_label)]] <<- md %>% mutate(model = model, contrast = contrast_label)
  invisible(fit)
}

# Allelic model. Each study contributes its OWN slope - the change in log C0/D per
# additional variant allele, estimated within that study - and those slopes are
# pooled. Fitting allele count against the raw log means instead would leave the
# between-study differences in baseline C0/D (assay, units, formulation, timepoint)
# inside the estimate, which is not a per-allele effect.
allele_slopes <- function(d, snp) {
  md <- d %>% filter(snp_clean == snp, !is.na(allele_n))
  if (nrow(md) == 0) return(NULL)
  res <- md %>% group_by(study_id, first_author, year, tp_key) %>%
    filter(n_distinct(allele_n) >= 2) %>%
    group_modify(~ {
      m <- tryCatch(lm(yi ~ allele_n, weights = 1 / vi, data = .x), error = function(e) NULL)
      if (is.null(m) || nrow(.x) < 2) return(tibble())
      s <- summary(m)$coefficients
      if (!("allele_n" %in% rownames(s))) return(tibble())
      se <- s["allele_n", "Std. Error"]
      # with exactly two points lm has no residual df; fall back to the arm SEs
      if (!is.finite(se) || se == 0 || nrow(.x) == 2) {
        two <- .x %>% arrange(allele_n)
        d_allele <- diff(range(two$allele_n))
        se <- sqrt(sum(two$vi)) / d_allele
      }
      tibble(slope = unname(s["allele_n", "Estimate"]), se = unname(se), k_geno = nrow(.x))
    }) %>% ungroup() %>% filter(is.finite(slope), is.finite(se), se > 0)
  if (nrow(res) == 0) NULL else res
}


fit_allelic <- function(d, snp) {
  cat("\n--", snp, "| allelic | per variant allele --\n")
  sl <- allele_slopes(d, snp)
  blank <- function(k, ks) tibble(
    snp = snp, model = "allelic", contrast = "per variant allele",
    k_comparisons = k, k_studies = ks, fold_change = NA_real_, ci_lower = NA_real_,
    ci_upper = NA_real_, pi_lower = NA_real_, pi_upper = NA_real_,
    p_value = NA_real_, tau2 = NA_real_, I2 = NA_real_, fitted = FALSE)
  if (is.null(sl) || nrow(sl) < 3 || n_distinct(sl$study_id) < 2) {
    cat("   not fitted (needs >=3 within-study slopes from >=2 studies)\n")
    gm_results[[paste(snp, "allelic")]] <<- blank(
      if (is.null(sl)) 0L else nrow(sl), if (is.null(sl)) 0L else n_distinct(sl$study_id))
    return(invisible(NULL))
  }
  fit <- tryCatch(rma.mv(yi = slope, V = se^2, random = ~ 1 | study_id, data = sl,
                         method = "REML", test = "t"),
                  error = function(e) { cat("   error:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) { gm_results[[paste(snp, "allelic")]] <<- blank(nrow(sl), n_distinct(sl$study_id))
                      return(invisible(NULL)) }
  fitr <- tryCatch(robust(fit, cluster = sl$study_id), error = function(e) NULL)
  use  <- if (is.null(fitr)) fit else fitr
  b <- as.numeric(coef(use))
  tau2 <- sum(as.numeric(fit$sigma2), na.rm = TRUE)
  vbar <- fit$k / sum(1 / fit$vi, na.rm = TRUE)
  cat("   within-study slopes:", nrow(sl), "| studies:", n_distinct(sl$study_id), "\n")
  cat(sprintf("   fold-change per allele %.3f (95%% CI %.3f-%.3f), p = %s\n",
              exp(b), exp(as.numeric(use$ci.lb)), exp(as.numeric(use$ci.ub)),
              format.pval(as.numeric(use$pval), digits = 3)))
  pivec <- pred_interval(fit, use, tau2, n_distinct(sl$study_id))
  cat(sprintf("   95%% prediction interval %.3f-%.3f\n", exp(pivec[1]), exp(pivec[2])))
  gm_results[[paste(snp, "allelic")]] <<- tibble(
    snp = snp, model = "allelic", contrast = "per variant allele",
    k_comparisons = nrow(sl), k_studies = n_distinct(sl$study_id),
    fold_change = exp(b), ci_lower = exp(as.numeric(use$ci.lb)),
    ci_upper = exp(as.numeric(use$ci.ub)),
    pi_lower = exp(pivec[1]), pi_upper = exp(pivec[2]),
    p_value = as.numeric(use$pval),
    tau2 = tau2, I2 = 100 * tau2 / (tau2 + vbar), fitted = TRUE)
  invisible(fit)
}

cat("\n=============================================================\n")
cat("  GENETIC MODELS\n")
cat("=============================================================\n")

# --- CYP3A5 rs776746 (reference = *3/*3) ------------------------------------
fit_contrast(dat, "rs776746", "codominant", "*1/*1 vs *3/*3",   "*3/*3", "*1/*1")
fit_contrast(dat, "rs776746", "codominant", "*1/*3 vs *3/*3",   "*3/*3", "*1/*3")
fit_contrast(dat, "rs776746", "dominant",   "*1/*1 + *1/*3 vs *3/*3",
             "*3/*3", c("*1/*1", "*1/*3"), reported = "*1/*1 + *1/*3")
fit_contrast(dat, "rs776746", "recessive",  "*1/*1 vs *1/*3 + *3/*3",
             c("*1/*3", "*3/*3"), "*1/*1")
fit_allelic(dat, "rs776746")

# --- ABCB1 3435C>T (reference = CC) -----------------------------------------
fit_contrast(dat, "rs1045642", "codominant", "CT vs CC", "CC", "CT")
fit_contrast(dat, "rs1045642", "codominant", "TT vs CC", "CC", "TT")
fit_contrast(dat, "rs1045642", "dominant",   "CT + TT vs CC", "CC", c("CT", "TT"))
fit_contrast(dat, "rs1045642", "recessive",  "TT vs CC + CT", c("CC", "CT"), "TT")
fit_allelic(dat, "rs1045642")

# --- ABCB1 2677G>T/A (reference = GG) ---------------------------------------
fit_contrast(dat, "rs2032582", "codominant", "GT/GA vs GG", "GG", "GT/GA")
fit_contrast(dat, "rs2032582", "codominant", "TT/TA/AA vs GG", "GG", "TT/TA/AA")
fit_contrast(dat, "rs2032582", "dominant",   "GT/GA + TT/TA/AA vs GG",
             "GG", c("GT/GA", "TT/TA/AA"))
fit_contrast(dat, "rs2032582", "recessive",  "TT/TA/AA vs GG + GT/GA",
             c("GG", "GT/GA"), "TT/TA/AA")
fit_allelic(dat, "rs2032582")

# --- ABCB1 1236C>T (reference = CC) -----------------------------------------
fit_contrast(dat, "rs1128503", "codominant", "CT vs CC", "CC", "CT")
fit_contrast(dat, "rs1128503", "codominant", "TT vs CC", "CC", "TT")
fit_contrast(dat, "rs1128503", "dominant",   "CT + TT vs CC", "CC", c("CT", "TT"))
fit_contrast(dat, "rs1128503", "recessive",  "TT vs CC + CT", c("CC", "CT"), "TT")
fit_allelic(dat, "rs1128503")

# --- CYP3A4 *22 and *1G (two groups only - dominant model only) -------------
fit_contrast(dat, "rs35599367", "dominant", "*22 carrier vs *1/*1", "*1/*1", "*22 carrier")
fit_contrast(dat, "rs2242480",  "dominant", "*1G carrier vs *1/*1", "*1/*1", "*1G carrier")

cat("\nContrasts whose two arms were on different scales (C0 vs C0/D):", n_mixed_metric,
    if (strict_metric) "- skipped\n" else "- KEPT (mixed mode reproduces v1)\n")
if (length(mixed_log) > 0)
  write.csv(distinct(bind_rows(mixed_log)), file.path(tab_dir, "mixed_metric_contrasts.csv"), row.names = FALSE)

# ---- 8. GENETIC MODELS TABLE ------------------------------------------------
gm_table <- bind_rows(gm_results) %>%
  mutate(across(c(fold_change, ci_lower, ci_upper, pi_lower, pi_upper), ~ round(.x, 3)),
         p_value = signif(p_value, 3),
         tau2 = round(tau2, 3), I2 = round(I2, 1),
         inverse_fc = round(1 / fold_change, 3))

# v3: Benjamini-Hochberg across the family of fitted contrasts. Not applied to the
# subgroup, sensitivity or leave-one-out tables, which are refits of one model
# rather than a family of separate questions.
gm_table$q_value_BH <- NA_real_
fit_idx <- which(gm_table$fitted & is.finite(gm_table$p_value))
gm_table$q_value_BH[fit_idx] <- signif(p.adjust(gm_table$p_value[fit_idx], method = "BH"), 3)
cat("\nBenjamini-Hochberg applied across", length(fit_idx), "fitted contrasts.\n")
cat("Contrasts with p < 0.05:", sum(gm_table$p_value[fit_idx] < 0.05),
    "| surviving FDR q < 0.05:", sum(gm_table$q_value_BH[fit_idx] < 0.05), "\n")
write.csv(gm_table, file.path(tab_dir, "genetic_models_table.csv"), row.names = FALSE)
cat("\n=============================================================\n")
cat("  GENETIC MODELS SUMMARY (tables/genetic_models_table.csv)\n")
cat("=============================================================\n")
print(as.data.frame(gm_table), row.names = FALSE)

if (length(gm_data) > 0) {
  write.csv(bind_rows(gm_data), file.path(tab_dir, "per_study_contrasts.csv"), row.names = FALSE)
  cat("\nPer-study contrasts written to tables/per_study_contrasts.csv\n")
}

# ---- 9. FOREST PLOTS (genotype level, with per-study CIs) -------------------
# Each row is one study's own log fold-change with its own confidence interval,
# which is possible because the per-genotype n gives every arm a standard error.
# Labels are the compact Study ID - SurnameYear - and nothing else. Where one
# study contributes more than one comparison (several timepoints), the repeats get
# a, b, c in the order they are plotted; tables/per_study_contrasts.csv carries the
# full Study ID, timepoint, arm means and sample sizes for every row.
compact_id <- function(study_id) {
  parts <- str_split_fixed(study_id, "_", 3)
  paste0(str_replace_all(parts[, 1], "[^A-Za-z0-9]", ""),
         str_replace_all(parts[, 2], "[^A-Za-z0-9]", ""))
}
suffixes <- c(letters, paste0(rep(letters, each = 26), letters))
slab_of <- function(md) {
  lab <- compact_id(md$study_id)
  for (u in unique(lab[duplicated(lab)])) {
    idx <- which(lab == u)
    lab[idx] <- paste0(u, suffixes[seq_along(idx)])
  }
  lab
}

forest_for <- function(key, file_stem, xlab = "C0/D fold-change vs reference") {
  md <- gm_data[[key]]
  if (is.null(md) || nrow(md) < 3) return(invisible(NULL))
  md <- md %>% arrange(desc(yi))
  fit <- tryCatch(rma(yi = md$yi, vi = md$vi, method = "REML"), error = function(e) NULL)
  if (is.null(fit)) return(invisible(NULL))
  h <- max(1400, 220 + 46 * nrow(md))
  png(file.path(plot_dir, paste0(file_stem, ".png")), width = 2200, height = h, res = 200)
  op <- par(mar = c(5, 4, 3, 2))
  forest(fit, atransf = exp, slab = slab_of(md), header = c("Study", "Fold-change [95% CI]"),
         xlab = xlab, refline = 0, digits = 2, cex = 0.75,
         mlab = sprintf("Random-effects (k = %d, %d studies)", nrow(md), n_distinct(md$study_id)))
  title(key, cex.main = 0.95)
  par(op); dev.off()
  cat("  plot:", paste0(file_stem, ".png"), "\n")
  invisible(fit)
}

cat("\n=============================================================\n")
cat("  PLOTS ->", plot_dir, "\n")
cat("=============================================================\n")

forest_keys <- list(
  c("rs776746 | codominant *1/*1 vs *3/*3",            "forest_CYP3A5_codominant_1-1_vs_3-3"),
  c("rs776746 | codominant *1/*3 vs *3/*3",            "forest_CYP3A5_codominant_1-3_vs_3-3"),
  c("rs776746 | dominant *1/*1 + *1/*3 vs *3/*3",      "forest_CYP3A5_dominant"),
  c("rs776746 | recessive *1/*1 vs *1/*3 + *3/*3",     "forest_CYP3A5_recessive"),
  c("rs1045642 | codominant TT vs CC",                 "forest_ABCB1_3435_TT_vs_CC"),
  c("rs1045642 | codominant CT vs CC",                 "forest_ABCB1_3435_CT_vs_CC"),
  c("rs1045642 | dominant CT + TT vs CC",              "forest_ABCB1_3435_dominant"),
  c("rs1045642 | recessive TT vs CC + CT",             "forest_ABCB1_3435_recessive"),
  c("rs2032582 | codominant TT/TA/AA vs GG",           "forest_ABCB1_2677_hom_vs_GG"),
  c("rs2032582 | dominant GT/GA + TT/TA/AA vs GG",     "forest_ABCB1_2677_dominant"),
  c("rs1128503 | codominant TT vs CC",                 "forest_ABCB1_1236_TT_vs_CC"),
  c("rs1128503 | dominant CT + TT vs CC",              "forest_ABCB1_1236_dominant"),
  c("rs35599367 | dominant *22 carrier vs *1/*1",      "forest_CYP3A4_22_dominant"),
  c("rs2242480 | dominant *1G carrier vs *1/*1",       "forest_CYP3A4_1G_dominant"))
forest_fits <- list()
for (fk in forest_keys) forest_fits[[fk[1]]] <- forest_for(fk[1], fk[2])

# ---- 10. ALLELE-LEVEL FOREST ------------------------------------------------
# One slope per study: the change in log C0/D per additional variant allele,
# estimated within that study, then pooled. This is the allele-level counterpart
# of the genotype forest plot.
for (snp in c("rs776746", "rs1045642", "rs2032582", "rs1128503")) {
  sl <- allele_slopes(dat, snp)
  cat("\n-- allele-level forest:", snp, "--\n")
  if (is.null(sl) || nrow(sl) < 3) { cat("   not enough studies\n"); next }
  sl <- sl %>% arrange(desc(slope))
  fit <- tryCatch(rma(yi = sl$slope, sei = sl$se, method = "REML"), error = function(e) NULL)
  if (is.null(fit)) { cat("   not fitted\n"); next }
  cat(sprintf("   pooled fold-change per allele %.3f (95%% CI %.3f-%.3f), p = %s, k = %d\n",
              exp(coef(fit)), exp(fit$ci.lb), exp(fit$ci.ub),
              format.pval(fit$pval, digits = 3), nrow(sl)))
  write.csv(sl, file.path(tab_dir, paste0("allele_slopes_", snp, ".csv")), row.names = FALSE)
  png(file.path(plot_dir, paste0("forest_allelic_", snp, ".png")),
      width = 2200, height = max(1400, 220 + 46 * nrow(sl)), res = 200)
  op <- par(mar = c(5, 4, 3, 2))
  forest(fit, atransf = exp,
         slab = slab_of(sl),
         header = c("Study", "Fold-change per allele [95% CI]"),
         xlab = "C0/D fold-change per variant allele", refline = 0, digits = 2, cex = 0.75,
         mlab = sprintf("Random-effects (k = %d studies)", nrow(sl)))
  title(paste(snp, "- allelic model"), cex.main = 0.95)
  par(op); dev.off()
  cat("   plot: forest_allelic_", snp, ".png\n", sep = "")
}

# ---- 11. FUNNEL PLOTS WITH PSEUDO-95% CONTOURS ------------------------------
# The contours ("the triangle") are the region within which 95% of studies would
# fall if there were no heterogeneity and no small-study effects. They can be drawn
# here because every point has a real standard error. They are a small-study-effect
# diagnostic, NOT a test of homogeneity - heterogeneity is what tau2 and I2 measure.
funnel_for <- function(key, file_stem) {
  md <- gm_data[[key]]
  if (is.null(md) || nrow(md) < 4) return(invisible(NULL))
  fit <- tryCatch(rma(yi = md$yi, vi = md$vi, method = "REML"), error = function(e) NULL)
  if (is.null(fit)) return(invisible(NULL))
  png(file.path(plot_dir, paste0(file_stem, ".png")), width = 1800, height = 1500, res = 200)
  funnel(fit, atransf = exp, level = c(90, 95, 99),
         shade = c("white", "gray85", "gray70"), refline = 0, back = "gray95",
         xlab = "C0/D fold-change vs reference", digits = 2,
         legend = TRUE, main = key, cex.main = 0.9)
  dev.off()
  eg <- tryCatch(regtest(fit, model = "lm"), error = function(e) NULL)
  rk <- tryCatch(ranktest(fit), error = function(e) NULL)
  cat(sprintf("  %-46s Egger p = %s | rank-correlation p = %s | k = %d\n", file_stem,
              if (is.null(eg)) "NA" else format.pval(eg$pval, digits = 3),
              if (is.null(rk)) "NA" else format.pval(rk$pval, digits = 3), nrow(md)))
  tibble(plot = file_stem, k = nrow(md),
         egger_p = if (is.null(eg)) NA_real_ else eg$pval,
         ranktest_p = if (is.null(rk)) NA_real_ else rk$pval)
}

cat("\nFunnel plots and small-study tests:\n")
funnel_tests <- bind_rows(lapply(forest_keys, function(fk)
  funnel_for(fk[1], sub("^forest_", "funnel_", fk[2]))))
if (nrow(funnel_tests) > 0)
  write.csv(funnel_tests, file.path(tab_dir, "small_study_tests.csv"), row.names = FALSE)

# ---- 12. SUBGROUPS AND LEAVE-ONE-OUT (CYP3A5 dominant model) ---------------
key_dom <- "rs776746 | dominant *1/*1 + *1/*3 vs *3/*3"
md <- gm_data[[key_dom]]
if (!is.null(md) && nrow(md) >= 5) {
  cat("\n=============================================================\n")
  cat("  CYP3A5 DOMINANT MODEL - SUBGROUPS AND SENSITIVITY\n")
  cat("=============================================================\n")
  sub_tab <- list()
  for (v in c("organ_clean", "time_window", "ancestry")) {
    for (lv in sort(unique(md[[v]]))) {
      s <- md[md[[v]] == lv, ]
      if (nrow(s) < 3 || n_distinct(s$study_id) < 2) next
      f <- tryCatch(rma.mv(yi, vi, random = ~ 1 | study_id, data = s, method = "REML"),
                    error = function(e) NULL)
      if (is.null(f)) next
      fr <- tryCatch(robust(f, cluster = s$study_id), error = function(e) f)
      t2s <- sum(as.numeric(f$sigma2), na.rm = TRUE)
      pis <- pred_interval(f, fr, t2s, n_distinct(s$study_id))
      sub_tab[[paste(v, lv)]] <- tibble(
        subgroup_var = v, subgroup = lv, k_comparisons = nrow(s),
        k_studies = n_distinct(s$study_id), fold_change = round(exp(coef(fr)), 3),
        ci_lower = round(exp(fr$ci.lb), 3), ci_upper = round(exp(fr$ci.ub), 3),
        pi_lower = round(exp(pis[1]), 3), pi_upper = round(exp(pis[2]), 3),
        p_value = signif(fr$pval, 3))
    }
  }
  pae <- md %>% mutate(grp = if_else(is_pediatric, "Pediatric", "Adult"))
  for (lv in unique(pae$grp)) {
    s <- pae[pae$grp == lv, ]
    if (nrow(s) < 3 || n_distinct(s$study_id) < 2) next
    f <- tryCatch(rma.mv(yi, vi, random = ~ 1 | study_id, data = s, method = "REML"),
                  error = function(e) NULL)
    if (is.null(f)) next
    fr <- tryCatch(robust(f, cluster = s$study_id), error = function(e) f)
    t2s <- sum(as.numeric(f$sigma2), na.rm = TRUE)
    pis <- pred_interval(f, fr, t2s, n_distinct(s$study_id))
    sub_tab[[paste("age", lv)]] <- tibble(
      subgroup_var = "age", subgroup = lv, k_comparisons = nrow(s),
      k_studies = n_distinct(s$study_id), fold_change = round(exp(coef(fr)), 3),
      ci_lower = round(exp(fr$ci.lb), 3), ci_upper = round(exp(fr$ci.ub), 3),
      pi_lower = round(exp(pis[1]), 3), pi_upper = round(exp(pis[2]), 3),
      p_value = signif(fr$pval, 3))
  }
  if (length(sub_tab) > 0) {
    sub_tab <- bind_rows(sub_tab)
    print(as.data.frame(sub_tab), row.names = FALSE)
    write.csv(sub_tab, file.path(tab_dir, "subgroups_cyp3a5_dominant.csv"), row.names = FALSE)
  }

  loo <- purrr::map_dfr(unique(md$study_id), function(sid) {
    s <- md %>% filter(study_id != sid)
    if (n_distinct(s$study_id) < 2) return(NULL)
    f <- tryCatch(rma.mv(yi, vi, random = ~ 1 | study_id, data = s, method = "REML"),
                  error = function(e) NULL)
    if (is.null(f)) return(NULL)
    fr <- tryCatch(robust(f, cluster = s$study_id), error = function(e) f)
    tibble(omitted = sid, fold_change = exp(coef(fr)),
           ci_lower = exp(fr$ci.lb), ci_upper = exp(fr$ci.ub), p_value = fr$pval)
  })
  if (nrow(loo) > 0) {
    write.csv(loo, file.path(tab_dir, "leave_one_out_cyp3a5_dominant.csv"), row.names = FALSE)
    cat("\nLeave-one-out: fold-change range",
        sprintf("%.3f to %.3f", min(loo$fold_change), max(loo$fold_change)),
        "| all significant:", all(loo$p_value < 0.05), "\n")
  }
}

# ---- 13. CLOSE --------------------------------------------------------------
cat("\n=============================================================\n")
cat("  DONE\n")
cat("=============================================================\n")
cat("tables ->", tab_dir, "\n")
cat("plots  ->", plot_dir, "\n")
cat("\nSession info:\n"); print(sessionInfo())
sink()
