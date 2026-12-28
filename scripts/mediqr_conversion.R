# =============================================================================
# mediqr_conversion.R - sourced by genetic_models_v2_revision.R when
# mediqr_mode = "convert". Converts median rows to an approximate mean and SD.
#
#   IQR rows   SD   = IQR / (2 * qnorm((0.75 n - 0.125) / (n + 0.25)))   Wan 2014, eq. 15
#              mean = w (Q1 + Q3) / 2 + (1 - w) m,  w = 0.7 + 0.39 / n    Luo 2018, eq. 11
#   range rows SD   = (b - a) / (2 * qnorm((n - 0.375) / (n + 0.25)))   Wan 2014, eq. 9
#              mean = w (a + b) / 2 + (1 - w) m,  w = 4 / (4 + n^0.75)    Luo 2018, eq. 7
#
# Where the source printed only an IQR width ("median +/- IQR", width in the SD
# column) Q1 and Q3 are not known, so the mean is taken as the median and only the
# SD is converted. Where neither quartiles, an IQR width nor a range can be read,
# the row is dropped and listed.
# =============================================================================
convert_medians <- function(dat) {
  num <- "([0-9]*\\.?[0-9]+)"
  conv <- dat %>% filter(is_median)
  keep <- dat %>% filter(!is_median)
  out <- vector("list", nrow(conv))
  for (i in seq_len(nrow(conv))) {
    r <- conv[i, ]
    n <- r$n_geno
    m <- r$mean_val
    txt <- paste(r$dt_l, r$notes_l)
    q   <- str_match(txt, paste0("(?:iqr|q1-q3|interquartile)[^0-9]{0,15}", num, "\\s*(?:-|to|,)\\s*", num))
    rg  <- str_match(txt, paste0("range[^0-9]{0,6}", num, "\\s*(?:-|to)\\s*", num))
    res <- NULL
    if (is.na(n) || n < 2) {
      res <- NULL
    } else if (r$median_kind == "IQR" && !is.na(q[1, 2])) {
      q1 <- as.numeric(q[1, 2]); q3 <- as.numeric(q[1, 3])
      w  <- 0.7 + 0.39 / n
      res <- list(mean = w * (q1 + q3) / 2 + (1 - w) * m,
                  sd = (q3 - q1) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25))),
                  how = "Luo mean + Wan SD from Q1, Q3")
    } else if (r$median_kind == "IQR" && !is.na(r$sd_val) && r$sd_val > 0) {
      res <- list(mean = m,
                  sd = r$sd_val / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25))),
                  how = "Wan SD from IQR width; mean = median (quartiles not printed)")
    } else if (!is.na(rg[1, 2])) {
      a <- as.numeric(rg[1, 2]); b <- as.numeric(rg[1, 3])
      w <- 4 / (4 + n^0.75)
      res <- list(mean = w * (a + b) / 2 + (1 - w) * m,
                  sd = (b - a) / (2 * qnorm((n - 0.375) / (n + 0.25))),
                  how = "Luo mean + Wan SD from range")
    }
    if (is.null(res) || !is.finite(res$sd) || res$sd <= 0) {
      r$median_handling <- "dropped: not convertible"
      r$mean_val <- NA_real_
    } else {
      r$mean_val <- res$mean; r$sd_val <- res$sd
      r$median_handling <- paste("converted:", res$how)
    }
    out[[i]] <- r
  }
  conv <- bind_rows(out)
  cat("Median rows converted:", sum(str_detect(conv$median_handling, "^converted")),
      "| dropped as not convertible:", sum(str_detect(conv$median_handling, "^dropped")), "\n")
  write.csv(conv %>% select(study_id, snp_clean, genotype_groups, tacrolimus_timepoint, n_geno,
                            eff_metric, mean_val, sd_val, median_kind, median_handling, notes),
            file.path(tab_dir, "median_conversions.csv"), row.names = FALSE)
  bind_rows(keep, conv %>% filter(!is.na(mean_val)))
}
