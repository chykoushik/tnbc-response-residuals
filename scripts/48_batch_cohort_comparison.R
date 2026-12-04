source("R/statistical_helpers.R")
clinical <- read_tsv(path("data/raw/author_repo/NeoTRIP_baseline_D1C2_pheno_and_clinical.txt"))
pairs <- read_tsv(path("metadata/neotrip_pair_manifest_v1.tsv"))
manifest <- read_tsv(path("metadata/neotrip_sample_manifest_v1.tsv"))
stopifnot(nrow(clinical) == 401, all(clinical$Sample_ID %in% manifest$author_sample_id))
clinical$inclusion <- ifelse(clinical$Patient_ID %in% observed$patient_id, "Included", "Excluded")
clinical$batch <- ifelse(missing_value(clinical$Batch_correlation), "Missing", clinical$Batch_correlation)
distribution <- as.data.frame(xtabs(~ inclusion + Timepoint + Arm + batch, clinical))
save3(distribution, "batch_timepoint_distribution")
b <- clinical[clinical$Timepoint == "Baseline", ]
f <- clinical[clinical$Timepoint == "D1C2", ]
ids <- unique(clinical$Patient_ID)
patient <- data.frame(id = ids, included = ids %in% observed$patient_id,
  has_baseline = ids %in% b$Patient_ID, has_D1C2 = ids %in% f$Patient_ID)
for (field in c("Arm", "pCR")) {
  by_id <- split(clinical[[field]], clinical$Patient_ID)
  patient[[field]] <- vapply(by_id[ids], function(values) {
    values <- unique(values[!missing_value(values)])
    if (length(values) == 1L) values else NA_character_
  }, character(1))
}
patient$baseline_subtype <- b$TNBCtype[match(ids, b$Patient_ID)]
patient$D1C2_subtype <- f$TNBCtype[match(ids, f$Patient_ID)]
patient$D1C2_Early_pCR <- f$Early.pCR[match(ids, f$Patient_ID)]
for (field in names(patient)) patient[[field]][missing_value(as.character(patient[[field]]))] <- NA
rows <- missing <- list()
for (field in setdiff(names(patient), c("id", "included"))) {
  available <- !is.na(patient[[field]])
  n1 <- sum(available & patient$included)
  n0 <- sum(available & !patient$included)
  missing[[field]] <- data.frame(variable = field, included_observed = n1, excluded_observed = n0,
    included_missing = sum(patient$included) - n1, excluded_missing = sum(!patient$included) - n0)
  for (value in sort(unique(patient[[field]][available]))) {
    n <- sum(patient[[field]] == value & patient$included, na.rm = TRUE)
    m <- sum(patient[[field]] == value & !patient$included, na.rm = TRUE)
    p1 <- n / n1
    p0 <- m / n0
    sd <- sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
    rows[[length(rows) + 1L]] <- data.frame(variable = field, level = value,
      included_n = n, included_denominator = n1, included_fraction = p1,
      excluded_n = m, excluded_denominator = n0, excluded_fraction = p0,
      standardized_difference = if (sd > 0) (p1 - p0) / sd else NA_real_)
  }
}
save3(do.call(rbind, rows), "included_excluded_cohort_comparison")
save3(do.call(rbind, missing), "cohort_missingness")
p <- pairs[match(inputs$patient_id, pairs$patient_id), ]
bl <- clinical$batch[match(p$baseline_sample_id, clinical$Sample_ID)]
fu <- clinical$batch[match(p$d1c2_sample_id, clinical$Sample_ID)]
batch_design <- model.matrix(~ factor(bl) + factor(fu))[, -1, drop = FALSE]
keep <- qr(batch_design)
batch_design <- batch_design[, keep$pivot[seq_len(keep$rank)], drop = FALSE]
tab <- table(clinical$Timepoint, clinical$batch)
save3(data.frame(test = "Pearson chi square", statistic = unname(chisq.test(tab)$statistic),
  p = chisq.test(tab)$p.value, complete_confounding = any(rowSums(tab > 0) <= 1),
  missing_batch = sum(clinical$batch == "Missing"),
  paired_same_batch = sum(bl == fu), paired_different_batch = sum(bl != fu)), "batch_timepoint_assessment")
r <- do.call(rbind, lapply(seq_along(axes), function(a) {
  fit <- fit3(cbind(design(axes[a]), batch_design, residual = residual[, a]), y)
  reference <- fit3(cbind(design(axes[a]), residual = residual[, a]), y)
  data.frame(axis = axes[a], batch_parameters = ncol(batch_design), adjusted_rank = fit$rank,
    unadjusted_OR = exp(tail(reference$beta, 1)), effect3(fit, length(fit$beta)))
}))
r$adjusted_p <- p.adjust(r$p, "bonferroni")
save3(r, "batch_adjustment_sensitivity")

