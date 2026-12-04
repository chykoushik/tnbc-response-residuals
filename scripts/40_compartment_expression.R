source("R/compartment_helpers.R")
library(InstaPrism)
raw <- bulk2()
fit <- readRDS(path("data/processed/composition/neotrip_instaprism_result.rds"))
x <- read_numeric04(stage04_input, c("patient_id", "arm"))
pairs <- read_tsv(path("metadata/neotrip_pair_manifest_v1.tsv"))
pairs <- pairs[match(x$patient_id, pairs$patient_id), ]
primary <- read_numeric05("data/processed/outcome/neotrip_primary_analysis_v2.tsv", c("patient_id", "arm"))
primary <- primary[match(x$patient_id, primary$patient_id), ]
b <- pairs$baseline_sample_id
f <- pairs$d1c2_sample_id
z <- recover2(fit)
small <- fit
small@initial.scaler <- fit@initial.scaler[, 1:3, drop = FALSE]
small@Post.ini.cs@theta <- fit@Post.ini.cs@theta[, 1:3, drop = FALSE]
invisible(capture.output(package_z <- InstaPrism::reconstruct_Z_ct_initial(small, "Cancer Epithelial")))
error <- max(abs(z$Cancer_Epithelial[, 1:3] - package_z))
stopifnot(error < 1e-7)
shared <- rownames(z[[1]])
coverage <- vapply(genes2, function(g) mean(g %in% shared), numeric(1))
stopifnot(all(coverage >= spec2$coverage_minimum))
save2(data.frame(status = "Available as model based allocation", package = as.character(packageVersion("InstaPrism")),
  genes = length(shared), samples = ncol(z[[1]]), states = nrow(fit@Post.ini.cs@theta),
  max_package_agreement_error = error, negative_entries = sum(vapply(z, function(m) sum(m < 0), integer(1))),
  detail = "Signed ComBat values retained for ranks. Allocation uses sample and gene scaler and state posteriors."), "compartment_expression_feasibility")
compnames <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
comp <- x[, c(paste0("baseline_", compnames), paste0("delta_", compnames))] / 10
scores <- lapply(z[c("Cancer_Epithelial", "immune")], scores2)
summary <- associations <- changes <- list()
for (type in names(scores)) {
  s <- scores[[type]]
  calibrated <- x
  for (axis in spec2$axes) {
    calibrated[[paste0("baseline_", axis)]] <- s[b, axis]
    calibrated[[paste0("delta_", axis)]] <- s[f, axis] - s[b, axis]
  }
  cat(type, "change SD", apply(calibrated[, ridge$outcomes], 2, sd), "\n")
  rr <- crossfit_response(calibrated, ridge)
  for (axis in spec2$axes) {
    delta <- s[f, axis] - s[b, axis]
    key <- paste(type, axis)
    summary[[key]] <- data.frame(compartment = type, axis, n = sum(is.finite(delta)), missing = sum(!is.finite(delta)),
      genes = sum(genes2[[axis]] %in% shared), coverage = coverage[[axis]],
      baseline_mean = mean(s[b, axis]), baseline_sd = sd(s[b, axis]),
      followup_mean = mean(s[f, axis]), followup_sd = sd(s[f, axis]),
      change_mean = mean(delta), change_sd = sd(delta), change_median = median(delta))
    associations[[key]] <- data.frame(compartment = type, axis,
      comparison2(x, s[b, axis], s[f, axis], rr[, match(axis, ridge$axes)], comp, primary$pcr))
    changes[[key]] <- data.frame(patient_id = x$patient_id, compartment = type, axis, change = delta)
  }
}
save2(do.call(rbind, summary), "compartment_pathway_summary")
a <- do.call(rbind, associations)
a$adjusted_p <- ave(a$p, a$method, FUN = function(p) p.adjust(p, "bonferroni"))
save2(a, "compartment_outcome_associations")
save2(do.call(rbind, changes), "compartment_paired_changes")
mix <- Reduce("+", z)
bulk_scores <- scores2(raw)
matched_scores <- scores2(raw[shared, ])
reconstructed <- scores2(mix)
frozen <- read_numeric04("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv", c("patient_id", "arm"))
frozen <- frozen[match(x$patient_id, frozen$patient_id), ]
performance <- lapply(spec2$axes, function(axis) {
  observed <- c(frozen[[paste0("baseline_", axis)]], frozen[[paste0("d1c2_", axis)]])
  recovered <- reconstructed[c(b, f), axis]
  d <- reconstructed[f, axis] - reconstructed[b, axis]
  data.frame(axis, samples = length(observed), correlation = cor(observed, recovered),
    sample_score_RMSE = sqrt(mean((observed - recovered)^2)),
    matched_universe_RMSE = sqrt(mean((matched_scores[rownames(reconstructed), axis] - reconstructed[, axis])^2)),
    change_correlation = cor(d, frozen[[paste0("delta_", axis)]]),
    change_RMSE = sqrt(mean((d - frozen[[paste0("delta_", axis)]])^2)),
    expression_RMSE = sqrt(mean((mix - raw[shared, colnames(mix)])^2)))
})
save2(do.call(rbind, performance), "bulk_reconstruction_performance")
fraction <- fractions2(fit)
colnames(fraction) <- colnames(mix)
stopifnot(all(fraction > 0))
counterfactual <- function(profile_samples, fraction_samples) {
  Reduce("+", lapply(names(z), function(type)
    sweep(z[[type]][, profile_samples], 2, fraction[type, fraction_samples] / fraction[type, profile_samples], "*")))
}
s00 <- reconstructed[b, ]
s11 <- reconstructed[f, ]
s01 <- scores2(counterfactual(b, f))
s10 <- scores2(counterfactual(f, b))
decomp <- lapply(spec2$axes, function(axis) {
  composition_first <- s01[, axis] - s00[, axis]
  composition_last <- s11[, axis] - s10[, axis]
  within_first <- s10[, axis] - s00[, axis]
  within_last <- s11[, axis] - s01[, axis]
  data.frame(patient_id = x$patient_id, axis, total = s11[, axis] - s00[, axis],
    composition_first, composition_last, within_first, within_last,
    interaction = composition_last - composition_first,
    composition_shapley = (composition_first + composition_last) / 2,
    within_shapley = (within_first + within_last) / 2)
})
decomp <- do.call(rbind, decomp)
stopifnot(max(abs(decomp$total - decomp$composition_shapley - decomp$within_shapley)) < 1e-10)
save2(decomp, "composition_expression_decomposition")
cat("Compartment analysis complete\n")

