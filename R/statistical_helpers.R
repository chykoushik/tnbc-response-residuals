source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/checksums.R")
source("R/fold_generation.R")
source("R/expected_response.R")
source("R/outcome_manifest.R")
source("R/response_simulation.R")
robustness_group <- "statistical_robustness"
out3 <- file.path("results", robustness_group)
dir.create(out3, recursive = TRUE, showWarnings = FALSE)
spec3 <- yaml::read_yaml(file.path("metadata", robustness_group, "statistical_robustness_spec_v1.yml"))
ridge <- read_spec04()
axes <- ridge$axes
comp <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
inputs <- read_numeric04(stage04_input, c("patient_id", "arm"))
observed <- read_numeric05("data/processed/outcome/neotrip_primary_analysis_v2.tsv", c("patient_id", "arm"))
inputs <- inputs[match(observed$patient_id, inputs$patient_id), ]
stopifnot(identical(inputs$patient_id, observed$patient_id), identical(inputs$arm, observed$arm))
y <- observed$pcr
zscore <- function(x) as.numeric(scale(x))
base <- as.matrix(observed[, paste0("baseline_z_", axes)])
residual <- as.matrix(observed[, paste0("residual_z_", axes)])
colnames(base) <- colnames(residual) <- axes
adjustment <- cbind(intercept = 1, arm = as.integer(observed$arm == "CT/A"),
  as.matrix(observed[, paste0("delta_", comp, "_10")]))
baseline_comp <- as.matrix(inputs[, paste0("baseline_", comp)]) / 10
design <- function(a, expanded = FALSE) {
  m <- cbind(adjustment, baseline = base[, a])
  if (expanded) m <- cbind(m, baseline_comp)
  m
}
save3 <- function(x, name) write_tsv(x, file.path(out3, paste0(name, ".tsv")))
fit3 <- function(m, y, offset = NULL) {
  fit <- suppressWarnings(glm.fit(m, y, family = binomial(), offset = offset))
  valid <- fit$converged && fit$rank == ncol(m) && !fit$boundary &&
    all(fit$fitted.values > 1e-8 & fit$fitted.values < 1 - 1e-8)
  se <- rep(NA_real_, ncol(m))
  if (valid) se[fit$qr$pivot] <- sqrt(diag(chol2inv(qr.R(fit$qr))))
  list(beta = fit$coefficients, se = se, p = 2 * pnorm(-abs(fit$coefficients / se)),
    probability = fit$fitted.values, valid = valid, rank = fit$rank, deviance = fit$deviance)
}
effect3 <- function(fit, j) {
  b <- unname(fit$beta[j])
  s <- fit$se[j]
  data.frame(beta = b, se = s, OR = exp(b), lower = exp(b - qnorm(.975) * s),
    upper = exp(b + qnorm(.975) * s), p = unname(fit$p[j]), valid = fit$valid)
}

