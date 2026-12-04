source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/outcome_manifest.R")
analysis_group <- "response_methods"
out <- file.path("results", analysis_group)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
spec <- yaml::read_yaml(file.path("metadata", analysis_group, "response_method_spec_v1.yml"))
axes <- yaml::read_yaml(path("metadata/modeling/stage04_model_spec_v1.yml"))$axes
primary <- read_numeric05("data/processed/outcome/neotrip_primary_analysis_v2.tsv", c("patient_id", "arm"))
pairs <- read_numeric05("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv", c("patient_id", "arm"))
inputs <- read_numeric05("data/processed/pathways/neotrip_model_inputs_blinded_v1.tsv", c("patient_id", "arm"))
residuals <- read_numeric05("data/processed/residuals/neotrip_crossfitted_residuals_long_v1.tsv",
  c("patient_id", "arm", "axis"))
align <- function(x) {
  stopifnot(!anyDuplicated(x$patient_id), setequal(x$patient_id, primary$patient_id))
  x <- x[match(primary$patient_id, x$patient_id), ]
  stopifnot(identical(x$arm, primary$arm))
  x
}
pairs <- align(pairs)
inputs <- align(inputs)
stopifnot(nrow(primary) == 150, sum(primary$pcr) == 63, sum(primary$arm == "CT") == 79)
components <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
composition_names <- as.vector(outer(c("baseline", "delta"), components, paste, sep = "_"))
composition <- inputs[, composition_names] / 10
stopifnot(max(abs(as.matrix(composition[, paste0("delta_", components)]) -
  as.matrix(primary[, paste0("delta_", components, "_10")]))) < 1e-10)
association <- comparison <- checks <- equivalence <- list()
for (axis in axes) {
  r <- align(residuals[residuals$axis == axis, ])
  baseline <- pairs[[paste0("baseline_", axis)]]
  followup <- pairs[[paste0("d1c2_", axis)]]
  change <- pairs[[paste0("delta_", axis)]]
  stopifnot(max(abs(change - (followup - baseline)), abs(change - r$observed_delta),
    abs(baseline - r$baseline_score), abs(r$residual_z - as.numeric(scale(r$residual)))) < 1e-10)
  d <- data.frame(pcr = primary$pcr, arm = as.integer(primary$arm == "CT/A"),
    baseline = as.numeric(scale(baseline)), composition,
    residual = as.numeric(scale(r$residual)), followup = as.numeric(scale(followup)),
    change = as.numeric(scale(change)))
  base <- c("arm", "baseline", composition_names)
  terms <- c(M0 = "baseline", M1 = "residual", M2 = "followup", M3 = "change")
  fits <- list()
  for (model in names(terms)) {
    formula <- reformulate(unique(c(base, terms[[model]])), "pcr")
    warnings <- character()
    fit <- withCallingHandlers(glm(formula, d, family = binomial(), na.action = na.fail),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    fits[[model]] <- fit
    m <- model.matrix(fit)
    separation <- detectseparation::detect_separation(m, d$pcr, family = binomial(), intercept = TRUE)
    key <- paste(axis, model)
    checks[[key]] <- data.frame(axis, model, n = nobs(fit), events = sum(d$pcr), converged = fit$converged,
      rank = fit$rank, columns = ncol(m), separation = any(is.infinite(coef(separation))),
      warnings = paste(unique(warnings), collapse = " | "))
    co <- coef(summary(fit))
    association[[key]] <- data.frame(axis, model, term = rownames(co),
      focal = rownames(co) == terms[[model]], beta = co[, 1], se = co[, 2],
      odds_ratio = exp(co[, 1]), ci_lower = exp(co[, 1] - qnorm(.975) * co[, 2]),
      ci_upper = exp(co[, 1] + qnorm(.975) * co[, 2]), p = co[, 4], row.names = NULL)
    lr <- 2 * as.numeric(logLik(fit) - logLik(fits$M0))
    df <- fit$rank - fits$M0$rank
    comparison[[key]] <- data.frame(axis, model, log_likelihood = as.numeric(logLik(fit)),
      AIC = AIC(fit), BIC = BIC(fit), lr_statistic = if (df) lr else NA_real_,
      lr_df = df, lr_p = if (df) pchisq(lr, df, lower.tail = FALSE) else NA_real_)
  }
  m2 <- fits$M2
  m3 <- fits$M3
  differences <- c(probability = max(abs(fitted(m2) - fitted(m3))),
    log_likelihood = abs(as.numeric(logLik(m2) - logLik(m3))), AIC = abs(AIC(m2) - AIC(m3)),
    lr = abs(comparison[[paste(axis, "M2")]]$lr_statistic - comparison[[paste(axis, "M3")]]$lr_statistic),
    unscaled_slope = abs(coef(m2)[["followup"]] / sd(followup) - coef(m3)[["change"]] / sd(change)))
  equivalence[[axis]] <- data.frame(axis, as.list(differences), sd_followup = sd(followup),
    sd_change = sd(change), passed = all(differences < spec$observed_models$equivalence_tolerance))
}
association <- do.call(rbind, association)
association$bonferroni_p <- ave(association$p, association$model, association$term,
  FUN = function(p) p.adjust(p, "bonferroni", n = length(axes)))
comparison <- do.call(rbind, comparison)
comparison$lr_bonferroni_p <- ave(comparison$lr_p, comparison$model,
  FUN = function(p) p.adjust(p, "bonferroni", n = length(axes)))
checks <- do.call(rbind, checks)
equivalence <- do.call(rbind, equivalence)
frozen <- read_tsv(path("results/stage05_primary/primary_residual_associations_v2.tsv"))
frozen <- frozen[match(axes, frozen$axis), ]
m1 <- association[association$model == "M1" & association$focal, ]
frozen_comparison <- data.frame(axis = axes, frozen_OR = frozen$odds_ratio,
  frozen_p = frozen$p_value, frozen_adjusted_p = frozen$p_bonferroni,
  comparison_OR = m1$odds_ratio, comparison_p = m1$p, comparison_adjusted_p = m1$bonferroni_p,
  frozen_adjustment = "Arm, pathway baseline and three composition changes",
  comparison_adjustment = "Arm, pathway baseline, three baseline composition fractions and their changes")
prediction <- read_tsv(path("tables/final/Table5_prediction_results.tsv"))
prediction <- subset(prediction, model %in% c("P1", "P2", "P3", "P4") |
  comparison %in% c("P2 - P1", "P3 - P1", "P4 - P2", "P4 - P3"))
outputs <- list(model_associations = association, model_fit_comparison = comparison,
  ancova_change_equivalence = equivalence, model_checks = checks,
  frozen_primary_comparison = frozen_comparison, existing_prediction_comparison = prediction)
for (name in names(outputs)) write_tsv(outputs[[name]], file.path(out, paste0(name, ".tsv")))
stopifnot(all(equivalence$passed), all(checks$converged), !any(checks$separation),
  all(checks$rank == checks$columns))
cat("Observed comparison complete\n")

