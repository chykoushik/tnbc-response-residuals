source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
analysis_group <- "response_methods"
out <- file.path("results", analysis_group)
tables <- file.path("tables", analysis_group)
figures <- file.path("figures", analysis_group)
for (folder in c(tables, figures)) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
read_result <- function(name) read.delim(file.path(out, paste0(name, ".tsv")), check.names = FALSE)
scenarios <- read_result("simulation_scenarios")
calibration <- read_result("simulation_calibration")
calibration$source <- "NeoTRIP empirical calibration"
calibration$source[calibration$parameter == "expression_gene_count"] <- "Frozen Hallmark and TPM data with assumed background size"
calibration$source[calibration$parameter == "coefficients"] <- "NeoTRIP conditional change with assumed shrinkage"
axes <- unique(calibration$key[calibration$parameter == "frozen_residual_sd"])
loading <- rbind(malignant = c(0, 1, 0, .7, .5, .3), immune = c(1, .2, .1, .2, .2, .3),
  stromal = c(.1, 0, 1, 0, .8, .4), normal = c(0, .1, 0, .1, 0, .1))
colnames(loading) <- axes
assumed <- as.data.frame(as.table(loading), stringsAsFactors = FALSE)
extra <- data.frame(parameter = "compartment_axis_loading", key = assumed[[1]], subkey = assumed[[2]],
  mean = NA_real_, sd = NA_real_, value = assumed[[3]], source = "Assumed simulation parameter")
extra <- rbind(extra, data.frame(parameter = "TPM_mean_floor", key = "all", subkey = "",
  mean = NA_real_, sd = NA_real_, value = .01, source = "Assumed simulation parameter"))
calibration <- calibration[!calibration$parameter %in% extra$parameter, ]
write_tsv(rbind(calibration, extra), file.path(out, "simulation_calibration.tsv"))
specfile <- file.path("metadata", analysis_group, "response_method_spec_v1.yml")
spec <- yaml::read_yaml(specfile)
signature <- digest::digest(file = specfile, algo = "sha256")
files <- list.files(file.path("data", "processed", analysis_group, "checkpoints"), pattern = "[.]rds$", full.names = TRUE)
stopifnot(length(files) > 0)
rows <- failures <- attempts <- list()
for (file in files) {
  batch <- readRDS(file)
  stopifnot(identical(batch$signature, signature))
  scenario <- scenarios$id[batch$index]
  for (z in batch$results) {
    attempts[[length(attempts) + 1L]] <- data.frame(scenario, rep = z$rep)
    if (!is.null(z$rows)) {
      d <- z$rows
      d$scenario <- scenario
      d$rep <- z$rep
      rows[[length(rows) + 1L]] <- d
      bad <- d[!d$valid | !d$target_valid, ]
      if (nrow(bad)) failures[[length(failures) + 1L]] <- data.frame(scenario, rep = z$rep, seed = z$seed,
        axis = bad$axis, method = bad$method, type = "fit", message = ifelse(!bad$target_valid,
          "Projection target failure", ifelse(!bad$converged, "Nonconvergence", "Invalid fit")))
    }
    messages <- c(z$error, z$warnings)
    if (length(messages)) failures[[length(failures) + 1L]] <- data.frame(scenario, rep = z$rep,
      seed = z$seed, axis = "", method = "", type = if (length(z$error)) "error" else "warning",
      message = messages)
  }
}
attempts <- do.call(rbind, attempts)
stopifnot(!anyDuplicated(attempts))
counts <- table(factor(attempts$scenario, levels = scenarios$id))
stopifnot(all(counts <= scenarios$repetitions))
d <- do.call(rbind, rows)
stopifnot(nrow(d) > 0)
d$error <- d$beta - d$target
d$squared_error <- d$error^2
d$reject <- d$p < .05
d$bonferroni_reject <- d$p < .05 / 6
failure <- if (length(failures)) do.call(rbind, failures) else data.frame(
  scenario = character(), rep = integer(), seed = integer(), axis = character(),
  method = character(), type = character(), message = character())
write_tsv(failure, file.path(out, "simulation_failures.tsv"))
one_summary <- function(z, axis) {
  data.frame(scenario = z$scenario[1], axis, method = z$method[1],
    status = if (z$active[1]) "nonnull" else "null", n = nrow(z), valid = sum(z$valid),
    fit_failure_rate = 1 - mean(z$valid), convergence_rate = mean(z$converged),
    mean_target = mean(z$target, na.rm = TRUE), mean_beta = mean(z$beta, na.rm = TRUE),
    bias = mean(z$error, na.rm = TRUE), rmse = sqrt(mean(z$squared_error, na.rm = TRUE)),
    empirical_se = sd(z$beta, na.rm = TRUE), mean_model_se = mean(z$se, na.rm = TRUE),
    coverage = mean(z$covered, na.rm = TRUE), nominal_rejection = mean(z$reject, na.rm = TRUE),
    bonferroni_rejection = mean(z$bonferroni_reject, na.rm = TRUE),
    latent_correlation = mean(z$correlation), partial_correlation = mean(z$partial_correlation),
    recovery_rmse = mean(z$recovery_rmse), pcr_prevalence = mean(z$prevalence))
}
groups <- split(d, list(d$scenario, d$axis, d$method), drop = TRUE)
performance <- do.call(rbind, lapply(groups, function(z) one_summary(z, z$axis[1])))
family_groups <- split(d, list(d$scenario, d$method), drop = TRUE)
family <- do.call(rbind, lapply(family_groups, function(z) {
  null <- z[!z$active, ]
  by_rep <- split(null, null$rep)
  valid <- vapply(by_rep, function(x) all(x$valid), logical(1))
  any_reject <- vapply(by_rep[valid], function(x) any(x$bonferroni_reject), logical(1))
  data.frame(scenario = z$scenario[1], method = z$method[1], null_axes = length(unique(null$axis)),
    complete_families = sum(valid), familywise_error = mean(any_reject),
    familywise_mcse = sd(any_reject) / sqrt(length(any_reject)))
}))
write_tsv(performance, file.path(out, "simulation_performance.tsv"))
write_tsv(family, file.path(out, "simulation_familywise_error.tsv"))
estimate <- function(values, metric) {
  x <- values[is.finite(values)]
  n <- length(x)
  if (metric == "rmse") {
    value <- sqrt(mean(x))
    se <- if (is.finite(value) && value > 0) sd(x) / (2 * value * sqrt(n)) else NA_real_
  } else if (metric == "empirical_se") {
    value <- sd(x)
    se <- if (is.finite(value) && value > 0)
      sd((x - mean(x))^2) / (2 * value * sqrt(n)) else NA_real_
  } else {
    value <- mean(x)
    se <- sd(x) / sqrt(n)
  }
  data.frame(metric, n, estimate = value, mcse = se,
    lower = value - qnorm(.975) * se, upper = value + qnorm(.975) * se)
}
metrics <- c(bias = "error", rmse = "squared_error", empirical_se = "beta",
  coverage = "covered", nominal_rejection = "reject", bonferroni_rejection = "bonferroni_reject",
  latent_correlation = "correlation", partial_correlation = "partial_correlation",
  recovery_rmse = "recovery_rmse", fit_success = "valid")
uncertainty <- do.call(rbind, lapply(groups, function(z) {
  do.call(rbind, lapply(names(metrics), function(metric)
    cbind(data.frame(scenario = z$scenario[1], axis = z$axis[1], method = z$method[1]),
      estimate(z[[metrics[[metric]]]], metric))))
}))
fwer_uncertainty <- data.frame(scenario = family$scenario, axis = "family", method = family$method,
  metric = "bonferroni_fwer", n = family$complete_families, estimate = family$familywise_error,
  mcse = family$familywise_mcse, lower = family$familywise_error - qnorm(.975) * family$familywise_mcse,
  upper = family$familywise_error + qnorm(.975) * family$familywise_mcse)
write_tsv(rbind(uncertainty, fwer_uncertainty), file.path(out, "simulation_monte_carlo_uncertainty.tsv"))
key <- c("scenario", "rep", "axis", "active")
residual <- d[d$method == "residual", ]
paired <- list()
for (method in c("followup", "change")) {
  conventional <- d[d$method == method, ]
  z <- merge(residual, conventional, by = key, suffixes = c("_residual", "_conventional"))
  for (metric in c("correlation", "partial_correlation", "recovery_rmse", "covered", "reject", "bonferroni_reject")) {
    difference <- z[[paste0(metric, "_residual")]] - z[[paste0(metric, "_conventional")]]
    g <- aggregate(difference, z[, c("scenario", "rep", "active")],
      function(x) if (all(is.finite(x))) mean(x) else NA_real_)
    split_group <- split(g, list(g$scenario, g$active), drop = TRUE)
    paired[[paste(method, metric)]] <- do.call(rbind, lapply(split_group, function(x)
      cbind(data.frame(scenario = x$scenario[1], nonnull = x$active[1], comparator = method),
        estimate(x$x, metric))))
  }
}
paired <- do.call(rbind, paired)
write_tsv(paired, file.path(out, "simulation_paired_comparisons.tsv"))
observed <- read_result("model_associations")
fits <- read_result("model_fit_comparison")
observed <- merge(observed[observed$focal, ], fits, by = c("axis", "model"))
write_tsv(observed, file.path(tables, "Table1_observed_model_comparison.tsv"))
compact <- aggregate(cbind(latent_correlation, partial_correlation, recovery_rmse, coverage,
  nominal_rejection, bonferroni_rejection, fit_failure_rate, pcr_prevalence) ~
  scenario + method + status, performance, mean)
write_tsv(merge(compact, family, by = c("scenario", "method")), file.path(tables, "Table2_simulation_comparison.tsv"))
write_tsv(paired, file.path(tables, "Table3_paired_simulation_differences.tsv"))
write_tsv(performance[, c("scenario", "axis", "method", "status", "n", "mean_target", "mean_beta",
  "bias", "rmse", "empirical_se", "mean_model_se", "coverage")], file.path(tables, "Table4_simulation_estimation.tsv"))

export <- function(name, draw, width = 12, height = 8) {
  pdf(file.path(figures, paste0(name, ".pdf")), width = width, height = height, useDingbats = FALSE)
  tryCatch(draw(), finally = dev.off())
}
methods <- c("residual", "followup", "change", "oracle")
colors <- c("#12627C", "#BB641A", "#805694", "#46535B")
axis_order <- unique(observed$axis)
axis_labels <- gsub("_", " ", axis_order)
export("Figure1_observed_associations", function() {
  par(mar = c(5, 11, 3, 2))
  z <- subset(observed, model != "M0")
  y <- match(z$axis, axis_order) + c(M1 = -.22, M2 = 0, M3 = .22)[z$model]
  plot(z$odds_ratio, y, xlim = range(z$ci_lower, z$ci_upper), ylim = c(.4, 6.7),
    yaxt = "n", log = "x", type = "n", xlab = "Odds ratio per pathway SD", ylab = "",
    main = "NeoTRIP response representations")
  axis(2, 1:6, axis_labels, las = 1)
  abline(v = 1, col = "grey65", lty = 2)
  segments(z$ci_lower, y, z$ci_upper, y, col = colors[match(z$model, c("M1", "M2", "M3"))])
  points(z$odds_ratio, y, pch = 19, col = colors[match(z$model, c("M1", "M2", "M3"))])
  legend("bottomright", c("Residual", "Follow up", "Change"), pch = 19, col = colors[1:3], bty = "n")
})
panel <- function(z, field, title, limits, reference = NULL) {
  x <- seq_len(nrow(scenarios))
  plot(x, rep(NA_real_, length(x)), type = "n", xaxt = "n", ylim = limits,
    xlab = "", ylab = "", main = title)
  axis(1, x, gsub("_", " ", scenarios$id), las = 2, cex.axis = .75)
  if (length(reference)) abline(h = reference, lty = 2, col = "grey65")
  for (i in seq_along(methods)) {
    v <- z[z$method == methods[i], ]
    y <- v[[field]][match(scenarios$id, v$scenario)]
    points(x + (i - 2.5) * .13, y, pch = i + 14, col = colors[i], cex = 1.15)
  }
}
all_axes <- aggregate(cbind(correlation, partial_correlation, error, covered) ~ scenario + method, d, mean)
export("Figure2_latent_recovery_and_estimation", function() {
  par(mfrow = c(2, 2), mar = c(8, 4, 3, 1))
  panel(all_axes, "correlation", "Latent response correlation", c(-.1, 1.03))
  legend("topleft", methods, pch = 15:18, col = colors, bty = "n", cex = .85)
  panel(all_axes, "partial_correlation", "Adjusted latent response correlation", c(-.1, 1.03))
  panel(all_axes, "error", "Bias relative to each model target",
    range(c(0, all_axes$error)) + c(-.015, .015), 0)
  panel(all_axes, "covered", "Coverage of defined targets", c(.75, 1.01), .95)
})
export("Figure3_false_positives_and_power", function() {
  par(mfrow = c(1, 3), mar = c(8, 4, 3, 1))
  null <- subset(compact, status == "null")
  panel(null, "nominal_rejection", "Null axis rejection", c(0, max(.10, 1.05 * null$nominal_rejection)), .05)
  legend("topleft", methods, pch = 15:18, col = colors, bty = "n", cex = .85)
  panel(family, "familywise_error", "Bonferroni familywise error", c(0, max(.10, 1.05 * family$familywise_error)), .05)
  panel(subset(compact, status == "nonnull"), "nominal_rejection", "Power on nonnull axes", c(0, 1))
}, width = 15, height = 6)
eq <- read_result("ancova_change_equivalence")
checks <- read_result("model_checks")
stopifnot(all(eq$passed), all(checks$converged), !any(checks$separation), all(checks$rank == checks$columns))
power <- paired[paired$comparator == "followup" & paired$metric == "reject" & paired$nonnull, ]
recovery <- paired[paired$metric == "correlation" & !paired$nonnull, ]
partial <- paired[paired$comparator == "followup" & paired$metric == "partial_correlation", ]
