source("R/statistical_helpers.R")
set.seed(spec3$null_seed)
frozen <- yaml::read_yaml(path("metadata/outcome/stage05_primary_spec_v2.yml"))
signs <- ifelse(unlist(frozen$directions[axes]) == "positive", 1, -1)
n <- spec3$null_successes
zstat <- function(m, yy) {
  f <- fit3(m, yy)
  if (f$valid) unname(tail(f$beta / f$se, 1)) else NA_real_
}
simulate_null <- function(probability, reduced, full) {
  stats <- matrix(NA_real_, n, length(full))
  success <- attempted <- 0L
  while (success < n && attempted < n + 2000L) {
    yy <- rbinom(length(probability), 1, probability)
    attempted <- attempted + 1L
    values <- vapply(seq_along(full), function(j) {
      if (!fit3(reduced[[j]], yy)$valid) return(NA_real_)
      zstat(full[[j]], yy)
    }, numeric(1))
    if (all(is.finite(values))) {
      success <- success + 1L
      stats[success, ] <- values
    }
  }
  list(values = stats[seq_len(success), , drop = FALSE], success = success, attempted = attempted)
}
inference <- function(label, axis, obs, sign, sample, maxima = NULL) {
  values <- sample$values[, 1]
  p <- (1 + sum(if (is.null(maxima)) abs(values) >= abs(obs) else maxima[, 1] >= abs(obs))) / (sample$success + 1)
  pd <- (1 + sum(if (is.null(maxima)) sign * values >= sign * obs else maxima[, 2] >= sign * obs)) / (sample$success + 1)
  data.frame(adjustment = label, axis, observed_z = obs, prespecified_sign = sign, successful = sample$success,
    attempted = sample$attempted, failed = sample$attempted - sample$success, p_two_sided = p,
    MCSE_two_sided = sqrt(p * (1 - p) / (sample$success + 1)), p_directional = pd,
    MCSE_directional = sqrt(pd * (1 - pd) / (sample$success + 1)))
}
individual <- joint <- list()
for (expanded in c(FALSE, TRUE)) {
  label <- if (expanded) "Response method comparison expanded" else "Stage 5 v2"
  reduced <- lapply(axes, design, expanded = expanded)
  full <- lapply(seq_along(axes), function(a) cbind(reduced[[a]], residual = residual[, a]))
  obs <- vapply(full, zstat, numeric(1), yy = y)
  for (a in seq_along(axes)) {
    null <- fit3(reduced[[a]], y)
    stopifnot(null$valid)
    d <- simulate_null(null$probability, reduced[a], full[a])
    individual[[paste(label, a)]] <- inference(label, axes[a], obs[a], signs[a], d)
  }
  common <- cbind(adjustment, base)
  if (expanded) common <- cbind(common, baseline_comp)
  null <- fit3(common, y)
  stopifnot(null$valid)
  d <- simulate_null(null$probability, reduced, full)
  maxima <- cbind(apply(abs(d$values), 1, max), apply(sweep(d$values, 2, signs, "*"), 1, max))
  for (a in seq_along(axes)) joint[[paste(label, a)]] <- inference(label, axes[a], obs[a], signs[a],
    list(values = d$values[, a, drop = FALSE], success = d$success, attempted = d$attempted), maxima)
  cat(label, "null tests complete\n")
}
d <- do.call(rbind, individual)
for (field in c("p_two_sided", "p_directional"))
  d[[paste0(field, "_bonferroni")]] <- ave(d[[field]], d$adjustment, FUN = function(p) p.adjust(p, "bonferroni"))
save3(d, "parametric_bootstrap_null_results")
save3(do.call(rbind, joint), "joint_familywise_null_results")
p <- read_tsv(path("results/stage06_robustness/permutation_summary.tsv"))
save3(merge(d, p[, c("axis", "permutations", "permutation_p", "permutation_gate")], by = "axis"),
  "permutation_bootstrap_comparison")

