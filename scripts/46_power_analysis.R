source("R/statistical_helpers.R")
set.seed(spec3$power_seed)
frozen <- yaml::read_yaml(path("metadata/outcome/stage05_primary_spec_v2.yml"))
n <- spec3$power_repetitions
analytic <- simulation <- detectable <- list()
power <- function(logOR, se, alpha) {
  cutoff <- qnorm(1 - alpha / 2)
  pnorm(-cutoff - logOR / se) + pnorm(logOR / se - cutoff)
}
for (a in seq_along(axes)) {
  axis <- axes[a]
  m <- design(axis)
  full <- cbind(m, residual = residual[, a])
  fit <- fit3(full, y)
  null <- fit3(m, y)
  se <- tail(fit$se, 1)
  direction <- if (frozen$directions[[axis]] == "positive") 1 else -1
  draws <- matrix(runif(n * length(y)), nrow = length(y))
  for (OR in spec3$power_OR) {
    eta <- qlogis(null$probability) + direction * log(OR) * residual[, a]
    offset <- uniroot(function(x) mean(plogis(eta + x)) - spec3$power_expected_prevalence, c(-15, 15))$root
    prob <- plogis(eta + offset)
    p <- apply(draws, 2, function(u) {
      f <- fit3(full, as.integer(u < prob))
      if (f$valid) tail(f$p, 1) else NA_real_
    })
    for (alpha in c(.05, .05 / 6)) {
      analytic[[length(analytic) + 1L]] <- data.frame(axis, OR, alpha, observed_SE = se,
        power = power(log(OR), se, alpha))
      observed_power <- mean(p < alpha, na.rm = TRUE)
      simulation[[length(simulation) + 1L]] <- data.frame(axis, OR, direction, alpha, attempted = n,
        successful = sum(is.finite(p)), power = observed_power, MCSE = sqrt(observed_power *
          (1 - observed_power) / sum(is.finite(p))))
    }
  }
  for (alpha in c(.05, .05 / 6)) for (target in c(.8, .9)) {
    detectable[[length(detectable) + 1L]] <- data.frame(axis, alpha, target,
      minimum_OR = exp(uniroot(function(x) power(x, se, alpha) - target, c(0, 5))$root))
  }
}
save3(do.call(rbind, analytic), "analytical_power")
save3(do.call(rbind, simulation), "simulation_power")
save3(do.call(rbind, detectable), "minimum_detectable_effects")

