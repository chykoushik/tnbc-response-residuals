calibrate_response <- function(ridge, settings) {
  ids <- c("patient_id", "arm")
  x <- read_numeric04("data/processed/pathways/neotrip_model_inputs_blinded_v1.tsv", ids)
  paired <- read_numeric04("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv", ids)
  r <- read_numeric04("data/processed/residuals/neotrip_crossfitted_residuals_long_v1.tsv", c(ids, "axis"))
  axes <- ridge$axes
  paired <- paired[match(x$patient_id, paired$patient_id), ]
  component <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
  baseline <- as.matrix(x[, paste0("baseline_", axes)])
  change <- as.matrix(x[, paste0("delta_", axes)])
  followup <- as.matrix(paired[, paste0("d1c2_", axes)])
  residual <- sapply(axes, function(a) {
    z <- r[r$axis == a, ]
    z$residual[match(x$patient_id, z$patient_id)]
  })
  b <- as.matrix(x[, paste0("baseline_", component)]) / 100
  f <- b + as.matrix(x[, paste0("delta_", component)]) / 100
  b <- cbind(b, normal = 1 - rowSums(b))
  f <- cbind(f, normal = 1 - rowSums(f))
  stopifnot(all(b > 0), all(f > 0), max(abs(followup - baseline - change)) < 1e-10)
  design <- design04(x, ridge)
  arm <- design[, "arm"]
  location <- colMeans(design)
  spread <- apply(design, 2, sd)
  standardized <- scale(design, location, spread)
  penalty <- diag(c(0, rep(nrow(x) * 0.1, ncol(design))))
  predictors <- cbind(intercept = 1, standardized)
  coefficients <- solve(crossprod(predictors) + penalty, crossprod(predictors, change))
  set <- read_tsv(path("metadata/pathways/confirmatory_gene_sets_v1.tsv"))
  genes <- split(set$gene_symbol, set$axis)[axes]
  con <- gzfile(path("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"), "rt")
  bulk <- read.delim(con, check.names = FALSE, quote = "", comment.char = "")
  close(con)
  gene_means <- setNames(rowMeans(as.matrix(bulk[, -(1:3)])), bulk[[1]])
  gene_means <- pmax(gene_means, 0.01)
  hallmarks <- intersect(unique(unlist(genes)), names(gene_means))
  background <- sort(gene_means[setdiff(names(gene_means), hallmarks)])
  background <- names(background)[round(seq(1, length(background), length.out = settings$reference_genes))]
  genes_used <- c(hallmarks, background)
  membership <- sapply(genes, function(set) as.numeric(genes_used %in% set))
  rownames(membership) <- genes_used
  set.seed(settings$master_seed)
  enrichment <- rbind(c(0, 1, 0, 0.7, 0.5, 0.3), c(1, 0.2, 0.1, 0.2, 0.2, 0.3),
    c(0.1, 0, 1, 0, 0.8, 0.4), c(0, 0.1, 0, 0.1, 0, 0.1))
  profiles <- exp(log(gene_means[genes_used]) + settings$compartment_pathway_log_enrichment *
    membership %*% t(enrichment) + matrix(rnorm(length(genes_used) * 4, sd = settings$gene_cell_type_log_sd), ncol = 4))
  rownames(profiles) <- genes_used
  profiles <- profiles / as.vector(profiles %*% colMeans(b))
  profiles <- profiles * gene_means[genes_used]
  colnames(profiles) <- c("malignant", "immune", "stromal", "normal")
  list(x = x, arm = arm, baseline = baseline, followup = followup, change = change,
    b = b, f = f, location = location, spread = spread, coefficients = coefficients,
    residual_sd = apply(residual, 2, sd), residual_corr = cor(residual),
    baseline_corr = cor(baseline), genes = genes, membership = membership, profiles = profiles)
}

close_fractions <- function(log_parts) {
  parts <- exp(log_parts)
  parts / rowSums(parts)
}

crossfit_response <- function(x, ridge) {
  m <- design04(x, ridge)
  outer <- assign_folds04(x$patient_id, x$arm, ridge$outer_folds, ridge$master_seed, ridge$rng_kind)
  delta <- as.matrix(x[, ridge$outcomes])
  expected <- matrix(NA_real_, nrow(x), length(ridge$axes))
  for (k in seq_len(ridge$outer_folds)) {
    test <- which(outer == k)
    train <- which(outer != k)
    inner <- assign_folds04(x$patient_id[train], x$arm[train], ridge$inner_folds,
      ridge$master_seed + k, ridge$rng_kind)
    for (a in seq_along(ridge$axes)) {
      fit <- glmnet::cv.glmnet(m[train, , drop = FALSE], delta[train, a],
        family = ridge$model_family, alpha = ridge$alpha, intercept = ridge$intercept,
        standardize = ridge$standardize, type.measure = ridge$type_measure,
        nlambda = ridge$nlambda, lambda.min.ratio = ridge$lambda_min_ratio,
        nfolds = ridge$inner_folds, foldid = inner, grouped = ridge$cv_grouped,
        alignment = ridge$cv_alignment, parallel = ridge$cv_parallel, keep = TRUE)
      if (fit$glmnet.fit$jerr != 0L || !is.finite(fit$lambda.1se)) stop("Ridge fitting failed")
      expected[test, a] <- predict(fit, m[test, , drop = FALSE], s = ridge$lambda_rule)
    }
  }
  delta - expected
}

simulate_response <- function(cal, scenario, ridge, settings, seed) {
  set.seed(seed)
  n <- nrow(cal$x)
  p <- length(ridge$axes)
  corr_draw <- function(correlation) matrix(rnorm(n * p), n, p) %*% chol(correlation)
  sampled <- seq_len(n)
  for (arm in unique(cal$arm)) {
    rows <- which(cal$arm == arm)
    sampled[rows] <- sample(rows, replace = TRUE)
  }
  b <- cal$b[sampled, ]
  f <- close_fractions(log(b) + scenario$shift * (log(cal$f[sampled, ]) - log(b)))
  e <- matrix(rnorm(n * 4), n)
  eb <- close_fractions(log(b) + scenario$deconv * e)
  rho <- settings$composition_error_time_correlation
  ef <- close_fractions(log(f) + scenario$deconv *
    (rho * e + sqrt(1 - rho^2) * matrix(rnorm(n * 4), n)))
  true_base <- cal$baseline[sampled, , drop = FALSE]
  design <- design04(cal$x[sampled, ], ridge)
  predictable <- cbind(1, scale(design, cal$location, cal$spread)) %*% cal$coefficients
  predictable <- sweep(predictable, 2, colMeans(cal$change), "-") * scenario$predict
  predictable <- sweep(predictable, 2, colMeans(cal$change), "+")
  active <- ridge$axes %in% settings$active_axes
  latent_corr <- cal$residual_corr
  latent_corr[outer(active, active, "!=")] <- 0
  latent <- corr_draw(latent_corr)
  biological <- sweep(latent, 2, cal$residual_sd * scenario$latent, "*")
  error1 <- corr_draw(cal$baseline_corr)
  error2 <- scenario$rho * error1 + sqrt(1 - scenario$rho^2) * corr_draw(cal$baseline_corr)
  error1 <- sweep(error1, 2, scenario$eb * cal$residual_sd, "*")
  error2 <- sweep(error2, 2, scenario$ef * cal$residual_sd, "*")
  if (scenario$mode == "expression") {
    fold <- function(parts, signal) {
      expression <- (cal$profiles %*% t(parts)) *
        exp(settings$score_to_log_expression * cal$membership %*% t(signal) +
          matrix(rnorm(nrow(cal$profiles) * n, sd = settings$gene_measurement_log_sd), ncol = n))
      ranks <- singscore::rankGenes(expression, tiesMethod = "min")
      sapply(cal$genes, function(genes)
        singscore::simpleScore(ranks, upSet = intersect(genes, rownames(expression)),
          centerScore = TRUE, knownDirection = TRUE)$TotalScore)
    }
    centered <- sweep(true_base, 2, colMeans(cal$baseline), "-")
    baseline <- fold(b, centered + error1)
    followup <- fold(f, centered + predictable + biological + error2)
  } else {
    loading <- rbind(c(0, 1, 0, 0.7, 0.5, 0.3), c(1, 0.2, 0.1, 0.2, 0.2, 0.3),
      c(0.1, 0, 1, 0, 0.8, 0.4), c(0, 0.1, 0, 0.1, 0, 0.1))
    comp_effect <- (f - b) %*% loading
    comp_effect <- sweep(comp_effect, 2, apply(cal$change, 2, sd) /
      apply((cal$f - cal$b) %*% loading, 2, sd) * settings$composition_effect_multiplier, "*")
    baseline <- true_base + error1
    followup <- true_base + predictable + biological + comp_effect + error2
  }
  clinical <- 0.25 * cal$arm + 0.30 * as.numeric(scale(b[, 1])) -
    0.25 * as.numeric(scale(f[, 1] - b[, 1]))
  truth <- log(scenario$OR) * active
  eta <- clinical + as.vector(latent %*% truth)
  intercept <- uniroot(function(a) mean(plogis(a + eta)) - settings$prevalence, c(-15, 15))$root
  probability <- plogis(intercept + eta)
  outcome <- rbinom(n, 1, probability)
  x <- cal$x
  x[, paste0("baseline_", ridge$axes)] <- baseline
  x[, ridge$outcomes] <- followup - baseline
  comp <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
  x[, paste0("baseline_", comp)] <- 100 * eb[, 1:3]
  x[, paste0("delta_", comp)] <- 100 * (ef - eb)[, 1:3]
  warnings <- character()
  capture_warning <- function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
  residual <- withCallingHandlers(crossfit_response(x, ridge), warning = capture_warning)
  adjust <- cbind(intercept = 1, arm = cal$arm, 10 * eb[, 1:3], 10 * (ef - eb)[, 1:3])
  logit <- function(m, y, offset = NULL, fractional = FALSE) {
    family <- binomial()
    if (fractional) family$initialize <- expression({
      n <- rep.int(1, nobs)
      mustart <- (weights * y + 0.5) / (weights + 1)
    })
    fit <- withCallingHandlers(glm.fit(m, y, family = family, offset = offset),
      warning = capture_warning)
    se <- rep(NA_real_, ncol(m))
    if (fit$rank == ncol(m)) {
      se[fit$qr$pivot] <- sqrt(diag(chol2inv(qr.R(fit$qr))))
    }
    list(beta = fit$coefficients, se = se, converged = fit$converged,
      valid = fit$converged && fit$rank == ncol(m) && !fit$boundary &&
        all(is.finite(se)) && (fractional || all(fit$fitted.values > 1e-8 & fit$fitted.values < 1 - 1e-8)))
  }
  rows <- list()
  for (a in seq_len(p)) {
    shared <- cbind(adjust, baseline = as.numeric(scale(baseline[, a])))
    proxies <- cbind(residual = residual[, a], followup = followup[, a], change = followup[, a] - baseline[, a],
      oracle = latent[, a])
    for (method in colnames(proxies)) {
      proxy <- proxies[, method]
      if (method == "oracle") {
        model <- logit(cbind(shared, latent[, -a, drop = FALSE], proxy = proxy), outcome, clinical)
        target <- truth[a]
      } else if (method == "change") {
        ratio <- sd(proxy) / sd(proxies[, "followup"])
        model <- followup_fit
        model$beta["proxy"] <- model$beta["proxy"] * ratio
        model$se[length(model$se)] <- tail(model$se, 1) * ratio
        target <- followup_target * ratio
      } else {
        m <- cbind(shared, proxy = as.numeric(scale(proxy)))
        model <- logit(m, outcome)
        target_fit <- logit(m, probability, fractional = TRUE)
        target <- if (target_fit$valid) target_fit$beta[["proxy"]] else NA_real_
        if (method == "followup") {
          followup_fit <- model
          followup_target <- target
        }
      }
      beta <- if (model$valid) model$beta[["proxy"]] else NA_real_
      se <- if (model$valid) tail(model$se, 1) else NA_real_
      partial <- qr.resid(qr(shared), cbind(proxy, latent[, a]))
      rows[[length(rows) + 1L]] <- data.frame(axis = ridge$axes[a], method, active = truth[a] != 0,
        truth = truth[a], target, beta, se, p = 2 * pnorm(-abs(beta / se)),
        covered = abs(beta - target) <= qnorm(.975) * se, correlation = cor(proxy, latent[, a]),
        partial_correlation = cor(partial[, 1], partial[, 2]),
        recovery_rmse = sqrt(mean((scale(proxy) - scale(latent[, a]))^2)),
        converged = model$converged, valid = model$valid, target_valid = is.finite(target),
        prevalence = mean(outcome), expected_prevalence = mean(probability))
    }
  }
  list(rows = do.call(rbind, rows), warnings = unique(warnings))
}

