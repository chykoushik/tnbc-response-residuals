source("R/statistical_helpers.R")
folder <- file.path("data", "processed", robustness_group, "checkpoints")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
group_folds <- function(ids, arm, seed) {
  unique_ids <- !duplicated(ids)
  assigned <- assign_folds04(ids[unique_ids], arm[unique_ids], 10, seed, ridge$rng_kind)
  assigned[match(ids, ids[unique_ids])]
}
run_boot <- function(i) {
  set.seed(spec3$pipeline_seed + i)
  ix <- unlist(lapply(split(seq_along(y), inputs$arm), function(j) sample(j, length(j), TRUE)))
  x <- inputs[ix, ]
  id <- x$patient_id
  x$patient_id <- sprintf("bootstrap%03d", seq_len(nrow(x)))
  m <- design04(x, ridge)
  change <- as.matrix(x[, ridge$outcomes])
  outer <- group_folds(id, x$arm, ridge$master_seed)
  expected <- matrix(NA_real_, nrow(x), length(axes))
  for (k in 1:10) {
    train <- which(outer != k)
    test <- which(outer == k)
    stopifnot(!length(intersect(id[train], id[test])))
    inner <- group_folds(id[train], x$arm[train], ridge$master_seed + k)
    stopifnot(!anyDuplicated(unique(data.frame(id = id[train], inner))$id))
    for (a in seq_along(axes)) {
      f <- glmnet::cv.glmnet(m[train, , drop = FALSE], change[train, a], family = ridge$model_family,
        alpha = ridge$alpha, intercept = ridge$intercept, standardize = ridge$standardize,
        type.measure = ridge$type_measure, nlambda = ridge$nlambda, lambda.min.ratio = ridge$lambda_min_ratio,
        nfolds = 10, foldid = inner, grouped = ridge$cv_grouped, alignment = ridge$cv_alignment,
        parallel = FALSE, keep = TRUE)
      stopifnot(f$glmnet.fit$jerr == 0L)
      expected[test, a] <- predict(f, m[test, , drop = FALSE], s = ridge$lambda_rule)
    }
  }
  r <- scale(change - expected)
  vapply(seq_along(axes), function(a) {
    fit <- fit3(cbind(adjustment[ix, ], zscore(x[[paste0("baseline_", axes[a])]]), r[, a]), y[ix])
    if (!fit$valid) stop("Outcome model failed for ", axes[a])
    unname(tail(fit$beta, 1))
  }, numeric(1))
}
signature <- digest::digest(list(spec3, ridge, inputs, y,
  as.character(getRversion()), as.character(packageVersion("glmnet")),
  vapply(c("scripts/45_pipeline_bootstrap.R",
    "R/statistical_helpers.R", "R/expected_response.R",
    "R/fold_generation.R"), sha256, "")), algo = "sha256")
batch <- function(indices) {
  file <- file.path(folder, sprintf("pipeline_%04d.rds", min(indices)))
  if (file.exists(file)) {
    saved <- readRDS(file)
    if (!identical(saved$signature, signature) || !identical(saved$indices, indices)) {
      stop("Bootstrap checkpoint is incompatible. Use a fresh project copy to rerun.")
    }
    return(saved)
  }
  {
    values <- lapply(indices, function(i) tryCatch(
      withCallingHandlers(run_boot(i), warning = function(w) stop(conditionMessage(w))),
      error = function(e) conditionMessage(e)))
    tmp <- paste0(file, ".tmp")
    saveRDS(list(indices = indices, values = values, signature = signature), tmp)
    stopifnot(file.rename(tmp, file))
  }
  readRDS(file)
}
args <- commandArgs(TRUE)
if ("--smoke" %in% args) {
  stopifnot(all(is.finite(run_boot(40001L))))
  cat("Pipeline bootstrap smoke test passed\n")
} else {
  groups <- split(seq_len(spec3$pipeline_successes), ceiling(seq_len(spec3$pipeline_successes) / 10))
  cl <- parallel::makePSOCKcluster(12, rscript_args = "--no-init-file")
  b <- tryCatch({
    parallel::clusterEvalQ(cl, {source("R/statistical_helpers.R"); NULL})
    parallel::clusterExport(cl, c("group_folds", "run_boot", "batch", "folder", "signature"))
    parallel::parLapplyLB(cl, groups, batch, chunk.size = 1)
  }, finally = parallel::stopCluster(cl))
  values <- unlist(lapply(b, "[[", "values"), recursive = FALSE)
  good <- vapply(values, is.numeric, logical(1))
  next_id <- length(values)
  while (sum(good) < spec3$pipeline_successes && next_id < spec3$pipeline_successes + 200) {
    next_id <- next_id + 1L
    values <- c(values, batch(next_id)$values)
    good <- vapply(values, is.numeric, logical(1))
  }
  m <- do.call(rbind, values[good])
  frozen <- read_tsv(path("results/stage05_primary/primary_residual_associations_v2.tsv"))
  frozen <- frozen[match(axes, frozen$axis), ]
  save3(data.frame(axis = axes, attempted = length(values), successful = sum(good),
    original_beta = as.numeric(frozen$beta), original_SE = as.numeric(frozen$standard_error),
    original_lower_OR = as.numeric(frozen$ci95_lower), original_upper_OR = as.numeric(frozen$ci95_upper),
    bootstrap_mean_beta = colMeans(m), bootstrap_SE = apply(m, 2, sd),
    percentile_lower_OR = exp(apply(m, 2, quantile, .025)),
    percentile_upper_OR = exp(apply(m, 2, quantile, .975))), "pipeline_bootstrap_confidence_intervals")
  save3(data.frame(repetition = which(!good), reason = as.character(values[!good])),
    "bootstrap_failure_records")
  save3(data.frame(attempted = length(values), successful = sum(good), failed = sum(!good),
    failure_rate = mean(!good)), "bootstrap_failure_summary")
  cat("Pipeline bootstrap complete\n")
}

