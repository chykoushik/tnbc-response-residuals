source("R/compartment_helpers.R")
library(InstaPrism)
set.seed(spec2$mixture_seed)
ref <- readRDS(path("external/instaprism_reference/BRCA_refPhi.RDS"))
available <- rownames(ref@phi.cs)
use <- intersect(unique(unlist(genes2)), available)
background <- setdiff(available, use)
use <- c(use, sample(background, 400))
ref@phi.cs <- ref@phi.cs[use, , drop = FALSE]
ref@phi.cs <- pmax(ref@phi.cs, 1e-12)
ref@phi.cs <- sweep(ref@phi.cs, 2, colSums(ref@phi.cs), "/")
profiles <- sapply(groups2, function(types)
  rowMeans(ref@phi.cs[, unlist(ref@map[types], use.names = FALSE), drop = FALSE]))
profiles <- sweep(profiles, 2, colSums(profiles), "/")
x <- read_numeric04(stage04_input, c("patient_id", "arm"))
comp <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
b <- as.matrix(x[, paste0("baseline_", comp)]) / 100
f <- b + as.matrix(x[, paste0("delta_", comp)]) / 100
b <- cbind(b, 1 - rowSums(b))
f <- cbind(f, 1 - rowSums(f))
n <- spec2$mixture_repetitions
rows <- warnings <- list()
for (scenario in spec2$mixture_conditions) {
  sampled <- sample(seq_len(nrow(b)), n, TRUE)
  before <- b[sampled, ]
  after <- if (scenario == "expression_only") before else f[sampled, ]
  if (scenario == "low_abundance") {
    before[, 1:2] <- before[, 1:2] * .06
    after[, 1:2] <- after[, 1:2] * .06
    before <- before / rowSums(before)
    after <- after / rowSums(after)
  }
  profile <- profiles
  if (scenario == "reference_mismatch") {
    profile <- profile * exp(matrix(rnorm(length(profile), sd = .6), nrow(profile)))
    profile <- sweep(profile, 2, colSums(profile), "/")
  }
  truth_b <- truth_f <- list()
  for (j in seq_len(ncol(profile))) {
    start <- matrix(profile[, j], nrow(profile), n, dimnames = list(rownames(profile), paste0("B", seq_len(n))))
    end <- start
    if (scenario != "composition_only" && j <= 2L) {
      for (axis in spec2$axes) {
        effect <- rnorm(n, mean = if (axis == "apoptosis") .25 else .35, sd = .35)
        members <- rownames(end) %in% genes2[[axis]]
        end[members, ] <- sweep(end[members, , drop = FALSE], 2, exp(effect), "*")
      }
    }
    end <- sweep(end, 2, colSums(end), "/")
    colnames(end) <- paste0("F", seq_len(n))
    truth_b[[j]] <- start
    truth_f[[j]] <- end
  }
  bulk_b <- Reduce("+", lapply(seq_len(ncol(profile)), function(j) sweep(truth_b[[j]], 2, before[, j], "*")))
  bulk_f <- Reduce("+", lapply(seq_len(ncol(profile)), function(j) sweep(truth_f[[j]], 2, after[, j], "*")))
  truth_bulk <- cbind(bulk_b, bulk_f) * 1e6
  stopifnot(all(is.finite(truth_bulk)), all(is.finite(profiles)), all(is.finite(b)), all(is.finite(f)))
  input <- truth_bulk
  if (scenario == "deconvolution_error") input <- input * exp(matrix(rnorm(length(input), sd = .5), nrow(input)))
  notes <- character()
  invisible(capture.output(model <- withCallingHandlers(
    InstaPrism::InstaPrism(bulk_Expr = input, refPhi_cs = ref, filter = FALSE),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })))
  if (length(notes)) warnings[[scenario]] <- data.frame(scenario, warning = unique(notes))
  estimated <- recover2(model)
  fraction <- t(fractions2(model))
  reconstru <- Reduce("+", estimated)
  bulk_error <- sqrt(colMeans(((reconstru - truth_bulk) / 1e6)^2))
  for (j in 1:2) {
    known <- scores2(truth_f[[j]]) - scores2(truth_b[[j]])
    scores <- scores2(estimated[[j]])
    estimate <- scores[n + seq_len(n), ] - scores[seq_len(n), ]
    if (scenario == "composition_only") known[,] <- 0
    for (a in seq_along(spec2$axes)) rows[[length(rows) + 1L]] <- data.frame(scenario,
      compartment = names(estimated)[j], axis = spec2$axes[a], replication = seq_len(n),
      true_change = known[, a], recovered_change = estimate[, a],
      fraction_error = (fraction[n + seq_len(n), j] - fraction[seq_len(n), j]) - (after[, j] - before[, j]),
      bulk_RMSE = (bulk_error[seq_len(n)] + bulk_error[n + seq_len(n)]) / 2)
  }
  cat("Mixture scenario complete", scenario, "\n")
}
rows <- do.call(rbind, rows)
measure <- function(x) {
  err <- x$recovered_change - x$true_change
  active <- abs(x$true_change) > 1e-10
  c(bias = mean(err), RMSE = sqrt(mean(err^2)),
    correlation = if (sd(x$true_change) > 1e-10) cor(x$true_change, x$recovered_change) else NA_real_,
    direction_agreement = if (any(active)) mean(sign(x$true_change[active]) == sign(x$recovered_change[active])) else NA_real_,
    apparent_change_RMSE = if (!any(active)) sqrt(mean(x$recovered_change^2)) else NA_real_,
    fraction_change_RMSE = sqrt(mean(x$fraction_error^2)), bulk_expression_RMSE = mean(x$bulk_RMSE))
}
groups <- split(rows, list(rows$scenario, rows$compartment, rows$axis))
metric <- uncertainty <- list()
for (key in names(groups)) {
  x <- groups[[key]]
  if (!nrow(x)) next
  a <- measure(x)
  boot <- replicate(300, measure(x[sample(seq_len(nrow(x)), replace = TRUE), ]))
  header <- x[1, c("scenario", "compartment", "axis")]
  rownames(header) <- NULL
  metric[[key]] <- cbind(header, repetitions = nrow(x), as.data.frame(as.list(a)))
  uncertainty[[key]] <- cbind(header, metric = names(a), estimate = unname(a),
    MCSE = apply(boot, 1, sd, na.rm = TRUE))
}
save2(do.call(rbind, metric), "mixture_validation_performance")
save2(do.call(rbind, uncertainty), "mixture_validation_uncertainty")
save2(if (length(warnings)) do.call(rbind, warnings) else data.frame(scenario = character(), warning = character()),
  "mixture_execution_warnings")

