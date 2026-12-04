source("R/compartment_helpers.R")
library(InstaPrism)
raw <- bulk2()
ref <- readRDS(path("external/instaprism_reference/BRCA_refPhi.RDS"))
old <- readRDS(path("data/processed/composition/neotrip_instaprism_result.rds"))
x <- read_numeric04(stage04_input, c("patient_id", "arm"))
p <- read_tsv(path("metadata/neotrip_pair_manifest_v1.tsv"))
p <- p[match(x$patient_id, p$patient_id), ]
primary <- read_numeric05("data/processed/outcome/neotrip_primary_analysis_v2.tsv", c("patient_id", "arm"))
primary <- primary[match(x$patient_id, primary$patient_id), ]
b <- p$baseline_sample_id
f <- p$d1c2_sample_id
samples <- c(b, f)
original_fraction <- fractions2(old)
colnames(original_fraction) <- colnames(old@initial.scaler)
original_scores <- lapply(recover2(old)[1:2], scores2)
bulk <- read_numeric04("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv", c("patient_id", "arm"))
bulk <- bulk[match(x$patient_id, bulk$patient_id), ]
comp <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
notes <- list()
run_fit <- function(matrix, reference, label) {
  warning <- character()
  invisible(capture.output(fit <- withCallingHandlers(InstaPrism::InstaPrism(bulk_Expr = matrix,
    refPhi_cs = reference), warning = function(w) {
      warning <<- c(warning, conditionMessage(w))
      invokeRestart("muffleWarning")
    })))
  notes[[label]] <<- paste(unique(warning), collapse = " | ")
  fit
}
compare_fit <- function(fit, label, compartment_scores = NULL) {
  frac <- fractions2(fit)
  colnames(frac) <- colnames(fit@initial.scaler)
  changed <- x
  changed[, paste0("baseline_", comp)] <- 100 * t(frac[1:3, b])
  changed[, paste0("delta_", comp)] <- 100 * t(frac[1:3, f] - frac[1:3, b])
  cvars <- changed[, c(paste0("baseline_", comp), paste0("delta_", comp))] / 10
  fraction <- do.call(rbind, lapply(rownames(frac), function(type) data.frame(
    sensitivity = label, result = "composition", compartment = type,
    axis = "", measure = "fraction", method = "", retained_genes = nrow(fit@initial.scaler),
    correlation = cor(frac[type, samples], original_fraction[type, samples]),
    RMSE = sqrt(mean((frac[type, samples] - original_fraction[type, samples])^2)),
    OR = NA_real_, p = NA_real_, lower = NA_real_, upper = NA_real_)))
  result <- list(fraction)
  all_scores <- c(list(bulk = cbind(id = samples, rbind(as.matrix(bulk[, paste0("baseline_", spec2$axes)]),
    as.matrix(bulk[, paste0("d1c2_", spec2$axes)])))), compartment_scores)
  for (type in names(all_scores)) {
    s <- all_scores[[type]]
    if (type == "bulk") {
      ids <- s[, 1]
      s <- matrix(as.numeric(s[, -1]), ncol = length(spec2$axes), dimnames = list(ids, spec2$axes))
    }
    d <- changed
    for (axis in spec2$axes) {
      d[[paste0("baseline_", axis)]] <- s[b, axis]
      d[[paste0("delta_", axis)]] <- s[f, axis] - s[b, axis]
    }
    r <- crossfit_response(d, ridge)
    for (axis in spec2$axes) {
      o <- comparison2(d, s[b, axis], s[f, axis], r[, match(axis, ridge$axes)], cvars, primary$pcr)
      old <- if (type == "bulk") s[, axis] else original_scores[[type]][samples, axis]
      result[[length(result) + 1L]] <- data.frame(sensitivity = label, result = "outcome_association",
        compartment = type, axis, measure = "sample score", method = o$method,
        retained_genes = nrow(fit@initial.scaler), correlation = cor(s[samples, axis], old),
        RMSE = sqrt(mean((s[samples, axis] - old)^2)), OR = o$OR, p = o$p, lower = o$lower, upper = o$upper)
    }
  }
  result <- do.call(rbind, result)
  result$adjusted_p <- ave(result$p, result$method, FUN = function(p) p.adjust(p, "bonferroni"))
  result$warnings <- notes[[label]]
  result
}
set.seed(820202)
perturbed <- ref
perturbed@phi.cs <- ref@phi.cs * exp(matrix(rnorm(length(ref@phi.cs), sd = .15), nrow(ref@phi.cs)))
fit <- run_fit(raw[, samples], perturbed, "reference_perturbation")
scores <- lapply(recover2(fit)[1:2], scores2)
save2(compare_fit(fit, "reference_perturbation", scores), "reference_sensitivity")
excluded <- unique(unlist(genes2))
excluded_ref <- ref
excluded_ref@phi.cs <- ref@phi.cs[!rownames(ref@phi.cs) %in% excluded, , drop = FALSE]
stopifnot(nrow(excluded_ref@phi.cs) > 10000, all(colSums(excluded_ref@phi.cs) > 0),
  length(intersect(excluded, rownames(raw))) > 0)
fit <- run_fit(raw[!rownames(raw) %in% excluded, samples], excluded_ref, "Hallmark_genes_excluded")
stopifnot(!length(intersect(rownames(fit@initial.scaler), excluded)))
save2(compare_fit(fit, "Hallmark_genes_excluded"), "circularity_sensitivity")
cat("Compartment expression reference and circularity fits complete\n")

