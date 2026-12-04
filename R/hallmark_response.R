source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/checksums.R")
source("R/fold_generation.R")
source("R/expected_response.R")
hallmark_group <- "hallmark_response"
for (directory in c("results", "tables", "figures", "data/processed")) {
  dir.create(file.path(directory, hallmark_group), recursive = TRUE, showWarnings = FALSE)
}
dir.create(file.path("data/processed", hallmark_group, "checkpoints"), showWarnings = FALSE)
loc <- function(directory, ...) file.path(directory, hallmark_group, ...)
tab <- function(file) read.delim(file, check.names = FALSE, quote = "", comment.char = "")
save4 <- function(x, name, dir = "results") write_tsv(x, loc(dir, paste0(name, ".tsv")))
result <- function(name) tab(loc("results", paste0(name, ".tsv")))
spec4 <- yaml::read_yaml(loc("metadata", "hallmark_response_spec_v1.yml"))
z <- function(x) as.numeric(scale(x))
inputs <- read_input04()
pairs <- tab("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv")
pairs <- pairs[match(inputs$patient_id, pairs$patient_id), ]
frozen <- tab(stage04_long)
sets <- tab("metadata/pathways/confirmatory_gene_sets_v1.tsv")
aliases <- setNames(sets$axis, sets$gs_name)
aliases <- aliases[!duplicated(names(aliases))]
axes <- stage04_axes
focus <- c("hypoxia_stress", "stromal_emt", "apoptosis")
parts <- c("cancer_epithelial", "immune_fraction", "stromal_fraction")
comp <- as.vector(outer(c("baseline", "delta"), parts, paste, sep = "_"))
stopifnot(identical(pairs$patient_id, inputs$patient_id), identical(pairs$arm, inputs$arm))
outcome4 <- function() {
  d <- tab("data/processed/outcome/neotrip_primary_analysis_v2.tsv")
  d <- d[match(inputs$patient_id, d$patient_id), ]
  stopifnot(identical(d$patient_id, inputs$patient_id), identical(d$arm, inputs$arm), sum(d$pcr) == 63)
  data.frame(pcr = d$pcr, arm = as.integer(d$arm == "CT/A"), inputs[, comp] / 10)
}
fit4 <- function(d, terms) {
  warnings <- character()
  fit <- withCallingHandlers(glm(reformulate(terms, "pcr"), d, family = binomial(), na.action = na.fail),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  m <- model.matrix(fit)
  sep <- detectseparation::detect_separation(m, d$pcr, family = binomial(), intercept = TRUE)
  list(fit = fit, diagnostics = data.frame(n = nobs(fit), events = sum(d$pcr),
    converged = fit$converged, rank = fit$rank, columns = ncol(m),
    separation = any(is.infinite(coef(sep))), condition_number = kappa(scale(m[, -1]), exact = TRUE),
    warnings = paste(unique(warnings), collapse = " | ")))
}
effect4 <- function(model, terms) {
  fit <- model$fit
  beta <- sum(coef(fit)[terms])
  se <- sqrt(sum(vcov(fit)[terms, terms, drop = FALSE]))
  data.frame(beta, se, odds_ratio = exp(beta), lower = exp(beta - qnorm(.975) * se),
    upper = exp(beta + qnorm(.975) * se), p = 2 * pnorm(-abs(beta / se)), model$diagnostics)
}
plot4 <- function(plot, name, width = 8, height = 5) {
  for (ext in "pdf") ggplot2::ggsave(loc("figures", paste0(name, ".", ext)), plot,
    width = width, height = height, dpi = 300, bg = "white")
}
label4 <- function(x) tools::toTitleCase(gsub("_", " ", sub("^HALLMARK_", "", x)))
library(ggplot2)
