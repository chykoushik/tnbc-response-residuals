source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/checksums.R")
source("R/fold_generation.R")
source("R/expected_response.R")
source("R/outcome_manifest.R")
source("R/response_simulation.R")
compartment_group <- "compartment_expression"
out2 <- file.path("results", compartment_group)
dir.create(out2, recursive = TRUE, showWarnings = FALSE)
spec2 <- yaml::read_yaml(file.path("metadata", compartment_group, "compartment_expression_spec_v1.yml"))
ridge <- read_spec04()
sets2 <- read_tsv(path("metadata/pathways/confirmatory_gene_sets_v1.tsv"))
genes2 <- split(sets2$gene_symbol, sets2$axis)[spec2$axes]
save2 <- function(x, name) write_tsv(x, file.path(out2, paste0(name, ".tsv")))
bulk2 <- function() {
  con <- gzfile(path("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"), "rt")
  on.exit(close(con))
  d <- read.delim(con, check.names = FALSE, quote = "", comment.char = "")
  x <- as.matrix(d[, -(1:3)])
  rownames(x) <- d[[1]]
  x
}
source("R/compartment_allocation.R")
scores2 <- function(x, sets = genes2) {
  rank <- singscore::rankGenes(x, tiesMethod = "min")
  ans <- sapply(sets, function(g) {
    g <- intersect(g, rownames(x))
    stopifnot(length(g) > 0)
    singscore::simpleScore(rank, upSet = g, knownDirection = TRUE, centerScore = TRUE)$TotalScore
  })
  rownames(ans) <- colnames(x)
  ans
}
comparison2 <- function(x, baseline, followup, residual, composition, outcome) {
  z <- function(x) as.numeric(scale(x))
  fit <- function(response) {
    d <- data.frame(outcome, arm = x$arm, baseline = z(baseline), composition, response = z(response))
    f <- glm(outcome ~ ., data = d, family = binomial())
    b <- coef(summary(f))["response", ]
    data.frame(n = nobs(f), events = sum(outcome), beta = b[1], SE = b[2], OR = exp(b[1]),
      lower = exp(b[1] - qnorm(.975) * b[2]), upper = exp(b[1] + qnorm(.975) * b[2]),
      p = b[4], converged = f$converged, full_rank = f$rank == ncol(model.matrix(f)))
  }
  rbind(data.frame(method = "baseline_adjusted_change", fit(followup - baseline)),
    data.frame(method = "cross_fitted_residual", fit(residual)))
}
