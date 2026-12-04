source("R/statistical_helpers.R")
set.seed(830304)
set <- read_tsv(path("metadata/pathways/confirmatory_gene_sets_v1.tsv"))
genes <- split(set$gene_symbol, set$axis)[axes]
grid <- expand.grid(axis1 = axes, axis2 = axes, stringsAsFactors = FALSE)
for (method in c("pearson", "spearman")) {
  result <- lapply(seq_len(nrow(grid)), function(i) {
    a <- grid$axis1[i]
    b <- grid$axis2[i]
    xx <- residual[, a]
    yy <- residual[, b]
    estimate <- cor(xx, yy, method = method)
    ci <- if (a == b) c(1, 1) else if (method == "pearson") cor.test(xx, yy)$conf.int else {
      values <- replicate(1000, {
        j <- sample(seq_along(xx), replace = TRUE)
        cor(xx[j], yy[j], method = method)
      })
      quantile(values, c(.025, .975))
    }
    data.frame(grid[i, ], correlation = estimate, lower = ci[1], upper = ci[2], n = length(xx))
  })
  save3(do.call(rbind, result), paste0("residual_", method, "_correlations"))
}
overlap <- lapply(seq_len(nrow(grid)), function(i) {
  a <- genes[[grid$axis1[i]]]
  b <- genes[[grid$axis2[i]]]
  k <- length(intersect(a, b))
  data.frame(grid[i, ], intersection = k, size1 = length(a), size2 = length(b),
    jaccard = k / length(union(a, b)), overlap_coefficient = k / min(length(a), length(b)))
})
save3(do.call(rbind, overlap), "pathway_gene_overlap")
target <- c("immune_interferon", "apoptosis")
shared <- intersect(genes[[target[1]]], genes[[target[2]]])
save3(data.frame(gene = sort(shared)), "interferon_apoptosis_shared_genes")
con <- gzfile(path("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"), "rt")
raw <- read.delim(con, check.names = FALSE, quote = "", comment.char = "")
close(con)
m <- as.matrix(raw[, -(1:3)])
rownames(m) <- raw[[1]]
p <- read_tsv(path("metadata/neotrip_pair_manifest_v1.tsv"))
p <- p[match(observed$patient_id, p$patient_id), ]
ranks <- singscore::rankGenes(m[, c(p$baseline_sample_id, p$d1c2_sample_id)], tiesMethod = "min")
modified <- lapply(genes[target], setdiff, shared)
x <- inputs
coverage <- numeric(length(target))
for (a in seq_along(target)) {
  axis <- target[a]
  available <- intersect(modified[[axis]], rownames(m))
  coverage[a] <- length(available)
  stopifnot(length(available) / length(modified[[axis]]) >= .8)
  scored <- singscore::simpleScore(ranks, upSet = available, knownDirection = TRUE, centerScore = TRUE)$TotalScore
  x[[paste0("baseline_", axis)]] <- head(scored, nrow(x))
  x[[paste0("delta_", axis)]] <- tail(scored, nrow(x)) - head(scored, nrow(x))
}
r <- scale(crossfit_response(x, ridge))
colnames(r) <- axes
sensitivity <- do.call(rbind, lapply(seq_along(target), function(j) {
  a <- target[j]
  fit <- fit3(cbind(adjustment, zscore(x[[paste0("baseline_", a)]]), r[, a]), y)
  data.frame(axis = a, removed = length(shared), available = coverage[j], retained = length(modified[[a]]),
    original_pearson = cor(residual[, target])[1, 2], revised_pearson = cor(r[, target])[1, 2],
    original_spearman = cor(residual[, target], method = "spearman")[1, 2],
    revised_spearman = cor(r[, target], method = "spearman")[1, 2], effect3(fit, length(fit$beta)))
}))
sensitivity$adjusted_p <- p.adjust(sensitivity$p, "bonferroni")
save3(sensitivity, "shared_gene_exclusion_sensitivity")
joint <- lapply(list(two_pathway = target, six_pathway = axes), function(included) {
  m <- cbind(adjustment, base[, included, drop = FALSE], residual[, included, drop = FALSE])
  colnames(m) <- c(colnames(adjustment), paste0("baseline_", included), paste0("residual_", included))
  fit <- fit3(m, y)
  sep <- detectseparation::detect_separation(m, y, family = binomial(), intercept = TRUE)
  vif <- vapply(included, function(a) {
    idx <- match(paste0("residual_", a), colnames(m))
    1 / (sum(qr.resid(qr(m[, -idx]), m[, idx])^2) / sum((m[, idx] - mean(m[, idx]))^2))
  }, numeric(1))
  condition <- kappa(scale(m[, -1]), exact = TRUE)
  data.frame(axis = included, parameters = ncol(m), rank = fit$rank, separation = any(is.infinite(coef(sep))),
    condition_number = condition, residual_VIF = vif, effect3(fit, match(paste0("residual_", included), colnames(m))))
})
joint <- do.call(rbind, Map(function(x, n) data.frame(model = n, x), joint, names(joint)))
joint$adjusted_p <- ave(joint$p, joint$model, FUN = function(p) p.adjust(p, "bonferroni"))
save3(joint, "joint_pathway_models")
pc <- prcomp(residual, center = TRUE, scale. = TRUE)
variance <- pc$sdev^2
cum <- cumsum(variance) / sum(variance)
retain <- which(cum >= .8)[1]
save3(data.frame(component = colnames(pc$x), eigenvalue = variance, explained = variance / sum(variance),
  cumulative = cum, retained = seq_along(cum) <= retain), "pca_explained_variance")
save3(data.frame(axis = rownames(pc$rotation), pc$rotation), "pca_loadings")
result <- do.call(rbind, lapply(seq_len(retain), function(j) {
  f <- fit3(cbind(adjustment, base, component = zscore(pc$x[, j])), y)
  data.frame(component = colnames(pc$x)[j], effect3(f, length(f$beta)))
}))
result$adjusted_p <- p.adjust(result$p, "bonferroni")
save3(result, "pca_outcome_associations")

