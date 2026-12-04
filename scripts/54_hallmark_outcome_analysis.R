source("R/hallmark_response.R")
file <- loc("data/processed", "checkpoints", "hallmark_patient_scores_residuals.tsv.gz")
if (!file.exists(file)) stop("Hallmark patient scores and residuals are unavailable")
patient_scores <- tab(file)
scores <- split(patient_scores, patient_scores$gs_name)
data <- outcome4()
method_results <- tab("results/response_methods/model_associations.tsv")
checks <- tab("results/response_methods/model_checks.tsv")
analysis <- list()
for (method in c("residual", "conventional")) {
  analysis[[method]] <- do.call(rbind, lapply(scores, function(s) {
    stopifnot(identical(s$patient_id, inputs$patient_id))
    axis <- unname(aliases[s$gs_name[1]])
    if (!is.na(axis)) {
      model <- if (method == "residual") "M1" else "M2"
      a <- method_results[method_results$axis == axis & method_results$model == model & method_results$focal, ]
      k <- checks[checks$axis == axis & checks$model == model, ]
      stopifnot(nrow(a) == 1L, nrow(k) == 1L)
      effect <- data.frame(a[, c("beta", "se", "odds_ratio")], lower = a$ci_lower, upper = a$ci_upper,
        p = a$p, k[, c("n", "events", "converged", "rank", "columns", "separation")],
        condition_number = NA_real_, warnings = k$warnings)
    } else {
      d <- transform(data, baseline = z(s$baseline),
        response = if (method == "residual") s$residual_z else z(s$d1c2))
      effect <- effect4(fit4(d, c("arm", comp, "baseline", "response")), "response")
    }
    data.frame(gs_name = s$gs_name[1], source = if (is.na(axis)) "Hallmark response" else "Response method comparison", effect)
  }))
  a <- analysis[[method]]
  stopifnot(nrow(a) == length(scores), !anyDuplicated(a$gs_name))
  stopifnot(all(a$converged), !any(a$separation), all(a$rank == a$columns), all(is.finite(a$p)))
  a$fdr <- p.adjust(a$p, "BH")
  analysis[[method]] <- a
  save4(a, paste0("hallmark_", method, "_associations"))
}
a <- analysis$residual
b <- analysis$conventional
comparison <- merge(a[, c("gs_name", "beta", "odds_ratio", "p", "fdr")],
  b[, c("gs_name", "beta", "odds_ratio", "p", "fdr")], by = "gs_name", suffixes = c("_residual", "_D1C2"))
comparison$same_direction <- sign(comparison$beta_residual) == sign(comparison$beta_D1C2)
save4(comparison, "hallmark_method_comparison")
save4(do.call(rbind, lapply(names(analysis), function(method) {
  d <- analysis[[method]]
  data.frame(method, tested = nrow(d), fdr_below_005 = sum(d$fdr < .05),
    fdr_below_010 = sum(d$fdr < .10), minimum_fdr = min(d$fdr))
})), "hallmark_fdr_summary")
membership <- tab(loc("metadata", "hallmark_gene_sets_v1.tsv"))
genes <- split(membership$gene_symbol, membership$gs_name)
old_cor <- tab("results/statistical_robustness/residual_pearson_correlations.tsv")
old_overlap <- tab("results/statistical_robustness/pathway_gene_overlap.tsv")
profile <- sapply(scores, function(s) s$residual)
r <- diag(ncol(profile))
dimnames(r) <- list(names(scores), names(scores))
for (i in seq_len(ncol(profile) - 1L)) for (j in seq.int(i + 1L, ncol(profile))) {
  p <- names(scores)[c(i, j)]
  ax <- unname(aliases[p])
  r[i, j] <- r[j, i] <- if (all(!is.na(ax)))
    old_cor$correlation[old_cor$axis1 == ax[1] & old_cor$axis2 == ax[2]] else cor(profile[, i], profile[, j])
}
save4(data.frame(gs_name = rownames(r), r, check.names = FALSE), "hallmark_residual_correlations")
grid <- expand.grid(pathway1 = names(genes), pathway2 = names(genes), stringsAsFactors = FALSE)
overlap <- lapply(seq_len(nrow(grid)), function(i) {
  g <- unlist(grid[i, ], use.names = FALSE)
  ax <- unname(aliases[g])
  if (all(!is.na(ax))) {
    old <- old_overlap[old_overlap$axis1 == ax[1] & old_overlap$axis2 == ax[2], ]
    return(data.frame(grid[i, ], old[, c("intersection", "size1", "size2", "jaccard", "overlap_coefficient")]))
  }
  x <- genes[[g[1]]]
  y <- genes[[g[2]]]
  k <- length(intersect(x, y))
  data.frame(grid[i, ], intersection = k, size1 = length(x), size2 = length(y),
    jaccard = k / length(union(x, y)), overlap_coefficient = k / min(length(x), length(y)))
})
save4(do.call(rbind, overlap), "hallmark_gene_overlap")
tree <- hclust(as.dist(1 - r), method = "average")
order <- tree$labels[tree$order]
clusters <- cutree(tree, h = .5)[order]
save4(data.frame(gs_name = order, cluster = unname(clusters), order = seq_along(order)), "hallmark_pathway_clusters")
show <- rbind(transform(a, method = "Residual"), transform(b, method = "Baseline adjusted D1C2"))
show$pathway <- factor(label4(show$gs_name), levels = label4(a$gs_name[order(a$beta)]))
plot4(ggplot(show, aes(odds_ratio, pathway)) + geom_vline(xintercept = 1, colour = "grey65") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#176D75", linewidth = .25) +
  facet_wrap(~method) + scale_x_log10() + theme_bw(10) +
  labs(x = "Odds ratio per SD (95% CI)", y = NULL), "hallmark_associations", 12, 14)
tiles <- as.data.frame(as.table(r))
names(tiles) <- c("x", "y", "r")
tiles$x <- factor(label4(tiles$x), levels = label4(order))
tiles$y <- factor(label4(tiles$y), levels = rev(label4(order)))
boundaries <- which(diff(clusters) != 0) + .5
plot4(ggplot(tiles, aes(x, y, fill = r)) + geom_tile() +
  geom_vline(xintercept = boundaries, linewidth = .2) +
  geom_hline(yintercept = length(order) + 1 - boundaries, linewidth = .2) +
  scale_fill_gradient2(low = "#A04B3C", mid = "white", high = "#176D75", limits = c(-1, 1)) +
  coord_equal() + theme_minimal(8) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), panel.grid = element_blank()) +
  labs(x = NULL, y = NULL, fill = "Pearson r"), "hallmark_residual_clusters", 12, 12)
plot4(ggplot(comparison, aes(beta_D1C2, beta_residual)) + geom_abline(colour = "grey55") +
  geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) +
  geom_point(aes(colour = gs_name %in% names(aliases)), size = 2) +
  scale_colour_manual(values = c("#176D75", "#A04B3C"), labels = c("Additional", "Frozen six")) +
  coord_equal() + theme_bw() +
  labs(x = "Baseline adjusted D1C2 log odds per SD", y = "Residual log odds per SD", colour = "Pathways"),
  "hallmark_method_comparison")
