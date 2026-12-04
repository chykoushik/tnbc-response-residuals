source("R/hallmark_response.R")
stopifnot(requireNamespace("SingleCellExperiment", quietly = TRUE))
keys <- c("patient_id", "broad_compartment", "axis")
summary <- tab("data/processed/single_cell/GSE263995_compartment_summary.tsv")
pb <- tab("data/processed/single_cell/GSE263995_pseudobulk_scores.tsv")
cells <- tab("data/processed/single_cell/GSE263995_ucell_scores.tsv.gz")
profiles <- readRDS("models/stage09/pseudobulk_profiles.rds")$logCPM
membership <- tab(loc("metadata", "hallmark_gene_sets_v1.tsv"))
genes <- lapply(split(membership$gene_symbol, membership$gs_name), unique)
clusters <- result("hallmark_pathway_clusters")
correlations <- result("hallmark_residual_correlations")
rownames(correlations) <- correlations$gs_name
focus_names <- names(aliases)[aliases %in% c(focus, "immune_interferon")]
focus_clusters <- clusters$cluster[match(focus_names, clusters$gs_name)]
manifest <- tab("metadata/single_cell/GSE263995_tumor_manifest.tsv")
available <- lapply(manifest$GSM, function(gsm) {
  sce <- readRDS(file.path("models/stage09", paste0(gsm, "_annotated.rds")))
  rownames(sce)
})
universe <- Reduce(intersect, c(available, list(rownames(profiles))))
stopifnot(length(universe) > 0L)
representatives <- list()
for (k in unique(focus_clusters)) {
  targets <- focus_names[focus_clusters == k]
  candidates <- setdiff(clusters$gs_name[clusters$cluster == k], names(aliases))
  if (!length(candidates)) next
  count <- lengths(lapply(genes[candidates], intersect, y = universe))
  coverage <- count / lengths(genes[candidates])
  eligible <- count >= 20 & coverage >= .8
  if (!any(eligible)) next
  similarity <- apply(correlations[candidates, targets, drop = FALSE], 1, max)
  best <- order(!eligible, -coverage, -similarity, candidates)[1]
  representatives[[as.character(k)]] <- data.frame(cluster = k, gs_name = candidates[best],
    matched_genes = count[best], coverage = coverage[best], max_focus_pearson = similarity[best])
}
keep <- c(focus, "immune_interferon")
summary <- summary[summary$axis %in% keep, ]
pb <- pb[pb$axis %in% keep, ]
counts <- unique(summary[, c(keys[1:2], "timepoint", "cell_count")])
for (i in seq_len(nrow(counts))) {
  row <- counts[i, ]
  take <- cells$patient_id == row$patient_id & cells$timepoint == row$timepoint &
    cells$broad_compartment == row$broad_compartment
  stopifnot(sum(take) == row$cell_count)
  check <- summary[summary$patient_id == row$patient_id & summary$timepoint == row$timepoint &
    summary$broad_compartment == row$broad_compartment, ]
  stopifnot(max(abs(vapply(cells[take, check$axis, drop = FALSE], median, numeric(1)) - check$median_UCell)) < 1e-10)
}
if (length(representatives)) {
  selected <- do.call(rbind, representatives)
  save4(selected, "single_cell_cluster_representatives")
  g <- genes[selected$gs_name]
  for (i in seq_len(nrow(manifest))) {
    info <- manifest[i, ]
    sce <- readRDS(file.path("models/stage09", paste0(info$GSM, "_annotated.rds")))
    score <- UCell::ScoreSignatures_UCell(SummarizedExperiment::assay(sce, "logcounts"),
      features = g, maxRank = 1500, ties.method = "average", missing_genes = "impute",
      BPPARAM = BiocParallel::SerialParam(), ncores = 1)
    stopifnot(identical(rownames(score), colnames(sce)))
    colnames(score) <- sub("_UCell$", "", colnames(score))
    for (compartment in unique(sce$broad_compartment)) {
      x <- score[sce$broad_compartment == compartment, , drop = FALSE]
      summary <- rbind(summary, data.frame(patient_id = info$patient_id, timepoint = info$timepoint,
        broad_compartment = compartment, axis = colnames(x), cell_count = nrow(x),
        median_UCell = apply(x, 2, median), mean_UCell = colMeans(x), IQR = apply(x, 2, IQR),
        status = if (nrow(x) >= 50) "EVALUABLE" else "LOW_CELL_COUNT"))
    }
  }
  ranks <- singscore::rankGenes(profiles)
  profile_info <- unique(pb[, setdiff(names(pb), c("axis", "singscore"))])
  profile_info <- profile_info[match(colnames(profiles), profile_info$profile_id), ]
  stopifnot(identical(profile_info$profile_id, colnames(profiles)))
  for (name in names(g)) {
    score <- singscore::simpleScore(ranks, upSet = g[[name]], centerScore = TRUE, knownDirection = TRUE)
    stopifnot(identical(rownames(score), profile_info$profile_id))
    pb <- rbind(pb, data.frame(profile_info, axis = name, singscore = score$TotalScore))
  }
}
time_keys <- c(keys, "timepoint")
detail <- merge(summary, pb[, c(time_keys, "singscore")], by = time_keys, all.x = TRUE)
detail$sample_cells <- vapply(seq_len(nrow(detail)), function(i)
  sum(cells$patient_id == detail$patient_id[i] & cells$timepoint == detail$timepoint[i]), integer(1))
detail$cell_fraction <- detail$cell_count / detail$sample_cells
paired <- merge(subset(detail, timepoint == "Pre"), subset(detail, timepoint == "Post"),
  by = keys, all = TRUE, suffixes = c("_pre", "_post"))
paired$evaluable <- with(paired, !is.na(cell_count_pre) & !is.na(cell_count_post) &
  cell_count_pre >= 50 & cell_count_post >= 50)
paired$UCell_change <- with(paired, ifelse(evaluable, median_UCell_post - median_UCell_pre, NA_real_))
paired$pseudobulk_change <- with(paired, ifelse(evaluable, singscore_post - singscore_pre, NA_real_))
paired$cell_fraction_change <- with(paired, cell_fraction_post - cell_fraction_pre)
paired$direction_agrees <- with(paired, sign(UCell_change) == sign(pseudobulk_change))
prior <- tab("data/processed/compartment_expression/single_cell_paired_changes.tsv")
check <- merge(prior, paired, by = keys, suffixes = c("_compartment", "_hallmark"))
stopifnot(nrow(check) == nrow(prior), identical(check$evaluable_compartment, check$evaluable_hallmark),
  max(abs(check$UCell_change_compartment - check$UCell_change_hallmark), na.rm = TRUE) < 1e-10,
  max(abs(check$pseudobulk_change_compartment - check$pseudobulk_change_hallmark), na.rm = TRUE) < 1e-10)
save4(paired[, c(keys, "cell_count_pre", "cell_count_post", "cell_fraction_pre", "cell_fraction_post",
  "cell_fraction_change", "median_UCell_pre", "median_UCell_post", "singscore_pre", "singscore_post",
  "evaluable", "UCell_change", "pseudobulk_change", "direction_agrees")], "single_cell_extended_paired_changes", "data/processed")
agreement <- do.call(rbind, lapply(split(paired, list(paired$axis, paired$broad_compartment), drop = TRUE), function(x) {
  available <- !is.na(x$direction_agrees)
  n <- sum(available)
  data.frame(axis = x$axis[1], broad_compartment = x$broad_compartment[1], paired_profiles = nrow(x),
    evaluable_both = n, direction_agreements = sum(x$direction_agrees, na.rm = TRUE),
    pearson = if (n >= 3 && sd(x$UCell_change[available]) > 0 && sd(x$pseudobulk_change[available]) > 0)
      cor(x$UCell_change[available], x$pseudobulk_change[available]) else NA_real_)
}))
save4(agreement, "single_cell_extended_scoring_agreement")
stage9 <- tab("results/stage09_final/pathway_compartment_interpretation.tsv")
interpretation <- merge(agreement, stage9[, c("axis", "broad_compartment", "interpretation")],
  by = c("axis", "broad_compartment"), all.x = TRUE)
names(interpretation)[names(interpretation) == "interpretation"] <- "stage09_score_enrichment_context"
interpretation$paired_change_context <- ifelse(interpretation$evaluable_both == 0,
  "No pairs meeting cell count minimum", ifelse(interpretation$evaluable_both < 2,
    "One evaluable patient", "Descriptive patient changes"))
save4(interpretation, "single_cell_compartment_interpretation")
show <- subset(paired, evaluable)
show <- rbind(data.frame(show[, keys], method = "UCell", change = show$UCell_change),
  data.frame(show[, keys], method = "Pseudobulk", change = show$pseudobulk_change))
show$axis <- label4(show$axis)
plot4(ggplot(show, aes(change, broad_compartment, colour = patient_id)) +
  geom_vline(xintercept = 0, colour = "grey65") + geom_point(size = 2.4, alpha = .85) +
  facet_wrap(~ axis + method, scales = "free_x", ncol = 4) + theme_bw(10) +
  labs(x = "Paired score change", y = NULL, colour = "Patient"), "single_cell_paired_changes", 13, 9)
