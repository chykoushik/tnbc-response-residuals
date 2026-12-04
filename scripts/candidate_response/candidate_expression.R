if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
read <- function(file) read.delim(file, check.names = FALSE)
out <- "results/candidate_response"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, name) write.table(x, file.path(out, paste0("candidate_", name, ".tsv")),
  sep = "\t", row.names = FALSE, quote = FALSE, na = "")
spec <- yaml::read_yaml("metadata/candidate_response/candidate_expression_spec_v1.yml")
programs <- spec$programs
genes <- unlist(programs, use.names = FALSE)
stopifnot(length(genes) == 22, !anyDuplicated(genes))
p <- read("metadata/neotrip_pair_manifest_v1.tsv")
p <- p[p$paired, c("patient_id", "arm", "baseline_sample_id", "d1c2_sample_id")]
identity <- read("metadata/neotrip_sample_manifest_v1.tsv")
stopifnot(nrow(p) == 150, nrow(identity) == 401, length(unique(identity$patient_id)) == 251,
  sum(p$arm == "CT") == 79, sum(p$arm == "CT/A") == 71, !anyDuplicated(p$patient_id))
raw <- read.delim(gzfile("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"),
  check.names = FALSE, quote = "", comment.char = "", colClasses = c(rep("character", 3), rep("numeric", 401)))
m <- as.matrix(raw[, -(1:3)])
rownames(m) <- raw$HGNC_approved_symbol
stopifnot(nrow(m) == 23890, all(is.finite(m)), !anyDuplicated(rownames(m)),
  !anyDuplicated(raw$HGNC_id), identical(colnames(m), identity$geo_library_name))
b <- p$baseline_sample_id
d <- p$d1c2_sample_id
coverage <- do.call(rbind, lapply(genes, function(g) {
  j <- which(rownames(m) == g)
  x <- if (length(j) == 1) m[j, b] else rep(NA_real_, length(b))
  y <- if (length(j) == 1) m[j, d] else rep(NA_real_, length(d))
  eligible <- all(is.finite(c(x, y))) && sd(x) > spec$variability_tolerance
  data.frame(gene = g, hgnc_id = paste(raw$HGNC_id[j], collapse = ","), entrez_id = paste(raw$entrez_gene_id[j], collapse = ","),
    present = length(j) > 0, mappings = length(j), duplicate_mapping = length(j) > 1,
    baseline_n = sum(is.finite(x)), d1c2_n = sum(is.finite(y)), pairs = sum(is.finite(x) & is.finite(y)),
    missing = sum(!is.finite(c(x, y))), zero = sum(c(x,y) == 0, na.rm = TRUE),
    negative = sum(c(x,y) < 0, na.rm = TRUE), near_constant = if (all(is.finite(x))) sd(x) <= spec$variability_tolerance else NA,
    baseline_d1c2_r = if (eligible && sd(y) > 0) cor(x,y) else NA, eligible = eligible,
    reason = if (eligible) "Eligible" else if (!length(j)) "Absent approved symbol" else if (length(j)>1) "Ambiguous mapping" else if (!all(is.finite(c(x,y)))) "Incomplete pairs" else "Low baseline variability")
}))
save_table(coverage, "gene_coverage")
gene_set <- coverage$gene[coverage$eligible]
members <- lapply(programs, intersect, y = gene_set)
eligible <- lengths(members) >= unlist(spec$minimum_genes)
save_table(data.frame(program = names(members), intended = lengths(programs), included = lengths(members),
  genes = vapply(members, paste, "", collapse = ","), incomplete = lengths(members) < lengths(programs),
  eligible = eligible, excluded = vapply(names(programs), function(n) paste(setdiff(programs[[n]], members[[n]]), collapse = ","), "")),
  "program_eligibility")
members <- members[eligible]
scores <- list()
ranks <- singscore::rankGenes(m, tiesMethod = "min")
score <- function(g) {
  z <- singscore::simpleScore(ranks, upSet = g, centerScore = TRUE, knownDirection = TRUE)
  stopifnot(identical(rownames(z), colnames(m)), all(is.finite(z$TotalScore)))
  setNames(z$TotalScore, rownames(z))
}
summary_one <- function(x) c(n = sum(is.finite(x)), min = min(x), max = max(x), median = median(x),
  iqr = IQR(x), sd = sd(x), distinct = length(unique(x)), zero = sum(x == 0), negative = sum(x < 0))
summaries <- function(mat) do.call(rbind, lapply(rownames(mat), function(g)
  do.call(rbind, lapply(list(baseline = b, d1c2 = d), function(ids) data.frame(target = g,
    visit = if (identical(ids, b)) "Baseline" else "D1C2", as.list(summary_one(mat[g, ids])))))))
paired <- function(x, y) {
  z <- y - x
  t <- t.test(z)
  data.frame(mean = mean(z), median = median(z), sd = sd(z), iqr = IQR(z), up = sum(z > 0),
    down = sum(z < 0), unchanged = sum(z == 0), low = t$conf.int[1], high = t$conf.int[2],
    p = t$p.value, wilcoxon_p = wilcox.test(z, exact = FALSE)$p.value)
}
changes <- function(mat, family_size=nrow(mat)) {
  tab <- do.call(rbind, lapply(rownames(mat), function(g) data.frame(target = g, paired(mat[g,b], mat[g,d]))))
  tab$q <- p.adjust(tab$p, "BH", n=family_size)
  tab$wilcoxon_q <- p.adjust(tab$wilcoxon_p, "BH", n=family_size)
  tab
}
gene_mat <- m[gene_set, , drop = FALSE]
save_table(summaries(gene_mat), "gene_expression_summary")
save_table(changes(gene_mat, length(genes)), "gene_paired_changes")
primary <- do.call(rbind, lapply(members, score))
secondary <- do.call(rbind, lapply(members, function(g) {
  x <- m[g, , drop = FALSE]
  colMeans(sweep(sweep(x, 1, rowMeans(x[,b,drop=FALSE]), "-"), 1, apply(x[,b,drop=FALSE],1,sd), "/"))
}))
save_table(rbind(data.frame(method = "rank", summaries(primary)), data.frame(method = "baseline_z", summaries(secondary))), "program_score_summary")
save_table(rbind(data.frame(method = "rank", changes(primary)), data.frame(method = "baseline_z", changes(secondary))), "program_paired_changes")
correlations <- function(mat) do.call(rbind, lapply(c("baseline", "d1c2", "change"), function(v) {
  x <- switch(v, baseline = mat[,b,drop=FALSE], d1c2 = mat[,d,drop=FALSE], change = mat[,d,drop=FALSE] - mat[,b,drop=FALSE])
  do.call(rbind, lapply(c("pearson", "spearman"), function(method) {
    t <- as.data.frame(as.table(cor(t(x), method = method)), stringsAsFactors = FALSE)
    data.frame(visit = v, method = method, target = t$Var1, comparison = t$Var2, correlation = t$Freq)
  }))
}))
save_table(correlations(gene_mat), "gene_correlations")
save_table(correlations(primary), "program_correlations")
loo <- list()
agreement <- function(x, y) {
  dx <- x[d] - x[b]
  dy <- y[d] - y[b]
  data.frame(baseline_r = cor(x[b], y[b]), d1c2_r = cor(x[d], y[d]), change_r = cor(dx, dy),
    baseline_rank_r = cor(x[b], y[b], method = "spearman"), d1c2_rank_r = cor(x[d], y[d], method = "spearman"),
    change_rank_r = cor(dx, dy, method = "spearman"), direction_agreement = mean(sign(dx) == sign(dy)),
    change_sd_difference = sd(dy) - sd(dx))
}
save_table(do.call(rbind, lapply(names(members), function(n)
  data.frame(program = n, agreement(primary[n,], secondary[n,])))), "scoring_agreement")
stability <- do.call(rbind, lapply(names(members), function(n) do.call(rbind, lapply(members[[n]], function(g) {
  loo[[paste(n,g,sep="__")]] <<- score(setdiff(members[[n]],g))
  data.frame(program = n, omitted = g, remaining = length(members[[n]]) - 1L,
    agreement(primary[n,], loo[[paste(n,g,sep="__")]]))
}))))
save_table(stability, "leave_one_gene_out_stability")
dir.create("data/processed/candidate_response", showWarnings = FALSE)
saveRDS(list(pairs=p, genes=gene_mat, primary=primary, secondary=secondary, loo=loo, membership=members),
  "data/processed/candidate_response/candidate_scores.rds")
