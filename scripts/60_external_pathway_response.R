source("R/external_helpers.R")
library(ggplot2)
external <- readRDS(loc5("data/processed", file.path("checkpoints", "GSE122630_prepared.rds")))
m <- external$expression
gene_ids <- split(sets$ensembl_gene, sets$axis)
stopifnot(all(lengths(gene_ids) == lengths(lapply(gene_ids, unique))), all(nzchar(sets$ensembl_gene)))
coverage <- coverage56(gene_ids, rownames(m))
coverage$accession <- "GSE122630"

native <- scores56(m, gene_ids, coverage)
info <- external$info
b <- info[info$visit == "T1", ]
paired <- do.call(rbind, lapply(c("T2", "T3", "T4"), function(v) {
  f <- info[info$visit == v, ]
  p <- merge(b, f, by = "patient_id", suffixes = c("_baseline", "_followup"))
  do.call(rbind, lapply(colnames(native), function(a) data.frame(patient_id = p$patient_id,
    baseline_sample = p$accession_baseline, followup_sample = p$accession_followup, visit = v,
    axis = a, baseline = native[p$sample_id_baseline, a], followup = native[p$sample_id_followup, a],
    change = native[p$sample_id_followup, a] - native[p$sample_id_baseline, a])))
}))
save56(paired, external_group, "external_paired_pathway_changes", "data/processed")
neo <- tab("data/processed/pathways/neotrip_confirmatory_pair_scores_v1.tsv")
summary <- do.call(rbind, lapply(colnames(native), function(a) {
  p <- paired[paired$axis == a & paired$visit == "T2", ]
  n <- neo[[paste0("delta_", a)]]
  data.frame(axis = a, external_n = nrow(p), external_mean = mean(p$change),
    external_sd = sd(p$change), external_positive = sum(p$change > 0),
    NeoTRIP_n = length(n), NeoTRIP_mean = mean(n), NeoTRIP_sd = sd(n), NeoTRIP_positive = sum(n > 0),
    comparison = "Descriptive native assay ranks with unequal gene universes")
}))
hgnc <- read.delim(loc5("data/raw", "hgnc_complete_set.txt"), check.names = FALSE, colClasses = "character")
approved <- hgnc[hgnc$status == "Approved" & !is.na(hgnc$ensembl_gene_id) & nzchar(hgnc$ensembl_gene_id), ]
ambiguous <- duplicated(approved$ensembl_gene_id) | duplicated(approved$ensembl_gene_id, fromLast = TRUE)
approved <- approved[!ambiguous, ]
raw <- tab("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz")
pairs <- tab("metadata/neotrip_pair_manifest_v1.tsv")
pairs <- pairs[match(neo$patient_id, pairs$patient_id), ]
stopifnot(identical(neo$patient_id, pairs$patient_id))
map <- approved[match(raw$HGNC_id, approved$hgnc_id), "ensembl_gene_id"]
stopifnot(!anyDuplicated(map[!is.na(map)]))
common <- intersect(rownames(m), map)
cc <- coverage56(gene_ids, common)
cc$accession <- "Shared GSE122630 and NeoTRIP rank universe"
coverage$missing_symbols <- vapply(coverage$axis, function(a) {
  ss <- sets[sets$axis == a, ]
  paste(ss$gene_symbol[!ss$ensembl_gene %in% rownames(m)], collapse = ",")
}, "")
cc$missing_symbols <- vapply(cc$axis, function(a) {
  ss <- sets[sets$axis == a, ]
  paste(ss$gene_symbol[!ss$ensembl_gene %in% common], collapse = ",")
}, "")
save56(rbind(coverage, cc), external_group, "external_gene_coverage")
target <- c(pairs$baseline_sample_id, pairs$d1c2_sample_id)
nm <- as.matrix(raw[match(common, map), target])
rownames(nm) <- common
stopifnot(all(is.finite(nm)))
ep <- merge(b, info[info$visit == "T2", ], by = "patient_id", suffixes = c("_baseline", "_followup"))
es <- scores56(m[common, c(ep$sample_id_baseline, ep$sample_id_followup)], gene_ids, cc)
ns <- scores56(nm, gene_ids, cc)
shared_summary <- do.call(rbind, lapply(colnames(es), function(a) {
  e <- es[ep$sample_id_followup, a] - es[ep$sample_id_baseline, a]
  n <- ns[pairs$d1c2_sample_id, a] - ns[pairs$baseline_sample_id, a]
  data.frame(axis = a, external_n = length(e), external_mean = mean(e), external_sd = sd(e),
    external_positive = sum(e > 0), NeoTRIP_n = length(n), NeoTRIP_mean = mean(n),
    NeoTRIP_sd = sd(n), NeoTRIP_positive = sum(n > 0),
    comparison = paste("Shared HGNC mapped rank universe of", length(common), "genes"))
}))
summary <- rbind(summary, shared_summary)
save56(summary, external_group, "external_neotrip_comparison")
save56(summary, external_group, "early_change_comparison", "tables")
plot56(ggplot(paired, aes(visit, change)) + geom_hline(yintercept = 0, colour = "grey65") +
  geom_point(position = position_jitter(width = .11, height = 0, seed = 25), colour = "#176D75") +
  facet_wrap(~ axis, scales = "free_y") + theme_bw() +
  labs(x = "Follow up visit", y = "Observed change from baseline"), external_group, "external_patient_changes", 9, 6)
