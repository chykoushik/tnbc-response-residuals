source("R/external_helpers.R")
library(ggplot2)
file <- loc5("data/raw", "seurat_obj_lite.rds")
if (!file.exists(file)) stop("Supply the original BioKey object from https://zenodo.org/records/11400203 under its applicable data terms")
stopifnot(unname(tools::md5sum(file)) == "5f9509aa2029f747559138978b92eae9")
object <- readRDS(file)
meta <- object@meta.data
m <- SeuratObject::LayerData(object[["RNA"]], layer = "counts")
stopifnot(identical(colnames(m), rownames(meta)), !anyDuplicated(rownames(m)),
  nrow(meta) == 10000L)
meta <- meta[meta$BC_type == "TNBC" & meta$cohort == "treatment_naive", ]
m <- m[, rownames(meta)]
stopifnot(setequal(meta$timepoint, c("Pre", "On")),
  setequal(meta$cellType, c("Fibroblast", "T_cell", "Myeloid_cell")),
  all(m@x >= 0), all(m@x == round(m@x)))
meta$compartment <- ifelse(meta$cellType == "Fibroblast", "Stromal fibroblasts", "Immune subset")
patient_ids <- intersect(meta$patient_id[meta$timepoint == "Pre"], meta$patient_id[meta$timepoint == "On"])
stopifnot(length(patient_ids) == 12L)
groups <- split(seq_len(nrow(meta)), list(meta$patient_id, meta$compartment, meta$timepoint), drop = TRUE)
profiles <- do.call(rbind, lapply(names(groups), function(name) {
  i <- groups[[name]]
  data.frame(profile = name, patient_id = meta$patient_id[i[1]], compartment = meta$compartment[i[1]],
    visit = meta$timepoint[i[1]], cells = length(i))
}))
genes <- split(sets$gene_symbol, sets$axis)
coverage <- coverage56(genes, rownames(m))
save56(coverage, external_group, "independent_single_cell_gene_coverage")
stopifnot(all(coverage$eligible))
profiles$cells_in_sample_subset <- ave(profiles$cells, profiles$patient_id, profiles$visit, FUN = sum)
pre <- profiles[profiles$visit == "Pre", ]
post <- profiles[profiles$visit == "On", ]
paired <- merge(pre, post, by = c("patient_id", "compartment"), all = TRUE, suffixes = c("_pre", "_on"))
paired$evaluable <- with(paired, !is.na(cells_pre) & !is.na(cells_on) & cells_pre >= 50 & cells_on >= 50)
selected <- unique(c(paired$profile_pre[paired$evaluable], paired$profile_on[paired$evaluable]))
cells <- unlist(groups[selected], use.names = FALSE)
counts <- vapply(groups[selected], function(i) Matrix::rowSums(m[, i, drop = FALSE]), numeric(nrow(m)))
rownames(counts) <- rownames(m)
dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
pb <- scores56(logcpm, genes, coverage)
uc <- UCell::ScoreSignatures_UCell(m[, cells], features = genes, maxRank = 1500,
  ties.method = "average", missing_genes = "impute", BPPARAM = BiocParallel::SerialParam(), ncores = 1)
stopifnot(identical(rownames(uc), colnames(m)[cells]))
colnames(uc) <- sub("_UCell$", "", colnames(uc))
scores <- do.call(rbind, lapply(coverage$axis, function(a) {
  d <- paired[, c("patient_id", "compartment", "cells_pre", "cells_on",
    "cells_in_sample_subset_pre", "cells_in_sample_subset_on", "evaluable")]
  d$axis <- a
  median_uc <- vapply(groups[selected], function(i) median(uc[rownames(meta)[i], a]), numeric(1))
  d$UCell_pre <- unname(median_uc[paired$profile_pre])
  d$UCell_on <- unname(median_uc[paired$profile_on])
  d$pseudobulk_pre <- pb[match(paired$profile_pre, rownames(pb)), a]
  d$pseudobulk_on <- pb[match(paired$profile_on, rownames(pb)), a]
  d$UCell_change <- d$UCell_on - d$UCell_pre
  d$pseudobulk_change <- d$pseudobulk_on - d$pseudobulk_pre
  d$direction_agrees <- sign(d$UCell_change) == sign(d$pseudobulk_change)
  d
}))
stopifnot(all(is.finite(scores$UCell_change[scores$evaluable])),
  all(is.finite(scores$pseudobulk_change[scores$evaluable])),
  all(is.na(scores$UCell_change[!scores$evaluable])))
save56(scores, external_group, "independent_single_cell_changes", "data/processed")
agreement <- do.call(rbind, lapply(split(scores, list(scores$axis, scores$compartment)), function(d) {
  x <- d[d$evaluable, ]
  data.frame(axis = d$axis[1], compartment = d$compartment[1], paired_profiles = nrow(d),
    evaluable = nrow(x), direction_agrees = sum(x$direction_agrees),
    median_UCell_change = if (nrow(x)) median(x$UCell_change) else NA_real_,
    median_pseudobulk_change = if (nrow(x)) median(x$pseudobulk_change) else NA_real_,
    pearson = if (nrow(x) >= 3 && sd(x$UCell_change) > 0 && sd(x$pseudobulk_change) > 0)
      cor(x$UCell_change, x$pseudobulk_change) else NA_real_)
}))
save56(agreement, external_group, "independent_single_cell_scoring_agreement")
save56(agreement, external_group, "biokey_scoring_agreement", "tables")
prior <- tab("data/processed/hallmark_response/single_cell_extended_paired_changes.tsv")
prior <- prior[prior$evaluable & prior$axis %in% coverage$axis, ]
reference <- do.call(rbind, lapply(split(prior, list(prior$axis, prior$broad_compartment), drop = TRUE), function(d)
  data.frame(axis = d$axis[1], compartment = d$broad_compartment[1], evaluable = nrow(d),
    direction_agrees = sum(d$direction_agrees), median_UCell_change = median(d$UCell_change),
    median_pseudobulk_change = median(d$pseudobulk_change), cohort = "GSE263995")))
comparison <- rbind(transform(agreement[, names(reference)[-7]], cohort = "BioKey subset"), reference)
save56(comparison, external_group, "single_cell_cohort_comparison")
display <- subset(scores, evaluable)
display <- rbind(transform(display, score = UCell_change, method = "UCell"),
  transform(display, score = pseudobulk_change, method = "Pseudobulk"))
plot56(ggplot(display, aes(score, compartment, colour = patient_id)) +
  geom_vline(xintercept = 0, colour = "grey65") + geom_point(size = 2) +
  facet_wrap(~ axis + method, scales = "free_x", ncol = 3) + theme_bw(10) +
  labs(x = "Observed change from baseline", y = NULL, colour = "Patient"), external_group, "biokey_paired_changes", 11, 9)
