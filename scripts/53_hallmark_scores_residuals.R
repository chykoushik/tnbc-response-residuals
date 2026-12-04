source("R/hallmark_response.R")
s <- read_spec04()
stopifnot(as.character(packageVersion("glmnet")) == s$glmnet_version,
  as.character(BiocManager::version()) == "3.22")
cache <- spec4$hallmark$cache
if (!file.exists(cache))
  stop("Supply the MSigDB 2026.1.Hs human Hallmark cache at ",cache,
    " using the original MSigDB release and applicable terms")
h <- readRDS(cache)
stopifnot(all(h$db_version == spec4$hallmark$release), all(h$gs_collection == "H"))
membership <- unique(data.frame(gs_name = h$gs_name, gene_symbol = h$db_gene_symbol,
  entrez_gene = h$db_ncbi_gene, ensembl_gene = h$db_ensembl_gene, db_version = h$db_version))
membership <- membership[order(membership$gs_name, membership$gene_symbol), ]
genes <- lapply(split(membership$gene_symbol, membership$gs_name), unique)
stopifnot(length(genes) == 50L)
for (name in names(aliases)) stopifnot(setequal(genes[[name]], sets$gene_symbol[sets$gs_name == name]))
save4(membership, "hallmark_gene_sets_v1", "metadata")
manifest <- tab("metadata/neotrip_sample_manifest_v1.tsv")
paired <- tab("metadata/neotrip_pair_manifest_v1.tsv")
paired <- paired[match(inputs$patient_id, paired$patient_id), ]
stopifnot(identical(paired$patient_id, inputs$patient_id), identical(paired$arm, inputs$arm))
raw <- tab("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz")
symbols <- raw$HGNC_approved_symbol
m <- as.matrix(raw[, -(1:3)])
rownames(m) <- symbols
stopifnot(nrow(m) == 23890, ncol(m) == 401, !anyDuplicated(symbols),
  !any(missing_value(symbols)), identical(colnames(m), manifest$geo_library_name), all(is.finite(m)))
matched <- lapply(genes, intersect, y = symbols)
coverage <- data.frame(gs_name = names(genes), original_genes = lengths(genes), matched_genes = lengths(matched))
coverage$coverage_pct <- 100 * coverage$matched_genes / coverage$original_genes
coverage$eligible <- coverage$matched_genes >= spec4$hallmark$minimum_matched &
  coverage$coverage_pct >= 100 * spec4$hallmark$minimum_fraction
coverage$exclusion_reason <- ifelse(coverage$eligible, "", "Below 20 matched genes or 80 percent coverage")
save4(coverage, "hallmark_gene_coverage")
ranks <- singscore::rankGenes(m, tiesMethod = "min")
stopifnot(identical(dimnames(ranks), dimnames(m)))
check_samples <- unique(c(paired$baseline_sample_id[c(1, 150)], paired$d1c2_sample_id[c(1, 150)]))
check_ranks <- apply(m[, check_samples], 2, rank, ties.method = "min")
stopifnot(all(check_ranks == ranks[, check_samples]))
outer <- tab(stage04_outer)
inner <- tab(stage04_inner)
outer <- outer[match(inputs$patient_id, outer$patient_id), ]
stopifnot(identical(outer$patient_id, inputs$patient_id), identical(outer$arm, inputs$arm))
design <- design04(inputs, s)
scores <- agreement <- list()
for (name in coverage$gs_name[coverage$eligible]) {
  sc <- singscore::simpleScore(ranks, upSet = matched[[name]], centerScore = TRUE, knownDirection = TRUE)
  stopifnot(identical(rownames(sc), colnames(m)))
  n_genes <- length(matched[[name]])
  check_score <- (colMeans(check_ranks[matched[[name]], , drop = FALSE]) - (n_genes + 1) / 2) /
    (nrow(m) - n_genes) - .5
  stopifnot(max(abs(sc[check_samples, "TotalScore"] - check_score)) < 1e-10)
  b <- sc[paired$baseline_sample_id, "TotalScore"]
  f <- sc[paired$d1c2_sample_id, "TotalScore"]
  delta <- f - b
  axis <- unname(aliases[name])
  if (!is.na(axis)) {
    old <- frozen[frozen$axis == axis, ]
    old <- old[match(pairs$patient_id, old$patient_id), ]
    stopifnot(identical(old$patient_id, inputs$patient_id), identical(old$outer_fold, outer$outer_fold))
    agreement[[name]] <- data.frame(gs_name = name, axis, n = length(b),
      baseline_error = max(abs(b - old$baseline_score)),
      d1c2_error = max(abs(f - pairs[[paste0("d1c2_", axis)]])),
      change_error = max(abs(delta - old$observed_delta)))
    stopifnot(all(agreement[[name]][4:6] <= spec4$hallmark$frozen_score_tolerance))
    b <- old$baseline_score
    f <- pairs[[paste0("d1c2_", axis)]]
    delta <- old$observed_delta
    expected <- old$expected_delta
    residual <- old$residual
    residual_z <- old$residual_z
  } else {
    x <- cbind(design, target_baseline = b)
    expected <- rep(NA_real_, nrow(x))
    for (k in seq_len(s$outer_folds)) {
      test <- outer$outer_fold == k
      fold <- inner[inner$outer_fold == k, ]
      fold <- fold[match(inputs$patient_id[!test], fold$patient_id), ]
      stopifnot(identical(fold$patient_id, inputs$patient_id[!test]),
        setequal(fold$inner_fold, seq_len(s$inner_folds)))
      fit <- glmnet::cv.glmnet(x[!test, ], delta[!test], family = s$model_family,
        alpha = s$alpha, intercept = s$intercept, standardize = s$standardize,
        type.measure = s$type_measure, nlambda = s$nlambda, lambda.min.ratio = s$lambda_min_ratio,
        nfolds = s$inner_folds, foldid = fold$inner_fold, grouped = s$cv_grouped,
        alignment = s$cv_alignment, parallel = s$cv_parallel)
      stopifnot(fit$glmnet.fit$jerr == 0L, is.finite(fit$lambda.1se))
      expected[test] <- as.numeric(predict(fit, x[test, ], s = s$lambda_rule))
    }
    residual <- delta - expected
    residual_z <- z(residual)
  }
  stopifnot(all(is.finite(residual_z)), max(abs(delta - expected - residual)) < 1e-10)
  scores[[name]] <- data.frame(patient_id = inputs$patient_id, arm = inputs$arm, outer_fold = outer$outer_fold,
    gs_name = name, baseline = b, d1c2 = f, observed_delta = delta, expected_delta = expected,
    residual, residual_z)
}
stopifnot(length(agreement) == 6L)
save4(do.call(rbind, agreement), "hallmark_frozen_score_agreement")
con <- gzfile(loc("data/processed", "checkpoints", "hallmark_patient_scores_residuals.tsv.gz"), "wt")
tryCatch(write_tsv(do.call(rbind, scores), con), finally = close(con))
performance <- lapply(scores, function(d) data.frame(gs_name = d$gs_name[1], n = nrow(d),
  observed_mean = mean(d$observed_delta), expected_mean = mean(d$expected_delta),
  residual_mean = mean(d$residual), residual_sd = sd(d$residual),
  oof_RMSE = sqrt(mean(d$residual^2)),
  oof_R2 = 1 - sum(d$residual^2) / sum((d$observed_delta - mean(d$observed_delta))^2),
  residual_source = ifelse(d$gs_name[1] %in% names(aliases), "Frozen", "Hallmark response")))
save4(do.call(rbind, performance), "hallmark_expected_response_performance")
