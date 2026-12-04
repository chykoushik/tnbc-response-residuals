source("R/hallmark_response.R")
d <- outcome4()
composition <- tab("data/processed/composition/neotrip_pair_composition_change.tsv")
composition <- composition[match(inputs$patient_id, composition$patient_id), ]
stopifnot(identical(composition$patient_id, inputs$patient_id))
delta <- composition[, paste0("delta_", parts)]
stopifnot(max(abs(as.matrix(delta) - as.matrix(inputs[, names(delta)]))) < 1e-10)
delta$delta_normal_epithelial <- -rowSums(delta)
long <- lapply(focus, function(a) {
  r <- frozen[frozen$axis == a, ]
  r <- r[match(inputs$patient_id, r$patient_id), ]
  d[[paste0("res_", a)]] <<- r$residual_z
  d[[paste0("base_", a)]] <<- z(r$baseline_score)
  data.frame(r[, c("axis", "arm", "baseline_score", "observed_delta", "expected_delta", "residual")],
    d1c2 = pairs[[paste0("d1c2_", a)]], pcr = d$pcr)
})
names(long) <- focus
measures <- c("baseline_score", "d1c2", "observed_delta", "expected_delta", "residual")
distribution <- do.call(rbind, lapply(long, function(x) {
  groups <- c(list(x), split(x, list(x$arm, x$pcr)))
  do.call(rbind, lapply(seq_along(groups), function(i) {
    g <- groups[[i]]
    do.call(rbind, lapply(measures, function(m) {
      v <- g[[m]]
      data.frame(axis = g$axis[1], arm = if (i == 1) "All" else g$arm[1],
        pcr = if (i == 1) "All" else as.character(g$pcr[1]), measure = m, n = length(v),
        mean = mean(v), sd = sd(v), median = median(v), q25 = quantile(v, .25, names = FALSE),
        q75 = quantile(v, .75, names = FALSE), positive = sum(v > 0),
        negative = sum(v < 0), zero = sum(v == 0),
        proportion_positive = mean(v > 0), proportion_negative = mean(v < 0),
        positive_residual_nonpositive_change = sum(g$residual > 0 & g$observed_delta <= 0))
    }))
  }))
}))
save4(distribution, "hypoxia_emt_apoptosis_summary")
save4(subset(distribution, measure %in% c("observed_delta", "residual")), "hypoxia_response_direction")
corr <- do.call(rbind, lapply(long, function(x) {
  do.call(rbind, lapply(names(delta), function(p) {
    a <- cor.test(x$residual, delta[[p]])
    data.frame(axis = x$axis[1], composition_change = p, n = nrow(x),
      pearson = unname(a$estimate), lower = a$conf.int[1], upper = a$conf.int[2])
  }))
}))
save4(corr, "hypoxia_composition_correlations")
pc <- prcomp(d[, paste0("res_", focus[-1])], scale. = TRUE)
orientation <- sign(pc$rotation[1, 1])
d$shared <- z(pc$x[, 1] * orientation)
common <- c("arm", comp, paste0("base_", focus))
fit_terms <- list(hypoxia_emt = focus[1:2], hypoxia_emt_apoptosis = focus,
  hypoxia_shared = c(focus[1], "shared"))
fitted <- do.call(rbind, lapply(names(fit_terms), function(name) {
  a <- fit_terms[[name]]
  term <- ifelse(a == "shared", a, paste0("res_", a))
  base <- if (name == "hypoxia_shared") common else c("arm", comp, paste0("base_", a))
  fit <- fit4(d, c(base, term))
  m <- model.matrix(fit$fit)
  do.call(rbind, lapply(seq_along(a), function(i) {
    t <- term[i]
    vif <- sum((m[, t] - mean(m[, t]))^2) / sum(qr.resid(qr(m[, colnames(m) != t]), m[, t])^2)
    data.frame(model = name, axis = a[i], source = "Hallmark response", residual_VIF = vif, effect4(fit, t))
  }))
}))
fitted$fdr_seven <- p.adjust(fitted$p, "BH")
shared <- subset(fitted, model == "hypoxia_shared")
shared$loading_EMT <- orientation * pc$rotation[1, 1]
shared$loading_apoptosis <- orientation * pc$rotation[2, 1]
shared$explained_variance <- pc$sdev[1]^2 / sum(pc$sdev^2)
shared$correlation_hypoxia_component <- cor(d$res_hypoxia_stress, d$shared)
save4(shared, "hypoxia_shared_component_analysis")
old <- tab("results/response_methods/model_associations.tsv")
old <- subset(old, model == "M1" & focal & axis %in% focus)
method_results <- data.frame(model = "Marginal", axis = old$axis, source = "Response method comparison", residual_VIF = NA_real_,
  old[, c("beta", "se", "odds_ratio")], lower = old$ci_lower, upper = old$ci_upper, p = old$p,
  n = 150L, events = 63L, converged = TRUE, rank = 10L, columns = 10L, separation = FALSE,
  condition_number = NA_real_, warnings = "", fdr_seven = NA_real_)
old <- subset(tab("results/statistical_robustness/joint_pathway_models.tsv"), model == "six_pathway" & axis %in% focus)
robustness_group <- data.frame(model = "Six pathways", axis = old$axis, source = "Joint pathway analysis",
  old[, c("residual_VIF", "beta", "se")], odds_ratio = old$OR, old[, c("lower", "upper", "p")],
  n = 150L, events = 63L, converged = old$valid, rank = old$rank, columns = old$parameters,
  separation = old$separation, condition_number = old$condition_number, warnings = "", fdr_seven = NA_real_)
joint <- rbind(method_results, robustness_group, fitted)
joint$adjustment <- ifelse(joint$source == "Joint pathway analysis",
  "Arm, matching baseline scores and composition changes",
  "Arm, matching baseline scores, baseline composition and composition changes")
save4(joint, "hypoxia_joint_models")
p <- do.call(rbind, lapply(long, function(x) do.call(rbind, lapply(measures, function(m)
  data.frame(x[, c("axis", "arm", "pcr")], measure = label4(m), value = x[[m]])))))
p$axis <- factor(p$axis, levels = focus, labels = c("Hypoxia", "EMT", "Apoptosis"))
p$arm <- factor(p$arm)
plot4(ggplot(p, aes(factor(pcr), value, fill = arm)) + geom_boxplot(outlier.size = .5) +
  facet_grid(measure ~ axis, scales = "free_y") + scale_fill_manual(values = c("#176D75", "#B66A53")) +
  theme_bw() + labs(x = "pCR status", y = "Pathway score", fill = "Treatment"), "response_distributions", 9, 10)
show <- subset(joint, axis == "hypoxia_stress")
show$model <- factor(show$model, levels = rev(show$model),
  labels = rev(c("Marginal", "Six pathway model", "With EMT", "With EMT and apoptosis", "With EMT and apoptosis PC1")))
plot4(ggplot(show, aes(odds_ratio, model)) + geom_vline(xintercept = 1, colour = "grey65") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#176D75") + scale_x_log10() +
  theme_bw() + labs(x = "Hypoxia odds ratio per SD (95% CI)", y = NULL), "hypoxia_adjustment")
source("R/compartment_helpers.R")
library(InstaPrism)
fit <- readRDS("data/processed/composition/neotrip_instaprism_result.rds")
recovered <- recover2(fit)
fraction <- fractions2(fit)
colnames(fraction) <- colnames(fit@initial.scaler)
paired <- tab("metadata/neotrip_pair_manifest_v1.tsv")
paired <- paired[match(inputs$patient_id, paired$patient_id), ]
b <- paired$baseline_sample_id
f <- paired$d1c2_sample_id
genes <- split(sets$gene_symbol, sets$axis)[focus[1:2]]
summary <- patient <- list()
for (type in names(recovered)[1:3]) {
  m <- recovered[[type]]
  matched <- lengths(lapply(genes, intersect, y = rownames(m)))
  coverage <- matched / lengths(genes)
  represented <- fraction[type, b] >= spec4$compartments$minimum_fraction_at_both_visits &
    fraction[type, f] >= spec4$compartments$minimum_fraction_at_both_visits
  qualified <- matched >= 20 & coverage >= .8
  if (any(qualified)) {
    sc <- scores2(m[, c(b, f), drop = FALSE], genes[qualified])
    for (a in names(genes)[qualified]) {
      change <- sc[f, a] - sc[b, a]
      patient[[paste(type, a)]] <- data.frame(patient_id = inputs$patient_id, compartment = type,
        axis = a, fraction_baseline = fraction[type, b], fraction_D1C2 = fraction[type, f],
        represented, baseline = sc[b, a], D1C2 = sc[f, a], change,
        bulk_change = pairs[[paste0("delta_", a)]])
    }
  }
  for (a in names(genes)) {
    p <- patient[[paste(type, a)]]
    p <- p[represented, ]
    sufficient <- nrow(as.data.frame(p)) >= 3
    summary[[paste(type, a)]] <- data.frame(compartment = type, axis = a, matched_genes = matched[a],
      coverage = coverage[a], n = sum(represented), excluded_low_fraction = sum(!represented),
      baseline_mean = if (sufficient) mean(p$baseline) else NA_real_,
      D1C2_mean = if (sufficient) mean(p$D1C2) else NA_real_,
      change_mean = if (sufficient) mean(p$change) else NA_real_,
      change_sd = if (sufficient) sd(p$change) else NA_real_,
      change_median = if (sufficient) median(p$change) else NA_real_,
      bulk_change_pearson = if (sufficient) cor(p$change, p$bulk_change) else NA_real_,
      status = if (sufficient) "Model estimated" else "Insufficient coverage or paired representation")
  }
}
save4(do.call(rbind, summary), "hypoxia_emt_compartment_summary")
if (length(patient)) save4(do.call(rbind, patient), "hypoxia_emt_compartment_paired_changes", "data/processed")
