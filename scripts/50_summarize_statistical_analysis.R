source("R/statistical_helpers.R")
read3 <- function(n) read.delim(file.path(out3, paste0(n, ".tsv")))
p3 <- function(directory, ...) file.path(directory, robustness_group, ...)
for (d in c("tables", "figures")) dir.create(p3(d), showWarnings = FALSE)
frozen <- lapply(c("metadata/outcome/stage05_primary_spec_v2.yml", "metadata/sensitivity/stage06_spec_v1.yml",
  "metadata/final_gate/analysis_scope_freeze_v1.yml", "metadata/final_gate/final_analysis_freeze_v1.yml"),
  function(p) yaml::read_yaml(path(p)))
primary <- read.delim(path("results/stage05_primary/primary_residual_associations_v2.tsv"))
gate <- read.delim(path("results/stage06_robustness/stage06_eligibility.tsv"))
null <- read3("parametric_bootstrap_null_results")
joint_null <- read3("joint_familywise_null_results")
pipeline <- read3("pipeline_bootstrap_confidence_intervals")
gate <- merge(primary[, c("axis", "odds_ratio", "ci95_lower", "ci95_upper", "p_bonferroni")],
  gate[, c("axis", "primary_direction_gate", "primary_effect_size_gate", "primary_multiplicity_gate",
    "sensitivity_4_of_5_gate", "permutation_gate", "influence_gate", "full_transportability_eligible", "classification")],
  by = "axis")
stage5 <- subset(null, adjustment == "Stage 5 v2")
stage5 <- stage5[match(gate$axis, stage5$axis), ]
gate$revised_bootstrap_p <- stage5$p_two_sided
gate$revised_bootstrap_adjusted_p <- stage5$p_two_sided_bonferroni
gate$revised_directional_adjusted_p <- stage5$p_directional_bonferroni
gate$revised_joint_max_p <- subset(joint_null, adjustment == "Stage 5 v2")$p_two_sided[
  match(gate$axis, subset(joint_null, adjustment == "Stage 5 v2")$axis)]
b <- pipeline[match(gate$axis, pipeline$axis), ]
gate$revised_lower_OR <- b$percentile_lower_OR
gate$revised_upper_OR <- b$percentile_upper_OR
gate$original_transportability <- frozen[[4]]$external_transportability
gate$revised_status <- "Post hoc evidence assessment with original decisions retained"
save3(gate, "original_revised_gate_comparison")
dep <- read3("residual_pearson_correlations")
joint <- read3("joint_pathway_models")
overlap <- read3("pathway_gene_overlap")
cohort <- read3("included_excluded_cohort_comparison")
power <- read3("analytical_power")
sim <- read3("simulation_power")
mde <- read3("minimum_detectable_effects")
failure <- read3("bootstrap_failure_summary")
batch <- read3("batch_timepoint_assessment")
shared <- read3("shared_gene_exclusion_sensitivity")
pca <- read3("pca_explained_variance")
write_tsv(gate, p3("tables", "Table1_original_and_revised_evidence.tsv"))
write_tsv(merge(power, sim[, c("axis", "OR", "alpha", "power", "MCSE")],
  by = c("axis", "OR", "alpha"), suffixes = c("_analytical", "_simulation")),
  p3("tables", "Table2_power.tsv"))
write_tsv(pipeline, p3("tables", "Table3_pipeline_intervals.tsv"))
write_tsv(joint, p3("tables", "Table4_joint_models.tsv"))
write_tsv(cohort, p3("tables", "Table5_cohort_comparison.tsv"))
figure <- function(name, draw, width = 10, height = 7) {
  pdf(p3("figures", paste0(name, ".pdf")), width = width, height = height, useDingbats = FALSE)
  tryCatch(draw(), finally = dev.off())
}
forest <- function(low, up, point, labels, color, row, limits, panel = TRUE) {
  if (panel) {
    plot(point, row, type = "n", xlim = limits, ylim = c(.5, max(row) + .6), log = "x",
      yaxt = "n", ylab = "", xlab = "Odds ratio per SD")
    axis(2, row, gsub("_", " ", labels), las = 1)
    abline(v = 1, lty = 2, col = "grey65")
  }
  segments(low, row, up, row, col = color, lwd = 2)
  points(point, row, pch = 19, col = color)
}
figure("Figure1_pipeline_bootstrap", function() {
  par(mar = c(5, 11, 3, 1))
  r <- seq_len(nrow(pipeline))
  lim <- range(pipeline$original_lower_OR, pipeline$original_upper_OR,
    pipeline$percentile_lower_OR, pipeline$percentile_upper_OR)
  forest(pipeline$original_lower_OR, pipeline$original_upper_OR, exp(pipeline$original_beta),
    pipeline$axis, "#53666D", r, lim)
  forest(pipeline$percentile_lower_OR, pipeline$percentile_upper_OR, exp(pipeline$bootstrap_mean_beta),
    pipeline$axis, "#167891", r + .2, lim, FALSE)
  legend("bottomright", c("Frozen Wald interval", "Bootstrap percentile interval"),
    pch = 19, col = c("#53666D", "#167891"), bty = "n")
})
figure("Figure2_power", function() {
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (a in axes) {
    z <- power[power$axis == a, ]
    o <- sim[sim$axis == a, ]
    plot(z$OR, z$power, type = "n", ylim = 0:1, xlab = "Specified odds ratio", ylab = "Power",
      main = gsub("_", " ", a))
    abline(h = c(.8, .9), lty = 3, col = "grey70")
    for (i in seq_along(unique(z$alpha))) {
      alpha <- unique(z$alpha)[i]
      lines(z$OR[z$alpha == alpha], z$power[z$alpha == alpha], col = c("#167891", "#9E521C")[i])
      points(o$OR[o$alpha == alpha], o$power[o$alpha == alpha], col = c("#167891", "#9E521C")[i], pch = 19)
    }
    if (a == axes[1]) legend("bottomright", c("Nominal", "Bonferroni"), col = c("#167891", "#9E521C"),
      lty = 1, pch = 19, bty = "n", cex = .8)
  }
}, 12, 8)
heatmap <- function(x, field, title, limits, colors) {
  mat <- matrix(x[[field]], length(axes), length(axes))
  image(seq_along(axes), seq_along(axes), mat, zlim = limits, col = colors,
    axes = FALSE, xlab = "", ylab = "", main = title)
  axis(1, seq_along(axes), gsub("_", " ", axes), las = 2, cex.axis = .75)
  axis(2, seq_along(axes), gsub("_", " ", axes), las = 1, cex.axis = .75)
  grid <- expand.grid(seq_along(axes), seq_along(axes))
  text(grid[, 1], grid[, 2], sprintf("%.2f", c(mat)), cex = .8)
}
figure("Figure3_residual_dependence_and_gene_overlap", function() {
  par(mfrow = c(1, 2), mar = c(8, 9, 3, 1))
  heatmap(dep, "correlation", "Residual Pearson correlation", c(-1, 1),
    colorRampPalette(c("#D77D5A", "white", "#81AFBA"))(31))
  heatmap(overlap, "jaccard", "Frozen gene set Jaccard overlap", c(0, 1),
    colorRampPalette(c("white", "#81AFBA"))(31))
}, 14, 8)
figure("Figure4_joint_models", function() {
  par(mfrow = c(1, 2), mar = c(5, 10, 3, 1))
  for (model in unique(joint$model)) {
    z <- joint[joint$model == model, ]
    forest(z$lower, z$upper, z$OR, z$axis, "#167891", seq_len(nrow(z)),
      range(c(joint$lower, joint$upper)))
    title(gsub("_", " ", model))
  }
}, 13, 7)
figure("Figure5_included_and_excluded_patients", function() {
  par(mar = c(8, 5, 3, 1))
  z <- subset(cohort, (variable %in% c("has_baseline", "has_D1C2") & level == "TRUE") |
    (variable == "pCR" & level == "pCR") | (variable == "Arm" & level == "CT/A"))
  barplot(t(as.matrix(z[, c("included_fraction", "excluded_fraction")])) * 100, beside = TRUE,
    names.arg = c("Treatment CT/A", "D1C2 available", "Baseline available", "pCR")[match(
      z$variable, c("Arm", "has_D1C2", "has_baseline", "pCR"))], las = 2, ylim = c(0, 115),
    ylab = "Percent of patients with available data", col = c("#81AFBA", "#E0AA74"))
  legend("topright", c("Included", "Excluded"), fill = c("#81AFBA", "#E0AA74"), bty = "n")
})
