source("R/hallmark_response.R")
s <- yaml::read_yaml("metadata/sensitivity/stage06_spec_v1.yml")
stopifnot(setequal(axes, unlist(s$axes)))
old <- tab("results/stage06_robustness/outcome_arm_interaction.tsv")
arm_specific <- tab("results/stage06_robustness/arm_specific_residual_sensitivity.tsv")
save4(merge(transform(old, interaction_residual_source = "Common cross fitted"),
  transform(arm_specific, sensitivity_residual_source = "Arm specific expected models",
    sensitivity_outcome_model = "Pooled main effect"), by = "axis"), "existing_treatment_interactions")
d <- outcome4()
interaction <- arm <- list()
for (a in axes) {
  r <- frozen[frozen$axis == a, ]
  r <- r[match(inputs$patient_id, r$patient_id), ]
  d$residual <- r$residual_z
  d$baseline <- z(r$baseline_score)
  fit <- fit4(d, c("residual * arm", "baseline", comp))
  interaction[[a]] <- data.frame(axis = a, effect4(fit, "residual:arm"))
  arm[[a]] <- do.call(rbind, lapply(0:1, function(g) {
    keep <- d$arm == g
    estimate <- effect4(fit, c("residual", if (g == 1) "residual:arm"))
    estimate$n <- sum(keep)
    estimate$events <- sum(d$pcr[keep])
    data.frame(axis = a, arm = c("CT", "CT/A")[g + 1], estimate)
  }))
}
interaction <- do.call(rbind, interaction)
stopifnot(all(interaction$converged), !any(interaction$separation), all(interaction$rank == interaction$columns))
interaction$fdr <- p.adjust(interaction$p, "BH")
save4(interaction, "expanded_treatment_interactions")
arms <- do.call(rbind, arm)
arms$stage06_common_residual_OR <- ifelse(arms$arm == "CT",
  old$residual_OR_CT[match(arms$axis, old$axis)], old$residual_OR_CTA[match(arms$axis, old$axis)])
arms$stage06_interaction_p <- old$interaction_p[match(arms$axis, old$axis)]
arms$expanded_interaction_p <- interaction$p[match(arms$axis, interaction$axis)]
arms$expanded_interaction_fdr <- interaction$fdr[match(arms$axis, interaction$axis)]
save4(arms, "treatment_specific_associations")
plot <- rbind(data.frame(arms[, c("axis", "odds_ratio", "lower", "upper")], estimate = arms$arm),
  data.frame(interaction[, c("axis", "odds_ratio", "lower", "upper")], estimate = "CT/A to CT ratio"))
plot$axis <- label4(plot$axis)
plot4(ggplot(plot, aes(odds_ratio, axis)) + geom_vline(xintercept = 1, colour = "grey65") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#176D75") + facet_wrap(~estimate) +
  scale_x_log10() + theme_bw() + labs(x = "Odds ratio per SD or ratio of odds ratios (95% CI)", y = NULL),
  "treatment_associations", 10, 5)
