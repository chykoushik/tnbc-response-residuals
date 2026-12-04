source("R/checksums.R")
source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/fold_generation.R")
source("R/expected_response.R")
analysis_group <- "response_methods"
source("R/response_simulation.R")
out <- file.path("results", analysis_group)
checkpoint <- file.path("data", "processed", analysis_group, "checkpoints")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint, recursive = TRUE, showWarnings = FALSE)
specfile <- file.path("metadata", analysis_group, "response_method_spec_v1.yml")
spec <- yaml::read_yaml(specfile)
settings <- spec$simulation
settings$prevalence <- spec$expected_pcr_prevalence
ridge <- read_spec04()
stopifnot(as.character(packageVersion("glmnet")) == ridge$glmnet_version)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cal <- calibrate_response(ridge, settings)
calibration <- list()
for (field in c("baseline", "followup", "change", "b", "f")) {
  m <- cal[[field]]
  calibration[[field]] <- data.frame(parameter = field, key = colnames(m),
    subkey = "", mean = colMeans(m), sd = apply(m, 2, sd), value = NA_real_)
}
for (field in c("baseline_corr", "residual_corr", "coefficients")) {
  m <- cal[[field]]
  z <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
  calibration[[field]] <- data.frame(parameter = field, key = z[[1]], subkey = z[[2]],
    mean = NA_real_, sd = NA_real_, value = z[[3]])
}
calibration$residual <- data.frame(parameter = "frozen_residual_sd", key = ridge$axes, subkey = "",
  mean = NA_real_, sd = cal$residual_sd, value = NA_real_)
calibration$predictor_scaling <- data.frame(parameter = "predictable_design_scaling", key = names(cal$location),
  subkey = "", mean = cal$location, sd = cal$spread, value = NA_real_)
calibration$expression <- data.frame(parameter = "expression_gene_count",
  key = c(ridge$axes, "all", "background"), subkey = "",
  mean = NA_real_, sd = NA_real_, value = c(colSums(cal$membership), nrow(cal$membership), settings$reference_genes))
write_tsv(do.call(rbind, calibration), file.path(out, "simulation_calibration.tsv"))
scenarios <- do.call(rbind, lapply(settings$scenarios, as.data.frame))
scenarios$repetitions <- ifelse(scenarios$mode == "expression", settings$expression_repetitions, settings$main_repetitions)
scenarios$first_seed <- settings$master_seed + seq_len(nrow(scenarios)) * 10000L + 1L
write_tsv(scenarios, file.path(out, "simulation_scenarios.tsv"))
new_task <- function(index, rep) list(index = index, rep = rep)
run_task <- function(task) {
  scenario <- scenarios[task$index, ]
  seed <- scenario$first_seed + task$rep - 1L
  result <- tryCatch(simulate_response(cal, scenario, ridge, settings, seed),
    error = function(e) list(error = conditionMessage(e)))
  result$rep <- task$rep
  result$seed <- seed
  result
}
args <- commandArgs(trailingOnly = TRUE)
if ("--smoke" %in% args) {
  started <- proc.time()[["elapsed"]]
  for (i in seq_len(nrow(scenarios))) {
    for (j in seq_len(settings$smoke_repetitions)) {
      z <- run_task(new_task(i, j + 8000L))
      if (length(z$error)) stop(scenarios$id[i], " ", z$error)
      stopifnot(nrow(z$rows) == 24, all(z$rows$target_valid), all(z$rows$valid),
        max(abs(z$rows$expected_prevalence - settings$prevalence)) < 1e-5,
        all(z$rows$p[z$rows$method == "followup"] == z$rows$p[z$rows$method == "change"] |
          abs(z$rows$p[z$rows$method == "followup"] - z$rows$p[z$rows$method == "change"]) < 1e-12))
    }
    cat("Smoke passed", scenarios$id[i], "\n")
  }
  cat("Smoke elapsed seconds", proc.time()[["elapsed"]] - started, "\n")
} else {
  worker_arg <- grep("^--workers=", args, value = TRUE)
  workers <- if (length(worker_arg)) as.integer(sub("^--workers=", "", worker_arg)) else 1L
  stopifnot(workers >= 1)
  signature <- digest::digest(file = specfile, algo = "sha256")
  batches <- list()
  for (i in seq_len(nrow(scenarios))) {
    chunks <- split(seq_len(scenarios$repetitions[i]),
      ceiling(seq_len(scenarios$repetitions[i]) / settings$batch_size))
    for (j in seq_along(chunks)) {
      file <- file.path(checkpoint, sprintf("%s_%03d.rds", scenarios$id[i], j))
      if (file.exists(file)) {
        saved <- readRDS(file)
        stopifnot(identical(saved$signature, signature), identical(saved$reps, chunks[[j]]))
      } else {
        batches[[length(batches) + 1L]] <- list(index = i, reps = chunks[[j]], file = file)
      }
    }
  }
  run_batch <- function(batch) {
    results <- lapply(batch$reps, function(j) run_task(new_task(batch$index, j)))
    tmp <- paste0(batch$file, ".tmp")
    saveRDS(list(signature = signature, index = batch$index, reps = batch$reps, results = results), tmp)
    if (!file.rename(tmp, batch$file)) stop("Checkpoint rename failed")
    basename(batch$file)
  }
  if (length(batches) && workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers, rscript_args = "--no-init-file", outfile = NULL)
    tryCatch({
      parallel::clusterEvalQ(cl, {
        source("R/paths.R")
        root <- normalizePath(".", winslash = "/", mustWork = TRUE)
        source("R/fold_generation.R")
        source("R/expected_response.R")
        source("R/response_simulation.R")
        RNGkind("Mersenne-Twister", "Inversion", "Rejection")
        NULL
      })
      parallel::clusterExport(cl, c("cal", "scenarios", "ridge", "settings", "signature",
        "run_task", "new_task", "run_batch"))
      print(unlist(parallel::parLapplyLB(cl, batches, run_batch, chunk.size = 1)))
    }, finally = parallel::stopCluster(cl))
  } else {
    for (batch in batches) cat(run_batch(batch), "\n")
  }
  cat("Simulation checkpoints complete\n")
}

