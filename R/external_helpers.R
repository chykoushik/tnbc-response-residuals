source("R/paths.R")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
source("R/checksums.R")
external_group <- "external_response"
spatial_group <- "spatial_coverage"
for (group in c(external_group, spatial_group)) {
  dir.create(file.path("results", group), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path("tables", group), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path("figures", group), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path("data/processed", group, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
}
tab <- function(file) read.delim(file, check.names = FALSE, quote = "", comment.char = "")
loc5 <- function(directory, ...) file.path(directory, external_group, ...)
loc6 <- function(directory, ...) file.path(directory, spatial_group, ...)
save56 <- function(x, analysis_group, name, dir = "results") write_tsv(x, file.path(dir, analysis_group, paste0(name, ".tsv")))
sets <- tab("metadata/pathways/confirmatory_gene_sets_v1.tsv")
coverage56 <- function(genes, reference) {
  count <- lengths(lapply(genes, intersect, y = reference))
  fraction <- count / lengths(genes)
  data.frame(axis = names(genes), original_genes = lengths(genes), matched_genes = count,
    coverage_fraction = fraction, eligible = count >= 20 & fraction >= .8,
    missing_genes = vapply(genes, function(g) paste(setdiff(g, reference), collapse = ","), ""))
}
scores56 <- function(m, genes, coverage) {
  ranks <- singscore::rankGenes(m, tiesMethod = "min")
  stopifnot(identical(dimnames(ranks), dimnames(m)))
  eligible <- coverage$axis[coverage$eligible]
  ans <- vapply(genes[eligible], function(g) {
    sc <- singscore::simpleScore(ranks, upSet = intersect(g, rownames(m)), centerScore = TRUE,
      knownDirection = TRUE)
    stopifnot(identical(rownames(sc), colnames(m)), all(is.finite(sc$TotalScore)))
    sc$TotalScore
  }, numeric(ncol(m)))
  rownames(ans) <- colnames(m)
  ans
}
soft_samples <- function(file) {
  lines <- readLines(gzfile(file), warn = FALSE)
  starts <- grep("^\\^SAMPLE = ", lines)
  fields <- lapply(seq_along(starts), function(i) {
    end <- if (i < length(starts)) starts[i + 1] - 1L else length(lines)
    sample <- lines[starts[i]:end]
    title <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", sample, value = TRUE))
    c(accession = sub("^\\^SAMPLE = ", "", sample[1]), title = title,
      sub("^!Sample_characteristics_ch1 = ", "", grep("^!Sample_characteristics_ch1 = ", sample, value = TRUE)))
  })
  fields
}
soft_value <- function(sample, key) {
  prefix <- paste0(key, ": ")
  fields <- sample[startsWith(sample, prefix)]
  if (!length(fields)) return(NA_character_)
  stopifnot(length(fields) == 1L)
  substring(fields, nchar(prefix) + 1L)
}
source_files <- function(analysis_group, links) {
  files <- file.path("data/raw", analysis_group, names(links))
  stopifnot(all(file.exists(files)), all(file.size(files) > 0))
  data.frame(file = files, source_url = unname(links), access_date = "2026-12-02",
    bytes = file.size(files), sha256 = vapply(files, sha256, ""))
}
plot56 <- function(plot, analysis_group, name, width, height) {
  for (ext in "pdf") ggplot2::ggsave(file.path("figures", analysis_group, paste0(name, ".", ext)),
    plot, width = width, height = height, dpi = 300, bg = "white")
}
