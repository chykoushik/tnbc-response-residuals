source("R/external_helpers.R")
file <- loc5("data/raw", "GSE122630_family.soft.gz")
required <- c(file,loc5("data/raw","GSE122630_Processed_data.txt.gz"),
  loc5("data/raw","GSE260693_family.soft.gz"))
if (any(!file.exists(required)))
  stop("Supply the GEO SOFT and expression inputs for GSE122630 and GSE260693 at ",paste(required[!file.exists(required)],collapse=", "))
samples <- soft_samples(file)
info <- do.call(rbind, lapply(samples, function(s) data.frame(accession = s[["accession"]],
  sample_id = sub(".*\\[(.*)\\]$", "\\1", s[["title"]]), patient_id = soft_value(s, "patient identifier"),
  visit = soft_value(s, "biopsy time"), her2 = soft_value(s, "her2"),
  grade = soft_value(s, "grade"), histology = soft_value(s, "histology"),
  stage_t = soft_value(s, "t"), stage_n = soft_value(s, "n"), stage_m = soft_value(s, "m"))))
stopifnot(nrow(info) == 95, !anyDuplicated(info[, c("patient_id", "visit")]))
raw <- tab(loc5("data/raw", "GSE122630_Processed_data.txt.gz"))
m <- as.matrix(raw[, -1])
rownames(m) <- sub("[.][0-9]+$", "", raw$ID_REF)
stopifnot(all(grepl("^ENSG[0-9]+$", rownames(m))), !anyDuplicated(rownames(m)),
  all(is.finite(m)), all(m >= 0), setequal(colnames(m), info$sample_id))
neo <- soft_samples(loc5("data/raw", "GSE260693_family.soft.gz"))
id <- vapply(neo, soft_value, "", key = "patient id")
visit <- vapply(neo, function(s) sub("_.*$", "", s[["title"]]), "")
stopifnot(length(neo) == 73L, !anyDuplicated(data.frame(id, visit)))
characteristics <- do.call(rbind, lapply(c("T2", "T3", "T4"), function(visit) {
  pair <- intersect(info$patient_id[info$visit == "T1"], info$patient_id[info$visit == visit])
  data.frame(accession = "GSE122630", contrast = paste("T1", visit), profiled_patients = length(unique(info$patient_id)),
    samples = nrow(info), paired_patients = length(pair), verified_TNBC_pCR_pairs = 0L,
    subtype_and_endpoint_missing = length(pair))
}))
characteristics <- rbind(characteristics, data.frame(accession = "GSE260693", contrast = "Baseline to surgery",
  profiled_patients = length(unique(id)), samples = length(neo),
  paired_patients = length(intersect(id[visit == "pre"], id[visit == "post"])),
  verified_TNBC_pCR_pairs = NA_integer_, subtype_and_endpoint_missing = NA_integer_))
save56(characteristics, external_group, "external_cohort_characteristics")
saveRDS(list(info = info, expression = m), loc5("data/processed", file.path("checkpoints", "GSE122630_prepared.rds")))
