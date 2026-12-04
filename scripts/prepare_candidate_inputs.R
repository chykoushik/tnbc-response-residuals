args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("external","hallmark"))
  stop("Choose external or hallmark")
if (args[1] == "hallmark") {
  if (!requireNamespace("msigdbr",quietly=TRUE) || as.character(packageVersion("msigdbr")) != "26.1.1")
    stop("The frozen Hallmark input requires msigdbr 26.1.1 and MSigDB 2026.1.Hs")
  file <- "external/cache/R/msigdbr/msigdb.2026.1.Hs.H.rds"
  if (file.exists(file)) stop("Hallmark cache already exists")
  x <- msigdbr::msigdbr(db_species="HS",species="Homo sapiens",collection="H")
  stopifnot(identical(unique(x$db_version),"2026.1.Hs"),all(x$gs_collection=="H"))
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  saveRDS(x,file)
} else {
  folder <- "data/raw/external_response"
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  geo <- "https://ftp.ncbi.nlm.nih.gov/geo/series"
  urls <- c(
    GSE122630_family.soft.gz=paste0(geo,"/GSE122nnn/GSE122630/soft/GSE122630_family.soft.gz"),
    GSE122630_Processed_data.txt.gz=paste0(geo,"/GSE122nnn/GSE122630/suppl/GSE122630_Processed_data.txt.gz"),
    GSE260693_family.soft.gz=paste0(geo,"/GSE260nnn/GSE260693/soft/GSE260693_family.soft.gz"),
    hgnc_complete_set.txt="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt")
  expected <- c("e0b33a08e2748dd8831c4013f093e56ecd83af18ffa5d41fb28b678a0435cd52",
    "02c061aff2b42757048093825b09c1b1d174597ff8fe1a29a5bbdf6a4d21b7cd",
    "6fba848d1a063e557309c08df2c663a50ef872b0c397ab6a3534331a1e132da2",
    "93072525b78fe9af096a1ce20faF94aaa2f82344ee45bf690bd7111cf8937d6f")
  sha <- function(file) digest::digest(file=file,algo="sha256")
  for (i in seq_along(urls)) {
    file <- file.path(folder,names(urls)[i])
    if (!file.exists(file)) {
      tmp <- tempfile(tmpdir=folder)
      download.file(urls[[i]],tmp,mode="wb")
      if (!identical(sha(tmp),tolower(expected[i]))) {
        unlink(tmp)
        stop("The downloaded file differs from the frozen source ",basename(file))
      }
      if (!file.rename(tmp,file)) stop("Could not save ",file)
    }
    if (!identical(sha(file),tolower(expected[i]))) stop("Supply the frozen source file ",file)
  }
  message("Obtain the original BioKey object from https://zenodo.org/records/11400203 under its applicable data terms")
}
