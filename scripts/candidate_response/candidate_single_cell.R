if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
out <- "results/candidate_response"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
save11 <- function(x,n) write.table(x,file.path(out,paste0("candidate_",n,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE,na="")
spec <- yaml::read_yaml("metadata/candidate_response/candidate_expression_spec_v1.yml")
programs <- spec$programs
genes <- unlist(programs,use.names=FALSE)
minimum <- setNames(unlist(spec$minimum_genes),names(programs))
manifest <- read.delim("metadata/single_cell/GSE263995_tumor_manifest.tsv")
profiles <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i,]
  annotated <- file.path("models/stage09",paste0(row$GSM,"_annotated.rds"))
  if (!file.exists(annotated)) stop("Process GEO GSE263995 with scripts/32_process_single_cell.R and scripts/33_score_single_cell_programs.R to generate ",annotated)
  sce <- readRDS(annotated)
  counts <- SummarizedExperiment::assay(sce,"counts")
  norm <- SummarizedExperiment::assay(sce,"logcounts")
  mi <- S4Vectors::metadata(sce)
  stopifnot(identical(dimnames(counts),dimnames(norm)))
  for (n in unique(sce$broad_compartment)) {
    j <- which(sce$broad_compartment==n)
    profiles[[length(profiles)+1L]] <- list(cohort="GSE263995",patient=row$patient_id,
      visit=if (row$timepoint=="Pre") "baseline" else "followup",compartment=n,
      counts=counts[,j,drop=FALSE],norm=norm[,j,drop=FALSE])
  }
}
biokey <- "data/raw/external_response/seurat_obj_lite.rds"
if (!file.exists(biokey)) stop("Supply the original BioKey object from https://zenodo.org/records/11400203 under its applicable data terms")
object <- readRDS(biokey)
meta <- object@meta.data
m <- SeuratObject::LayerData(object[["RNA"]],layer="counts")
stopifnot(identical(colnames(m),rownames(meta)))
meta <- subset(meta,BC_type=="TNBC" & cohort=="treatment_naive")
meta$compartment <- ifelse(meta$cellType=="Fibroblast","Stromal fibroblasts","Immune subset")
groups <- split(seq_len(nrow(meta)),list(meta$patient_id,meta$compartment,meta$timepoint),drop=TRUE)
for (j in groups) {
  ids <- rownames(meta)[j]
  counts <- m[,ids,drop=FALSE]
  norm <- log1p(counts %*% Matrix::Diagonal(x=1e4/pmax(1,Matrix::colSums(counts))))
  profiles[[length(profiles)+1L]] <- list(cohort="BioKey",patient=meta$patient_id[j[1]],
    visit=if (meta$timepoint[j[1]]=="Pre") "baseline" else "followup",
    compartment=meta$compartment[j[1]],counts=counts,norm=norm)
}
info <- do.call(rbind,lapply(profiles,function(p) data.frame(cohort=p$cohort,patient=p$patient,
  visit=p$visit,compartment=p$compartment,cells=ncol(p$counts))))
detection <- do.call(rbind,lapply(seq_along(profiles),function(i) {
  p <- profiles[[i]]
  g <- intersect(genes,rownames(p$counts))
  x <- p$counts[g,,drop=FALSE]
  d <- data.frame(gene=genes)
  d$present <- genes %in% g
  d$detected <- Matrix::rowSums(x>0)[match(genes,g)]
  d$fraction <- d$detected/ncol(x)
  d$mean_normalized <- Matrix::rowMeans(p$norm[g,,drop=FALSE])[match(genes,g)]
  d$pseudobulk_count <- Matrix::rowSums(x)[match(genes,g)]
  cbind(info[rep(i,nrow(d)),],d)
}))
coverage <- unique(detection[,c("cohort","patient","visit","gene","present")])
coverage$matched_feature <- ifelse(coverage$present,coverage$gene,"")
coverage$mapping <- ifelse(coverage$present,"Exact symbol","Feature absent")
save11(coverage,"single_cell_gene_coverage")
save11(detection,"single_cell_detection")
save11(detection[,c("cohort","patient","visit","compartment","cells","gene","mean_normalized","pseudobulk_count")],
  "single_cell_compartment_expression")
admit <- changes <- agreements <- list()
for (dataset in unique(info$cohort)) for (compartment in unique(info$compartment[info$cohort==dataset])) {
  selected <- which(info$cohort==dataset & info$compartment==compartment & info$cells>=50)
  b <- selected[info$visit[selected]=="baseline"]
  d <- selected[info$visit[selected]=="followup"]
  patients <- intersect(info$patient[b],info$patient[d])
  b <- b[match(patients,info$patient[b])]
  d <- d[match(patients,info$patient[d])]
  ids <- c(b,d)
  common <- if (length(ids)) Reduce(intersect,lapply(profiles[ids],function(p) rownames(p$counts))) else character()
  detected <- if (length(ids)) Reduce("+",lapply(profiles[ids],function(p) Matrix::rowSums(p$counts[common,,drop=FALSE]))) else numeric()
  eligible <- lapply(programs,intersect,y=common[detected>0])
  for (a in names(programs)) admit[[length(admit)+1]] <- data.frame(cohort=dataset,compartment=compartment,
    target=a,n_pairs=length(patients),n_measured=sum(programs[[a]] %in% common),
    n_detected=length(eligible[[a]]),minimum=minimum[[a]],eligible=length(eligible[[a]])>=minimum[[a]],
    genes=paste(eligible[[a]],collapse=","), reason=if (!length(patients)) "No paired strata with at least 50 cells"
      else if (length(eligible[[a]])<minimum[[a]]) "Detected genes below coverage threshold" else "Eligible")
  if (!length(ids)) next
  count <- vapply(profiles[ids],function(p) Matrix::rowSums(p$counts[common,,drop=FALSE]),numeric(length(common)))
  rownames(count) <- common
  colnames(count) <- as.character(ids)
  logcpm <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(count)),log=TRUE,prior.count=2)
  take <- intersect(genes,common[detected>0])
  n <- length(patients)
  for (g in take) changes[[length(changes)+1]] <- data.frame(cohort=dataset,compartment=compartment,
    patient=patients,target=g,type="gene",pseudobulk_change=logcpm[g,n+seq_len(n)]-logcpm[g,seq_len(n)],ucell_change=NA_real_)
  eligible <- eligible[lengths(eligible)>=minimum[names(eligible)]]
  if (!length(eligible)) next
  ranks <- singscore::rankGenes(logcpm,tiesMethod="min")
  pb <- vapply(eligible,function(g) singscore::simpleScore(ranks,upSet=g,centerScore=TRUE,knownDirection=TRUE)$TotalScore,numeric(length(ids)))
  uc <- t(vapply(profiles[ids],function(p) {
    u <- UCell::ScoreSignatures_UCell(p$counts[common,,drop=FALSE],features=eligible,maxRank=1500,
      ties.method="average",missing_genes="impute",BPPARAM=BiocParallel::SerialParam(),ncores=1)
    apply(u,2,median)
  },numeric(length(eligible))))
  for (j in seq_along(eligible)) {
    dp <- pb[n+seq_len(n),j]-pb[seq_len(n),j]
    du <- uc[n+seq_len(n),j]-uc[seq_len(n),j]
    if (sd(pb[,j])<=1e-8 || sd(uc[,j])<=1e-8) {
      at <- which(vapply(admit,function(z) z$cohort==dataset && z$compartment==compartment &&
        z$target==names(eligible)[j],logical(1)))
      admit[[at]]$eligible <- FALSE
      admit[[at]]$reason <- "Effectively constant UCell or pseudobulk score"
      next
    }
    changes[[length(changes)+1]] <- data.frame(cohort=dataset,compartment=compartment,
      patient=patients,target=names(eligible)[j],type="program",pseudobulk_change=dp,ucell_change=du)
    agreements[[length(agreements)+1]] <- data.frame(cohort=dataset,compartment=compartment,target=names(eligible)[j],
      pairs=n,median_pseudobulk=median(dp),median_ucell=median(du),same_direction=sum(sign(dp)==sign(du)))
  }
}
save11(do.call(rbind,admit),"single_cell_program_eligibility")
if (length(changes)) save11(do.call(rbind,changes),"single_cell_paired_changes")
if (length(agreements)) save11(do.call(rbind,agreements),"single_cell_scoring_agreement")
