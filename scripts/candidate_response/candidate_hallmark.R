if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
score_path <- "data/processed/candidate_response/candidate_scores.rds"
if (!file.exists(score_path)) stop("Generate candidate scores with scripts/candidate_response/candidate_expression.R")
z <- readRDS(score_path)
read <- function(file) read.delim(file, check.names = FALSE)
score_path <- "data/processed/hallmark_response/checkpoints/hallmark_patient_scores_residuals.tsv.gz"
if (!file.exists(score_path)) stop("Generate Hallmark scores with scripts/53_hallmark_scores_residuals.R and the frozen MSigDB 2026.1.Hs Hallmark source")
h <- read(gzfile(score_path))
sets <- read("metadata/hallmark_response/hallmark_gene_sets_v1.tsv")
names <- c(e2f="E2F_TARGETS",dna="DNA_REPAIR",g2m="G2M_CHECKPOINT",
  interferon="INTERFERON_GAMMA_RESPONSE",apoptosis="APOPTOSIS",
  emt="EPITHELIAL_MESENCHYMAL_TRANSITION",hypoxia="HYPOXIA")
membership <- yaml::read_yaml("metadata/candidate_response/candidate_expression_spec_v1.yml")$programs
hallmark <- lapply(names,function(s) sets$gene_symbol[sets$gs_name==paste0("HALLMARK_",s)])
p <- z$pairs
sc <- data.frame(patient_id=p$patient_id)
overlap <- correlations <- list()
for (n in names(names)) {
  x <- h[h$gs_name==paste0("HALLMARK_",names[[n]]),]
  x <- x[match(p$patient_id,x$patient_id),]
  stopifnot(identical(x$patient_id,p$patient_id))
  sc[[paste0("baseline_",n)]] <- x$baseline
  sc[[paste0("delta_",n)]] <- x$observed_delta
  for (k in rownames(z$primary)) {
    g <- intersect(membership[[k]],hallmark[[n]])
    overlap[[length(overlap)+1]] <- data.frame(program=k,hallmark=names[[n]],n=length(g),shared=paste(g,collapse=","))
    b <- z$primary[k,p$baseline_sample_id]
    d <- z$primary[k,p$d1c2_sample_id]-b
    for (method in c("pearson","spearman"))
      correlations[[length(correlations)+1]] <- data.frame(program=k,hallmark=names[[n]],
        method=method,baseline=cor(b,x$baseline,method=method),change=cor(d,x$observed_delta,method=method))
  }
}
overlap <- do.call(rbind,overlap)
shared <- lapply(hallmark[c("e2f","dna","g2m")],intersect,y=unlist(membership))
if (any(lengths(shared)>0L)) {
  raw <- read.delim(gzfile("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"),
    check.names=FALSE,quote="",comment.char="",colClasses=c(rep("character",3),rep("numeric",401)))
  m <- as.matrix(raw[,c(p$baseline_sample_id,p$d1c2_sample_id)])
  rownames(m) <- raw$HGNC_approved_symbol
  r <- singscore::rankGenes(m,tiesMethod="min")
  for (n in names(shared)[lengths(shared)>0]) {
    g <- intersect(setdiff(hallmark[[n]],shared[[n]]),rownames(m))
    if (length(g)<20 || length(g)/length(setdiff(hallmark[[n]],shared[[n]]))<0.8) next
    s <- singscore::simpleScore(r,upSet=g,centerScore=TRUE,knownDirection=TRUE)
    values <- setNames(s$TotalScore,rownames(s))
    sc[[paste0("baseline_",n,"_no_overlap")]] <- values[p$baseline_sample_id]
    sc[[paste0("delta_",n,"_no_overlap")]] <- values[p$d1c2_sample_id]-values[p$baseline_sample_id]
    for (k in rownames(z$primary)) {
      b <- z$primary[k,p$baseline_sample_id]
      d <- z$primary[k,p$d1c2_sample_id]-b
      for (method in c("pearson","spearman"))
        correlations[[length(correlations)+1]] <- data.frame(program=k,hallmark=paste0(names[[n]],"_NO_OVERLAP"),
          method=method,baseline=cor(b,values[p$baseline_sample_id],method=method),
          change=cor(d,values[p$d1c2_sample_id]-values[p$baseline_sample_id],method=method))
    }
  }
}
write.table(overlap,"results/candidate_response/candidate_hallmark_gene_overlap.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,correlations),"results/candidate_response/candidate_hallmark_correlations.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(sc,"data/processed/candidate_response/candidate_hallmark_scores.tsv",sep="\t",quote=FALSE,row.names=FALSE)
