if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
out <- "results/candidate_response"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
save11 <- function(x,n) write.table(x,file.path(out,paste0("candidate_",n,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE,na="")
spec <- yaml::read_yaml("metadata/candidate_response/candidate_expression_spec_v1.yml")
programs <- spec$programs
genes <- unlist(programs,use.names=FALSE)
raw <- read.delim(gzfile("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"),
  check.names=FALSE,quote="",comment.char="",colClasses=c(rep("character",3),rep("numeric",401)))
neo <- as.matrix(raw[,-(1:3)])
rownames(neo) <- raw$HGNC_approved_symbol
local <- readRDS("data/processed/candidate_response/candidate_scores.rds")
p <- local$pairs
edinburgh <- "data/processed/external_response/checkpoints/GSE122630_prepared.rds"
if (!file.exists(edinburgh)) stop("Prepare GEO GSE122630 using scripts/59_prepare_external_cohorts.R")
external <- readRDS(edinburgh)
hgnc_path <- "data/raw/external_response/hgnc_complete_set.txt"
if (!file.exists(hgnc_path)) stop("Supply the frozen HGNC complete set at ",hgnc_path)
hgnc <- read.delim(hgnc_path,check.names=FALSE,colClasses="character")
hgnc <- subset(hgnc,status=="Approved" & !is.na(ensembl_gene_id) & nzchar(ensembl_gene_id))
hgnc <- hgnc[!duplicated(hgnc$ensembl_gene_id) & !duplicated(hgnc$ensembl_gene_id,fromLast=TRUE),]
m <- external$expression
hit <- match(rownames(m),hgnc$ensembl_gene_id)
ok <- !is.na(hit)
m <- m[ok,,drop=FALSE]
rownames(m) <- hgnc$symbol[hit[ok]]
m <- m[!duplicated(rownames(m)) & !duplicated(rownames(m),fromLast=TRUE),,drop=FALSE]
shared <- intersect(rownames(m),rownames(neo))
save11(data.frame(gene=genes,ensembl=hgnc$ensembl_gene_id[match(genes,hgnc$symbol)],
  edinburgh_present=genes %in% rownames(m), neotrip_present=genes %in% rownames(neo),
  present=genes %in% shared, shared_universe=length(shared)),"external_gene_coverage")
members <- lapply(programs,intersect,y=shared)
members <- members[lengths(members)>=unlist(spec$minimum_genes)]
sc <- function(mat,members) {
  r <- singscore::rankGenes(mat,tiesMethod="min")
  t(vapply(members,function(g) singscore::simpleScore(r,upSet=g,centerScore=TRUE,knownDirection=TRUE)$TotalScore,numeric(ncol(mat))))
}
s <- sc(m[shared,],members)
ns <- sc(neo[shared,],members)
colnames(s) <- colnames(m)
colnames(ns) <- colnames(neo)
i <- external$info
pair <- merge(i[i$visit=="T1",],i[i$visit=="T2",],by="patient_id",suffixes=c("_b","_d"))
stopifnot(nrow(pair)==12)
paired <- function(mat,b,d,id,type) do.call(rbind,lapply(rownames(mat),function(g) data.frame(
  patient_id=id,target=g,type=type,baseline=mat[g,b],followup=mat[g,d],change=mat[g,d]-mat[g,b])))
save11(rbind(paired(m[intersect(genes,shared),],pair$sample_id_b,pair$sample_id_d,pair$patient_id,"gene"),
  paired(s,pair$sample_id_b,pair$sample_id_d,pair$patient_id,"program")),"external_paired_changes")
summary <- function(a,b) data.frame(edinburgh_n=length(a),neotrip_n=length(b),
  edinburgh_increases=sum(a>0),neotrip_increases=sum(b>0),edinburgh_median=median(a),neotrip_median=median(b),
  direction_agrees=sign(median(a))==sign(median(b)))
compare <- function(a,b,targets,type) do.call(rbind,lapply(targets,function(g) data.frame(target=g,type=type,
  summary(a[g,pair$sample_id_d]-a[g,pair$sample_id_b],b[g,p$d1c2_sample_id]-b[g,p$baseline_sample_id]))))
save11(rbind(compare(s,ns,rownames(s),"common universe rank score"),
  compare(m,neo,intersect(genes,shared),"gene direction across platforms")),"external_neotrip_comparison")
library(InstaPrism)
source("R/compartment_allocation.R")
allocation_path <- "data/processed/composition/neotrip_instaprism_result.rds"
if (!file.exists(allocation_path)) stop("Supply the original NeoTRIP InstaPrism fit or generate it with scripts/04_reproduce_composition.R")
object <- readRDS(allocation_path)
allocation <- recover2(object)
fraction <- fractions2(object)
mix <- Reduce("+",allocation)
colnames(fraction) <- colnames(mix)
gv <- intersect(genes,rownames(mix))
members <- lapply(programs,intersect,y=rownames(mix))
eligible <- lengths(members)>=unlist(spec$minimum_genes)
save11(data.frame(program=names(members),eligible=eligible,genes=lengths(members),
  included=vapply(members,paste,"",collapse=","),
  omitted=vapply(names(members),function(n)paste(setdiff(programs[[n]],members[[n]]),collapse=","),"")),
  "compartment_program_eligibility")
members <- members[eligible]
b <- p$baseline_sample_id
d <- p$d1c2_sample_id
change <- do.call(rbind,lapply(names(allocation),function(n) {
  mat <- allocation[[n]]
  sp <- sc(mat,members)
  colnames(sp) <- colnames(mat)
  rbind(data.frame(compartment=n,paired(mat[gv,],b,d,p$patient_id,"gene")),
    data.frame(compartment=n,paired(sp,b,d,p$patient_id,"program")))
}))
save11(change,"compartment_paired_changes")
save11(do.call(rbind,lapply(split(change,list(change$compartment,change$target),drop=TRUE),function(v)
  data.frame(compartment=v$compartment[1],target=v$target[1],type=v$type[1],n=nrow(v),mean_baseline=mean(v$baseline),
    mean_followup=mean(v$followup),mean_change=mean(v$change),median_change=median(v$change),
    negative_baseline=sum(v$baseline<0),negative_followup=sum(v$followup<0)))),"compartment_expression_summary")
cm <- read.delim("data/processed/pathways/neotrip_model_inputs_blinded_v1.tsv")
cm <- cm[match(p$patient_id,cm$patient_id),grep("^delta_.*(fraction|epithelial)$",names(cm))]
bulk <- rbind(local$genes,local$primary)
save11(as.data.frame(as.table(cor(t(bulk[,d]-bulk[,b]),cm))),"composition_correlations")
stopifnot(all(fraction>0))
mix_at <- function(profile,comp) Reduce("+",lapply(names(allocation),function(n)
  sweep(allocation[[n]][,profile,drop=FALSE],2,fraction[n,comp]/fraction[n,profile],"*")))
s00 <- sc(mix[,b,drop=FALSE],members)
s11 <- sc(mix[,d,drop=FALSE],members)
s01 <- sc(mix_at(b,d),members)
s10 <- sc(mix_at(d,b),members)
cc <- ((s01-s00)+(s11-s10))/2
pp <- ((s10-s00)+(s11-s01))/2
stopifnot(max(abs(s11-s00-cc-pp))<1e-10)
save11(do.call(rbind,lapply(rownames(s00),function(n) data.frame(target=n,patient_id=p$patient_id,
  total=s11[n,]-s00[n,],composition=cc[n,],profile=pp[n,]))),"mixture_decomposition")
