if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
root <- "."
dirs <- c("results/candidate_response","figures/candidate_response","tables/candidate_response")
invisible(lapply(dirs,dir.create,recursive=TRUE,showWarnings=FALSE))
tab <- function(phase,name) read.delim(file.path("results/candidate_response",paste0("candidate_",name,".tsv")),check.names=FALSE)
write12 <- function(x,n,folder="results") write.table(x,file.path(folder,"candidate_response",paste0("candidate_",n,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE,na="")
label <- function(x) gsub("_"," ",x,fixed=TRUE)
a <- tab(9,"program_associations")
gene <- tab(9,"gene_associations")
p <- subset(a,marker=="residual")
l <- subset(tab(8,"program_paired_changes"),method=="rank")
elig <- tab(8,"program_eligibility")
coverage <- tab(8,"gene_coverage")
external <- tab(11,"external_neotrip_comparison")
pred <- tab(10,"prediction_performance")
eq <- tab(9,"ancova_change_equivalence")
null <- tab(10,"conditional_null_results")
power <- tab(10,"minimum_detectable_effects")
read_if <- function(phase,n) {
  path <- file.path("results/candidate_response",paste0("candidate_",n,".tsv"))
  if (file.exists(path)) read.delim(path,check.names=FALSE) else NULL
}
bootstrap <- read_if(10,"bootstrap_intervals")
simulation <- read_if(10,"simulation_method_comparison")
write12(merge(merge(merge(p,l[,c("target","mean","q")],by="target",suffixes=c("_clinical","_longitudinal")),
  null[,c("target","conditional_p","holm")],by="target"),
  external[external$type=="common universe rank score",c("target","edinburgh_median","neotrip_median","direction_agrees")],by="target"),
  "integrated_results")
h <- read.delim("results/hallmark_response/hallmark_residual_associations.tsv",check.names=FALSE)
focus <- grep("E2F_TARGETS|DNA_REPAIR|G2M_CHECKPOINT|INTERFERON_GAMMA_RESPONSE|APOPTOSIS|EPITHELIAL_MESENCHYMAL_TRANSITION|HYPOXIA",
  h$gs_name)
write12(h[focus,],"hallmark_comparison")
write12(merge(coverage,tab(8,"gene_paired_changes"),by.x="gene",by.y="target",all.x=TRUE),
  "gene_coverage_and_change","tables")
write12(merge(elig,l,by.x="program",by.y="target"),"program_eligibility_and_change","tables")
write12(rbind(a,gene),"clinical_associations","tables")
ps <- do.call(rbind,lapply(split(pred,pred$model),function(d)
  data.frame(model=d$model[1],repeats=nrow(d),auc=mean(d$auc),brier=mean(d$brier),log_loss=mean(d$log_loss))))
write12(ps,"prediction_summary","tables")
write12(external,"external_expression_summary","tables")
if (!is.null(bootstrap))
  write12(merge(bootstrap,null,by="target",all=TRUE,suffixes=c("_bootstrap","_null")),"robustness_summary","tables")
names_fig <- character()
figure <- function(name,draw) {
  for (ext in "pdf") {
    file <- file.path("figures/candidate_response",paste0(name,".",ext))
    if (ext=="pdf") pdf(file,width=10,height=6) else png(file,width=1600,height=960,res=160)
    tryCatch(draw(),finally=dev.off())
  }
  names_fig <<- c(names_fig,name)
}
forest <- function(t,main,zero=0) {
  par(mar=c(4,12,3,1))
  plot(t$estimate,seq_len(nrow(t)),xlim=range(c(t$lo,t$hi,zero),finite=TRUE),ylim=c(.5,nrow(t)+.5),
    pch=19,yaxt="n",xlab="Estimate with 95% interval",ylab="",main=main)
  axis(2,seq_len(nrow(t)),label(t$target),las=1,cex.axis=if(nrow(t)>14) .62 else .85)
  segments(t$lo,seq_len(nrow(t)),t$hi,seq_len(nrow(t)),col="#25747D",lwd=2)
  abline(v=zero,lty=2,col="grey60")
}
figure("study_design",function() {
  plot.new()
  text(.5,.91,"NeoTRIP paired expression study",cex=1.5)
  text(.5,.76,"401 profiles from 251 patients",cex=1.2)
  text(.5,.62,"150 paired patients   79 chemotherapy   71 chemotherapy plus atezolizumab",cex=1.1)
  text(.5,.48,"Baseline and D1C2 expression   63 pCR   87 residual disease",cex=1.1)
  for(i in seq_len(nrow(elig))) text(.5,.36-.1*(i-1),paste(label(elig$program[i]),elig$included[i],"of",elig$intended[i],"genes"),cex=1.1)
})
figure("paired_expression",function() {
  par(mfrow=c(1,2),mar=c(4,8,3,1))
  g <- tab(8,"gene_paired_changes")
  plot(g$mean/g$sd,seq_len(nrow(g)),xlab="Mean change per change SD",ylab="",yaxt="n",
    xlim=range(c(0,g$low/g$sd,g$high/g$sd)),pch=19,main="Paired gene expression")
  axis(2,seq_len(nrow(g)),g$target,las=1,cex.axis=.65)
  segments(g$low/g$sd,seq_len(nrow(g)),g$high/g$sd,seq_len(nrow(g)),col="#25747D")
  abline(v=0,lty=2)
  plot(l$mean,seq_len(nrow(l)),xlab="Mean change in rank score",ylab="",yaxt="n",
    xlim=range(c(0,l$low,l$high)),pch=19,main="Paired program scores")
  axis(2,seq_len(nrow(l)),label(l$target),las=1,cex.axis=.7)
  segments(l$low,seq_len(nrow(l)),l$high,seq_len(nrow(l)),col="#25747D")
  abline(v=0,lty=2)
})
figure("score_dependence",function() {
  z <- subset(tab(8,"hallmark_correlations"),method=="pearson")
  t <- xtabs(change~hallmark+program,z)
  par(mar=c(9,11,3,1))
  image(seq_len(ncol(t)),seq_len(nrow(t)),t(t),axes=FALSE,xlab="",ylab="",
    col=hcl.colors(30,"Blue-Red 3",rev=TRUE),zlim=c(-1,1),main="Correlations of paired changes")
  axis(1,seq_len(ncol(t)),label(colnames(t)),las=2,cex.axis=.75)
  axis(2,seq_len(nrow(t)),label(rownames(t)),las=2,cex.axis=.65)
  for(i in seq_len(nrow(t))) for(j in seq_len(ncol(t))) text(j,i,sprintf("%.2f",t[i,j]),cex=.65)
})
figure("clinical_associations",function() {
  t <- rbind(p,subset(gene,marker=="residual"))
  forest(data.frame(target=t$target,estimate=t$or,lo=t$low,hi=t$high),"Residual associations with pCR",1)
})
figure("adjustment_and_gene_omission",function() {
  s <- subset(tab(9,"proliferation_sensitivity"),marker=="residual" & type=="program")
  o <- subset(tab(9,"leave_one_gene_out_associations"),marker=="residual" & grepl("HORMAD1",target))
  t <- rbind(s,o)
  forest(data.frame(target=paste(t$target,t$adjustment),estimate=t$or,lo=t$low,hi=t$high),
    "Residual associations across adjustment and gene omission",1)
})
if (!is.null(bootstrap)) figure("bootstrap_uncertainty",function() {
  par(mfrow=c(1,2),mar=c(4,9,3,1))
  t <- bootstrap
  plot(t$original,seq_len(nrow(t)),xlim=range(c(0,t$low,t$high),finite=TRUE),yaxt="n",pch=19,
    xlab="Log odds ratio",ylab="",main="Patient bootstrap")
  axis(2,seq_len(nrow(t)),label(t$target),las=1,cex.axis=.7)
  segments(t$low,seq_len(nrow(t)),t$high,seq_len(nrow(t)))
  abline(v=0,lty=2)
  t <- subset(power,alpha<.05)
  barplot(t$odds_ratio,horiz=TRUE,names.arg=paste(label(t$target),t$power),las=1,cex.names=.53,
    main="Detectable odds ratios",xlab="Odds ratio",col="#25747D")
  mtext(paste("Smallest conditional Holm P",formatC(min(null$holm),digits=3,format="f")),side=3,line=.1,cex=.65)
})
if (!is.null(simulation)) figure("simulation_method_comparison",function() {
  t <- subset(simulation,scoring=="rank")
  par(mar=c(4,13,3,1))
  plot(t$mean_rejection_difference,seq_len(nrow(t)),xlim=range(c(0,t$mean_rejection_difference+2*t$mcse_rejection_difference,
    t$mean_rejection_difference-2*t$mcse_rejection_difference)),yaxt="n",pch=19,
    xlab="Residual minus conventional rejection probability",ylab="",main="Simulation comparison")
  axis(2,seq_len(nrow(t)),label(paste(t$scenario,t$program)),las=1,cex.axis=.58)
  segments(t$mean_rejection_difference-1.96*t$mcse_rejection_difference,seq_len(nrow(t)),
    t$mean_rejection_difference+1.96*t$mcse_rejection_difference,seq_len(nrow(t)))
  abline(v=0,lty=2)
})
figure("prediction_performance",function() {
  par(mfrow=c(1,3))
  for(n in c("auc","brier","log_loss")) boxplot(pred[[n]]~pred$model,xlab="Prediction model",ylab=label(n),
    col="#B4DADD",main="Repeated outer validation")
})
figure("external_expression",function() {
  par(mfrow=c(1,2),mar=c(8,4,3,1))
  t <- subset(external,type=="common universe rank score")
  plot_labels <- c(meiotic_cohesin="Meiotic and\ncohesin",homologous_recombination="Homologous\nrecombination",somatic_cohesin="Somatic\ncohesin")
  barplot(rbind(t$neotrip_median,t$edinburgh_median),beside=TRUE,names.arg=plot_labels[t$target],las=1,
    col=c("#25747D","#DA904D"),cex.names=.7,main="Common universe ranks",ylab="Median paired change")
  legend("bottomright",c("NeoTRIP","Edinburgh NEO"),fill=c("#25747D","#DA904D"),bty="o",bg="white",cex=.65)
  sc <- tab(11,"single_cell_scoring_agreement")
  plot(sc$median_pseudobulk,sc$median_ucell,pch=19,col=ifelse(sc$cohort=="BioKey","#DA904D","#25747D"),
    xlab="Median pseudobulk change",ylab="Median UCell change",main="Single cell compartments")
  abline(h=0,v=0,lty=2)
  legend("bottomright",c("GSE263995","BioKey"),col=c("#25747D","#DA904D"),pch=19,bty="n",cex=.7)
})
