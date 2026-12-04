args <- commandArgs(trailingOnly=TRUE)
file <- if (length(args)>=1L) args[1] else "results/candidate_response/candidate_simulation_method_comparison.tsv"
figure <- if (length(args)>=2L) args[2] else "figures/candidate_response/standardized_simulation_comparison.pdf"
d <- read.delim(file)
d <- subset(d,scoring=="baseline_z")
stopifnot(nrow(d)==21,all(d$successful==500))
lo <- d$mean_rejection_difference-1.96*d$mcse_rejection_difference
hi <- d$mean_rejection_difference+1.96*d$mcse_rejection_difference
dir.create(dirname(figure),recursive=TRUE,showWarnings=FALSE)
pdf(figure,width=10,height=6)
par(mar=c(4.5,15,3,1))
i <- seq_len(nrow(d))
plot(d$mean_rejection_difference,i,xlim=range(c(0,lo,hi)),yaxt="n",pch=19,
  xlab="Residual minus conventional rejection probability",ylab="",main="Standardized expression simulation")
axis(2,i,gsub("_"," ",paste(d$scenario,d$program)),las=1,cex.axis=.65)
abline(v=0,lty=2,col="grey55")
segments(lo,i,hi,i,col="#25747D",lwd=1.5)
invisible(dev.off())
