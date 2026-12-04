source("scripts/candidate_response/candidate_response.R")
folder <- "."
cache <- "data/processed/candidate_response/prediction"
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
load_fold <- function(x) read(paste0("metadata/prediction/stage07_",x,"_folds_v1.tsv"))
outer7 <- load_fold("outer")
cross7 <- load_fold("residual_crossfit")
tune7 <- load_fold("expected_tuning")
inner7 <- load_fold("classifier_inner")
y <- align(read("metadata/neotrip_pair_manifest_v1.tsv"))$pcr_num
cb <- t(score$primary[,p$baseline_sample_id,drop=FALSE])
cd <- t(score$primary[,p$d1c2_sample_id,drop=FALSE])-cb
comp <- grep("^(baseline|delta)_(cancer_epithelial|stromal_fraction|immune_fraction)$",names(x),value=TRUE)
p0 <- cbind(arm=arm,as.matrix(x[,c(comp,"baseline_proliferation","delta_proliferation")]))
hallmark <- setdiff(grep("^(baseline|delta)_",names(x),value=TRUE),colnames(p0))
p1 <- cbind(p0,as.matrix(x[,hallmark,drop=FALSE]))
split_rows <- function(data,r,k) data[data[["repeat"]]==r & data$outer_fold==k,,drop=FALSE]
for (r in 1:10) for (k in 1:5) {
  file <- file.path(cache,sprintf("split_%02d_%02d.rds",r,k))
  if (file.exists(file)) next
  o <- align(outer7[outer7[["repeat"]]==r,])
  te <- which(o$outer_fold==k)
  tr <- which(o$outer_fold!=k)
  cf0 <- split_rows(cross7,r,k)
  cf <- cf0$residual_fold[match(p$patient_id[tr],cf0$patient_id)]
  tu <- split_rows(tune7,r,k)
  it <- split_rows(inner7,r,k)
  ids <- it$inner_fold[match(p$patient_id[tr],it$patient_id)]
  stopifnot(!anyNA(c(cf,ids)),length(intersect(tr,te))==0)
  rr <- cb*NA_real_
  for (j in seq_len(ncol(cb))) {
    dm <- cbind(base,target_baseline=cb[,j])
    for (f in 0:5) {
      train <- if (f==0) tr else tr[cf!=f]
      test <- if (f==0) te else tr[cf==f]
      lookup <- tu[tu$residual_fold==f,]
      innerid <- lookup$tuning_fold[match(p$patient_id[train],lookup$patient_id)]
      stopifnot(!anyNA(innerid),!length(intersect(train,test)),!length(intersect(train,te)))
      g <- glmnet::cv.glmnet(dm[train,,drop=FALSE],cd[train,j],alpha=0,family="gaussian",
        foldid=innerid,nfolds=5,type.measure="mse",nlambda=100,lambda.min.ratio=1e-4)
      rr[test,j] <- cd[test,j]-predict(g,dm[test,,drop=FALSE],s="lambda.1se")
    }
    rr[,j] <- (rr[,j]-mean(rr[tr,j]))/sd(rr[tr,j])
  }
  stopifnot(all(is.finite(rr)))
  models <- list(P0=p0,P1=p1,P2=cbind(p1,cb,cd),P3=cbind(p1,cb,rr),P4=cbind(p1,cb,cd,rr))
  pred <- lapply(names(models),function(n) {
    d <- models[[n]]
    g <- glmnet::cv.glmnet(d[tr,,drop=FALSE],y[tr],alpha=0,family="binomial",foldid=ids,
      nfolds=5,type.measure="deviance",nlambda=100,lambda.min.ratio=1e-4)
    data.frame(repetition=r,fold=k,index=te,y=y[te],model=n,
      probability=as.numeric(predict(g,d[te,,drop=FALSE],s="lambda.1se",type="response")),
      lambda=g$lambda.1se)
  })
  saveRDS(do.call(rbind,pred),file)
}
all <- do.call(rbind,lapply(list.files(cache,"rds$",full.names=TRUE),readRDS))
metric <- function(d) {
  pp <- pmax(1e-12,pmin(1-1e-12,d$probability))
  n1 <- sum(d$y)
  n0 <- nrow(d)-n1
  data.frame(repetition=d$repetition[1],model=d$model[1],n=nrow(d),
    auc=(sum(rank(pp)[d$y==1])-n1*(n1+1)/2)/(n1*n0),
    brier=mean((d$y-pp)^2),log_loss=-mean(d$y*log(pp)+(1-d$y)*log1p(-pp)))
}
metrics <- do.call(rbind,lapply(split(all,list(all$repetition,all$model)),metric))
stopifnot(nrow(metrics)==50,all(metrics$n==150),all(table(all$repetition,all$model,all$index)==1))
pairs <- list(c("P1","P0"),c("P2","P1"),c("P3","P1"),c("P3","P2"),c("P4","P2"))
differences <- do.call(rbind,lapply(pairs,function(pair) {
  a <- metrics[metrics$model==pair[1],]
  b <- metrics[metrics$model==pair[2],]
  b <- b[match(a$repetition,b$repetition),]
  d <- a[,c("auc","brier","log_loss")]-b[,c("auc","brier","log_loss")]
  do.call(rbind,lapply(names(d),function(n) data.frame(model=pair[1],comparison=pair[2],metric=n,
    mean=mean(d[[n]]),repeat_sd=sd(d[[n]]),repeat_min=min(d[[n]]),repeat_max=max(d[[n]]))))
}))
diagnostics <- aggregate(lambda~repetition+fold+model,all,unique)
diagnostics$training_test_overlap <- 0L
diagnostics$complete_training_crossfit <- TRUE
results <- "results/candidate_response"
for (n in c("performance","metric_differences","diagnostics"))
  write.table(switch(n,performance=metrics,metric_differences=differences,diagnostics=diagnostics),
    file.path(results,paste0("candidate_prediction_",n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
