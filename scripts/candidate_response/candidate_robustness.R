source("scripts/candidate_response/candidate_response.R")
output <- "results/candidate_response"
cache <- "data/processed/candidate_response"
dir.create(output,recursive=TRUE,showWarnings=FALSE)
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
save10 <- function(x,n) write.table(x,file.path(output,paste0("candidate_",n,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE,na="")
fit <- readRDS("data/processed/candidate_response/candidate_expected_response.rds")
program <- rownames(score$primary)
clinical <- align(read("metadata/neotrip_pair_manifest_v1.tsv"))
y <- clinical$pcr_num
adj <- cbind(arm=arm,as.matrix(x[,grep("^(baseline|delta)_(cancer_epithelial|stromal_fraction|immune_fraction)$",names(x))])/10,
  scale(x[,c("baseline_proliferation","delta_proliferation")]))
design <- function(z, index=seq_along(y), residual=NULL) {
  d <- cbind(intercept=1,adj[index,,drop=FALSE],target_baseline=scale(z$b[index]))
  if (!is.null(residual)) d <- cbind(d,marker=scale(residual))
  d
}
estimate <- function(d, y, uncertainty=FALSE) {
  m <- glm.fit(d,y,family=binomial())
  if (!m$converged || m$rank!=ncol(d) || any(!is.finite(m$coefficients))) stop("Unstable logistic fit")
  beta <- tail(m$coefficients,1)
  if (!uncertainty) return(beta)
  se <- sqrt(tail(diag(chol2inv(qr.R(m$qr))),1))
  c(beta=unname(beta),se=se,p=2*pnorm(-abs(beta/se)))
}
if (!length(commandArgs(TRUE)) || "null" %in% commandArgs(TRUE)) {
  set.seed(80732)
  tab <- do.call(rbind,lapply(program,function(n) {
    z <- fit[[n]]
    d <- design(z,residual=z$residual)
    original <- estimate(d,y,TRUE)
    probability <- glm.fit(design(z),y,family=binomial())$fitted.values
    null <- replicate(10000,tryCatch(suppressWarnings({
      cf <- estimate(d,rbinom(length(y),1,probability),TRUE)
      abs(cf["beta"]/cf["se"])
    }),error=function(e) NA_real_))
    data.frame(target=n,wald_p=original["p"],conditional_p=(1+sum(null>=abs(original["beta"]/original["se"]),na.rm=TRUE))/(1+sum(is.finite(null))),
      successful=sum(is.finite(null)),failed=sum(!is.finite(null)))
  }))
  tab$holm <- p.adjust(tab$conditional_p,"holm")
  save10(tab,"conditional_null_results")
  ses <- vapply(program,function(n) estimate(design(fit[[n]],residual=fit[[n]]$residual),y,TRUE)["se"],numeric(1))
  grid <- expand.grid(target=program,odds_ratio=c(1.25,1.5,1.75,2,2.5,3,1/c(1.25,1.5,1.75,2,2.5,3)),
    alpha=c(.05,.05/length(program)),stringsAsFactors=FALSE)
  grid$se <- ses[grid$target]
  grid$n <- length(y)
  grid$events <- sum(y)
  grid$power <- pnorm(-qnorm(1-grid$alpha/2)-abs(log(grid$odds_ratio))/grid$se) +
    pnorm(-qnorm(1-grid$alpha/2)+abs(log(grid$odds_ratio))/grid$se)
  save10(grid,"power")
  mde <- expand.grid(target=program,power=c(.8,.9),alpha=c(.05,.05/length(program)),stringsAsFactors=FALSE)
  mde$odds_ratio <- exp(mapply(function(a,p,s) uniroot(function(b)
    pnorm(-qnorm(1-a/2)-b/s)+pnorm(-qnorm(1-a/2)+b/s)-p,c(0,20))$root,
    mde$alpha,mde$power,ses[mde$target]))
  mde$reciprocal_or <- 1/mde$odds_ratio
  save10(mde,"minimum_detectable_effects")
}
if ("bootstrap" %in% commandArgs(TRUE)) {
  set.seed(80731)
  draws <- replicate(1000,sample.int(length(y),replace=TRUE))
  targets <- c(program,intersect("HORMAD1",names(fit)))
  requested <- intersect(commandArgs(TRUE),targets)
  for (n in if (length(requested)) requested else targets) {
    z <- fit[[n]]
    batches <- if ("tail" %in% commandArgs(TRUE)) 20:14 else seq_len(20)
    for (batch in batches) {
      file <- file.path(cache,sprintf("bootstrap_%s_%02d.rds",n,batch))
      if (file.exists(file)) next
      ids <- (batch-1)*50+seq_len(50)
      rows <- lapply(ids,function(i) {
        ix <- draws[,i]
        tryCatch(suppressWarnings({
          expected <- fit_response(z$b,z$change,ix)
          data.frame(target=n,replicate=i,beta=estimate(design(z,ix,z$change[ix]-expected[,3]),y[ix]),failure="")
        }),error=function(e) data.frame(target=n,replicate=i,beta=NA_real_,failure=conditionMessage(e)))
      })
      saveRDS(do.call(rbind,rows),file)
    }
  }
  all <- do.call(rbind,lapply(list.files(cache,"^bootstrap_.*rds$",full.names=TRUE),readRDS))
  stopifnot(!anyDuplicated(all[,c("target","replicate")]))
  if (!all(targets %in% names(table(all$target))) || !all(table(all$target)==1000L)) quit(save="no",status=0)
  failures <- all[!is.finite(all$beta),]
  if (!nrow(failures)) failures <- data.frame(target=targets,replicate=NA_integer_,beta=NA_real_,failure="No failed fits")
  save10(failures,"bootstrap_failures")
  tab <- do.call(rbind,lapply(split(all,all$target),function(a) {
    n <- a$target[1]
    z <- fit[[n]]
    v <- a$beta[is.finite(a$beta)]
    ci <- if (length(v)) quantile(v,c(.025,.975)) else c(NA_real_,NA_real_)
    data.frame(target=n,original=estimate(design(z,residual=z$residual),y),mean=mean(v),
      median=median(v),se=sd(v),low=ci[1],high=ci[2],successful=length(v),failed=nrow(a)-length(v))
  }))
  save10(tab,"bootstrap_intervals")
}
