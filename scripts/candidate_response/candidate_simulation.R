source("scripts/candidate_response/candidate_response.R")
folder <- "data/processed/candidate_response"
cache <- file.path(folder,"checkpoints","simulation")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
settings <- yaml::read_yaml("metadata/candidate_response/candidate_robustness_spec_v1.yml")
programs <- yaml::read_yaml("metadata/candidate_response/candidate_expression_spec_v1.yml")$programs
raw <- read.delim(gzfile("data/raw/geo/GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples.txt.gz"),
  check.names=FALSE,quote="",comment.char="",colClasses=c(rep("character",3),rep("numeric",401)))
m <- as.matrix(raw[,-(1:3)])
rownames(m) <- raw$HGNC_approved_symbol
n <- nrow(x)
cases <- data.frame(scenario=c("null","moderate","strong","composition","proliferation","dominant_gene","weak_members"),
  log_or=c(0,log(1.5),log(2),0,0,log(1.5),log(1.5)),stringsAsFactors=FALSE)
cal <- lapply(programs,function(g) {
  observed <- intersect(g,rownames(m))
  b <- t(m[observed,p$baseline_sample_id])
  f <- t(m[observed,p$d1c2_sample_id])
  if (length(observed)<length(g)) {
    b <- cbind(b,missing_gene=rep(0,nrow(b)))
    f <- cbind(f,missing_gene=rep(0,nrow(f)))
  }
  sb <- apply(b,2,sd)
  sdif <- apply(f-b,2,sd)
  sb[sb<=1e-8] <- median(sb[sb>1e-8])/10
  sdif[sdif<=1e-8] <- median(sdif[sdif>1e-8])/10
  list(b=b,delta=f-b,b_sd=sb,d_sd=sdif)
})
rm(raw,m)
fold5 <- (fold-1)%%5+1
grid <- c(.001,.01,.1,1,10)
ridge_grid <- function(x,y,test) {
  center <- colMeans(x)
  spread <- apply(x,2,sd)
  spread[spread<1e-8] <- 1
  a <- sweep(sweep(x,2,center,"-"),2,spread,"/")
  b <- sweep(sweep(test,2,center,"-"),2,spread,"/")
  e <- eigen(crossprod(a)/nrow(a),symmetric=TRUE)
  co <- crossprod(e$vectors,crossprod(a,y-mean(y))/nrow(a))
  b %*% e$vectors %*% (as.numeric(co)/outer(e$values,grid,"+")) + mean(y)
}
score_split <- function(b, f, train) {
  center <- colMeans(b[train,,drop=FALSE])
  spread <- apply(b[train,,drop=FALSE],2,sd)
  stopifnot(all(is.finite(spread)), all(spread>0))
  score <- function(m) rowMeans(sweep(sweep(m,2,center,"-"),2,spread,"/"))
  bv <- score(b)
  list(baseline=bv, change=score(f)-bv, center=center, spread=spread)
}
fit_split <- function(b,f,a,covariates,k) {
  te <- which(fold5==k)
  tr <- which(fold5!=k)
  design <- function(z) cbind(a,z$baseline,covariates)
  loss <- vapply(setdiff(1:5,k),function(j) {
    ii <- tr[fold5[tr]!=j]
    jj <- tr[fold5[tr]==j]
    z <- score_split(b,f,ii)
    dm <- design(z)
    colMeans((ridge_grid(dm[ii,,drop=FALSE],z$change[ii],dm[jj,,drop=FALSE])-z$change[jj])^2)
  },numeric(length(grid)))
  mu <- rowMeans(loss)
  kmin <- which.min(mu)
  use <- max(which(mu<=mu[kmin]+sd(loss[kmin,])/sqrt(ncol(loss))))
  z <- score_split(b,f,tr)
  dm <- design(z)
  probes <- rbind(rep(0,ncol(dm)),diag(ncol(dm)))
  list(test=te,baseline=z$baseline[te],change=z$change[te],
    expected=ridge_grid(dm[tr,,drop=FALSE],z$change[tr],dm[te,,drop=FALSE])[,use],
    model=ridge_grid(dm[tr,,drop=FALSE],z$change[tr],probes)[,use],
    center=z$center,spread=z$spread,tuning=loss,lambda=grid[use])
}
zscore <- function(x) as.numeric(scale(x))
evaluate <- function(d,y,proxy,latent,beta) {
  f <- suppressWarnings(glm.fit(cbind(d,proxy=proxy),y,family=binomial()))
  if (!f$converged || f$rank!=ncol(d)+1L) stop("Logistic model failed")
  b <- unname(tail(f$coefficients,1))
  se <- sqrt(tail(diag(chol2inv(qr.R(f$qr))),1))
  c(beta=b,latent_cor=cor(proxy,latent),error=b-beta,covered=as.numeric(abs(b-beta)<=1.96*se),p=2*pnorm(-abs(b/se)))
}
simulate <- function(s,replicate) {
  set.seed(settings$simulation_seed+s*100000+replicate)
  source <- sample.int(n,replace=TRUE)
  comp <- zscore(x$delta_cancer_epithelial[source])
  prol <- zscore(x$delta_proliferation[source])
  a <- arm[source]
  l <- rnorm(n)
  u <- rnorm(n)
  beta <- cases$log_or[s]
  eta <- beta*l + .25*a + .35*comp + .35*prol + .15*u
  intercept <- uniroot(function(z) mean(plogis(z+eta))-.42,c(-10,10))$root
  y <- rbinom(n,1,plogis(intercept+eta))
  rows <- list()
  for (name in names(cal)) {
    c <- cal[[name]]
    g <- ncol(c$b)
    w <- rep(.45,g)
    if (s==6L) w <- c(1.4,rep(.04,g-1))
    if (s==7L) w <- rep(.12,g)
    raw_b <- c$b[source,,drop=FALSE]
    raw_d <- c$delta[source,,drop=FALSE]
    if (s==7L) for (j in seq_len(g)) raw_d[,j] <- sample(raw_d[,j])
    raw_d <- raw_d + outer(l,w*c$d_sd) + outer(comp,c$d_sd*(if(s==4L) .8 else .15)) +
      outer(prol,c$d_sd*(if(s==5L) .8 else .15))
    eb <- sweep(matrix(rnorm(n*g),n),2,.15*c$b_sd,"*")
    ef <- .5*eb+sweep(matrix(rnorm(n*g),n),2,sqrt(.75)*.15*c$b_sd,"*")
    b <- raw_b+eb
    f <- raw_b+raw_d+ef
    bv <- delta <- r <- numeric(n)
    for (k in 1:5) {
      z <- fit_split(b,f,a,base[source,-1,drop=FALSE],k)
      bv[z$test] <- z$baseline
      delta[z$test] <- z$change
      r[z$test] <- z$change-z$expected
    }
    adjust <- cbind(1,a,zscore(bv),comp,prol)
    for (form in c("change","residual")) {
      value <- evaluate(adjust,y,zscore(if(form=="change") delta else r),l,beta)
      rows[[length(rows)+1L]] <- data.frame(scenario=cases$scenario[s],replicate=replicate,
        program=name,genes=g,scoring="baseline_z",model=form,as.list(value))
    }
  }
  do.call(rbind,rows)
}
results <- "results/candidate_response/standardized_simulation"
dir.create(results,recursive=TRUE,showWarnings=FALSE)
dump <- function(d,n) write.table(d,file.path(results,paste0("candidate_simulation_",n,".tsv")),
  sep="\t",quote=FALSE,row.names=FALSE,na="")
set.seed(settings$simulation_seed)
test_b <- matrix(rnorm(n*3),n)
test_f <- test_b+matrix(rnorm(n*3),n)
checks <- do.call(rbind,lapply(1:5,function(k) {
  hold <- fold5==k
  b <- test_b
  f <- test_f
  b[hold,] <- b[hold,]+100
  f[hold,] <- f[hold,]-100
  before <- fit_split(test_b,test_f,arm,base,k)
  after <- fit_split(b,f,arm,base,k)
  fields <- c("center","spread","tuning","lambda","model")
  same <- vapply(fields,function(field) identical(before[[field]],after[[field]]),logical(1))
  data.frame(fold=k,check=fields,passed=same)
}))
stopifnot(all(checks$passed),nrow(simulate(1,1))==6)
write.table(checks,file.path(results,"fold_isolation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if ("smoke" %in% commandArgs(TRUE)) quit(save="no")
cases$genes <- "9,10,3"
cases$replicates <- settings$simulation_replicates
cases$scaling <- "Baseline gene parameters estimated separately within each training split"
cases$folds <- 5
dump(cases,"scenarios")
for (s in seq_len(nrow(cases))) for (batch in seq_len(10)) {
  file <- file.path(cache,sprintf("scenario_%02d_%02d.rds",s,batch))
  if (file.exists(file)) next
  ids <- (batch-1)*50+seq_len(50)
  rows <- lapply(ids,function(i) tryCatch(list(result=simulate(s,i)),error=function(e)
    list(failure=data.frame(scenario=cases$scenario[s],replicate=i,reason=conditionMessage(e)))))
  saveRDS(rows,file)
}
all <- unlist(lapply(list.files(cache,"rds$",full.names=TRUE),readRDS),recursive=FALSE)
failed <- do.call(rbind,lapply(all,"[[","failure"))
if (!is.null(failed)) dump(failed,"failures") else
  dump(data.frame(scenario=cases$scenario,failed_replicates=0L,reason="No failed fits"),"failures")
d <- do.call(rbind,lapply(all,"[[","result"))
d$q <- ave(d$p,d$scenario,d$replicate,d$scoring,d$model,FUN=function(p) p.adjust(p,"BH"))
performance <- do.call(rbind,lapply(split(d,list(d$scenario,d$program,d$scoring,d$model),drop=TRUE),function(v)
  data.frame(v[1,c("scenario","program","scoring","model")],successful=nrow(v),latent_correlation=mean(v$latent_cor),
    latent_coefficient_bias=mean(v$error),coefficient_rmse=sqrt(mean(v$error^2)),coverage=mean(v$covered),
    rejection=mean(v$p<.05),bh_rejection=mean(v$q<.05))))
delta <- merge(d[d$model=="residual",],d[d$model=="change",],
  by=c("scenario","replicate","program","scoring"),suffixes=c("_residual","_change"))
paired <- do.call(rbind,lapply(split(delta,list(delta$scenario,delta$program,delta$scoring),drop=TRUE),function(v) {
  q <- as.integer(v$p_residual<.05)-as.integer(v$p_change<.05)
  data.frame(v[1,c("scenario","program","scoring")],successful=nrow(v),
    mean_rejection_difference=mean(q),mcse_rejection_difference=sd(q)/sqrt(length(q)),
    mean_recovery_difference=mean(v$latent_cor_residual-v$latent_cor_change),
    mean_squared_error_difference=mean(v$error_residual^2-v$error_change^2))
}))
dump(performance,"performance")
dump(paired,"method_comparison")
uncertainty <- transform(performance,mcse_rejection=sqrt(rejection*(1-rejection)/successful),
  mcse_coverage=sqrt(coverage*(1-coverage)/successful))
dump(uncertainty,"monte_carlo_uncertainty")
