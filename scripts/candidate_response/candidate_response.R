if (dir.exists("renv/library/windows/R-4.5/x86_64-w64-mingw32"))
  .libPaths(c("renv/library/windows/R-4.5/x86_64-w64-mingw32", .libPaths()))
read <- function(file) read.delim(file, check.names = FALSE)
out <- "results/candidate_response"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, name) write.table(x, file.path(out, paste0("candidate_", name, ".tsv")),
  sep = "\t", row.names = FALSE, quote = FALSE, na = "")
score_path <- "data/processed/candidate_response/candidate_scores.rds"
if (!file.exists(score_path)) stop("Generate candidate scores with scripts/candidate_response/candidate_expression.R")
score <- readRDS(score_path)
p <- score$pairs
align <- function(x) x[match(p$patient_id,x$patient_id), , drop = FALSE]
x <- align(read("data/processed/pathways/neotrip_model_inputs_blinded_v1.tsv"))
spec <- yaml::read_yaml("metadata/modeling/stage04_model_spec_v1.yml")
outer <- align(read("metadata/modeling/stage04_outer_folds_v1.tsv"))
inner <- read("metadata/modeling/stage04_inner_folds_v1.tsv")
stopifnot(identical(x$arm,p$arm), identical(outer$patient_id,p$patient_id))
arm <- as.integer(p$arm == "CT/A")
base <- cbind(arm=arm, as.matrix(x[,setdiff(spec$predictors,"arm")]))
fold <- outer$outer_fold
fit_response <- function(b, change, index = seq_len(nrow(x))) {
  expected <- matrix(NA_real_, length(index), 3, dimnames = list(NULL,c("intercept_only","arm_only","full_ridge")))
  dm <- cbind(base, target_baseline=b)[index,,drop=FALSE]
  y <- change[index]
  for (k in sort(unique(fold[index]))) {
    test <- which(fold[index] == k)
    train <- which(fold[index] != k)
    lookup <- inner[inner$outer_fold == k,]
    f <- lookup$inner_fold[match(p$patient_id[index[train]],lookup$patient_id)]
    stopifnot(!anyNA(f), !length(intersect(index[test], index[train])))
    model <- glmnet::cv.glmnet(dm[train,,drop=FALSE],y[train],family=spec$model_family,
      alpha=spec$alpha,intercept=TRUE,standardize=TRUE,type.measure=spec$type_measure,
      nlambda=spec$nlambda,lambda.min.ratio=spec$lambda_min_ratio,foldid=f,
      nfolds=spec$inner_folds,grouped=TRUE,alignment=spec$cv_alignment)
    expected[test,1] <- mean(y[train])
    expected[test,2] <- ave(y[train],dm[train,"arm"])[match(dm[test,"arm"],dm[train,"arm"])]
    expected[test,3] <- predict(model,dm[test,,drop=FALSE],s=spec$lambda_rule)
  }
  stopifnot(all(is.finite(expected)))
  expected
}
fit_secondary <- function(genes) {
  g <- score$genes[genes,,drop=FALSE]
  raw_b <- t(g[,p$baseline_sample_id,drop=FALSE])
  raw_d <- t(g[,p$d1c2_sample_id,drop=FALSE])
  transforms <- function(train) {
    mu <- colMeans(raw_b[train,,drop=FALSE])
    sig <- apply(raw_b[train,,drop=FALSE],2,sd)
    stopifnot(all(sig>0))
    average <- function(z) rowMeans(sweep(sweep(z,2,mu,"-"),2,sig,"/"))
    b <- average(raw_b)
    d <- average(raw_d)
    list(b=b,d=d,y=d-b,design=cbind(base,target_baseline=b))
  }
  b <- d <- numeric(nrow(x))
  e <- matrix(NA_real_,nrow(x),3,dimnames=list(NULL,c("intercept_only","arm_only","full_ridge")))
  for (k in sort(unique(fold))) {
    test <- which(fold==k)
    train <- which(fold!=k)
    outer_z <- transforms(train)
    lookup <- inner[inner$outer_fold==k,]
    fid <- lookup$inner_fold[match(p$patient_id[train],lookup$patient_id)]
    outer_fit <- glmnet::glmnet(outer_z$design[train,,drop=FALSE],outer_z$y[train],
      alpha=0,nlambda=spec$nlambda,lambda.min.ratio=spec$lambda_min_ratio)
    lambda <- outer_fit$lambda
    loss <- vapply(sort(unique(fid)),function(j) {
      ii <- train[fid!=j]
      jj <- train[fid==j]
      z <- transforms(ii)
      fit <- glmnet::glmnet(z$design[ii,,drop=FALSE],z$y[ii],alpha=0,lambda=lambda)
      colMeans((predict(fit,z$design[jj,,drop=FALSE],s=lambda)-z$y[jj])^2)
    },numeric(length(lambda)))
    mu <- rowMeans(loss)
    smallest <- which.min(mu)
    use <- min(which(mu<=mu[smallest]+sd(loss[smallest,])/sqrt(ncol(loss))))
    b[test] <- outer_z$b[test]
    d[test] <- outer_z$d[test]
    e[test,1] <- mean(outer_z$y[train])
    e[test,2] <- ave(outer_z$y[train],arm[train])[match(arm[test],arm[train])]
    e[test,3] <- predict(outer_fit,outer_z$design[test,,drop=FALSE],s=lambda[use])
  }
  list(b=b,d=d,change=d-b,expected=e,residual=d-b-e[,3])
}
main <- function() {
  targets <- rbind(score$primary, score$genes, score$secondary, do.call(rbind,score$loo))
  ids <- c(rownames(score$primary), rownames(score$genes), paste0(rownames(score$secondary),"__z"), names(score$loo))
  type <- rep(c("program","gene","secondary","omission"),c(nrow(score$primary),nrow(score$genes),nrow(score$secondary),length(score$loo)))
  rownames(targets) <- ids
  checkpoint <- "data/processed/candidate_response/candidate_expected_response.rds"
  fits <- if (file.exists(checkpoint)) readRDS(checkpoint) else lapply(ids,function(id) {
    if (endsWith(id,"__z")) return(list())
    b <- as.numeric(targets[id,p$baseline_sample_id])
    d <- as.numeric(targets[id,p$d1c2_sample_id])
    change <- d - b
    e <- fit_response(b,change)
    list(b=b,d=d,change=change,expected=e,residual=change-e[,3])
  })
  names(fits) <- ids
  for (n in names(score$membership)) {
    id <- paste0(n,"__z")
    if (!isTRUE(fits[[id]]$training_gene_scaling)) {
      fits[[id]] <- fit_secondary(score$membership[[n]])
      fits[[id]]$training_gene_scaling <- TRUE
    }
  }
  fits <- lapply(fits,function(z) {
    z$residual_z <- setNames(as.numeric(scale(z$residual)),p$patient_id)
    names(z$residual) <- p$patient_id
    z
  })
  perf <- do.call(rbind,lapply(ids,function(id) {
    z <- fits[[id]]
    e <- z$change - z$expected
    data.frame(target=id, method=colnames(e), n=length(z$change), rmse=sqrt(colMeans(e^2)),
      mae=colMeans(abs(e)), r_squared=1-colSums(e^2)/sum((z$change-mean(z$change))^2))
  }))
  save_table(perf,"expected_response_performance")
  dir.create("data/processed/candidate_response",showWarnings=FALSE)
  saveRDS(fits,"data/processed/candidate_response/candidate_expected_response.rds")
  clinical <- align(read("metadata/neotrip_pair_manifest_v1.tsv"))
  y <- clinical$pcr_num
  stopifnot(sum(y==1)==63,sum(y==0)==87,identical(clinical$arm,p$arm))
  comp <- grep("^(baseline|delta)_(cancer_epithelial|stromal_fraction|immune_fraction)$",names(x),value=TRUE)
  e2f <- c("baseline_proliferation","delta_proliferation")
  dr <- c("baseline_dna_repair","delta_dna_repair")
  g2m <- NULL
  hpath <- "data/processed/candidate_response/candidate_hallmark_scores.tsv"
  if (file.exists(hpath)) {
    h <- align(read(hpath))
    g2m <- scale(h[,c("baseline_g2m","delta_g2m")])
  }
  assoc <- comparisons <- diagnostic <- equivalence <- interaction <- list()
  for (i in seq_along(ids)) {
    id <- ids[i]
    z <- fits[[id]]
    common <- data.frame(y=y,arm=arm,target_baseline=as.numeric(scale(z$b)))
    composition <- as.data.frame(x[,comp]/10)
    expr <- as.data.frame(scale(x[,e2f]))
    covars <- list(full=cbind(common,composition,expr))
    if (type[i] %in% c("program","gene")) {
      covars$baseline <- common
      covars$composition <- cbind(common,composition)
      covars$dna_repair <- cbind(covars$full,scale(x[,dr]))
      if (!is.null(g2m)) covars$g2m <- cbind(common,composition,g2m)
      if (file.exists(hpath) && all(c("baseline_e2f_no_overlap","delta_e2f_no_overlap") %in% names(h)))
        covars$e2f_no_overlap <- cbind(common,composition,scale(h[,c("baseline_e2f_no_overlap","delta_e2f_no_overlap")]))
      if (file.exists(hpath) && all(c("baseline_dna_no_overlap","delta_dna_no_overlap") %in% names(h)))
        covars$dna_repair_no_overlap <- cbind(covars$full,scale(h[,c("baseline_dna_no_overlap","delta_dna_no_overlap")]))
    }
    for (setting in names(covars)) {
      dat <- covars[[setting]]
      m0 <- glm(y~.,data=dat,family=binomial())
      models <- list()
      for (form in c("residual","d1c2","change")) {
        dat$marker <- as.numeric(scale(z[[form_map[form]]]))
        warn <- character()
        m <- withCallingHandlers(glm(y~.,data=dat,family=binomial()),warning=function(w) {
          warn <<- c(warn,conditionMessage(w))
          invokeRestart("muffleWarning")
        })
        models[[form]] <- m
        cf <- coef(summary(m))["marker",]
        lr <- anova(m0,m,test="Chisq")$`Pr(>Chi)`[2]
        assoc[[length(assoc)+1]] <- data.frame(target=id,type=type[i],adjustment=setting,marker=form,
          n=nobs(m),events=sum(y),beta=cf[1],se=cf[2],or=exp(cf[1]),low=exp(cf[1]-1.96*cf[2]),
          high=exp(cf[1]+1.96*cf[2]),p=cf[4],lr_p=lr,aic=AIC(m),bic=BIC(m),aic_null=AIC(m0),bic_null=BIC(m0))
        if (setting=="full") {
          design <- model.matrix(m)[,-1,drop=FALSE]
          v <- lm(design[,"marker"]~.,data=as.data.frame(design[,colnames(design)!="marker",drop=FALSE]))
          diagnostic[[length(diagnostic)+1]] <- data.frame(target=id,marker=form,rank=m$rank,
            columns=ncol(model.matrix(m)),converged=m$converged,condition=kappa(scale(design),exact=TRUE),
            marker_vif=1/(1-summary(v)$r.squared),max_cook=max(cooks.distance(m)),
            min_probability=min(fitted(m)),max_probability=max(fitted(m)),warning=paste(warn,collapse=" | "))
        }
      }
      if (setting=="full") equivalence[[i]] <- data.frame(target=id,
        max_fitted_difference=max(abs(fitted(models$d1c2)-fitted(models$change))),
        loglik_difference=as.numeric(logLik(models$d1c2)-logLik(models$change)))
    }
    if (type[i]=="program") {
      dat <- covars$full
      dat$marker <- as.numeric(scale(z$residual))
      m <- glm(y~.+arm:marker,data=dat,family=binomial())
      cf <- coef(summary(m))["arm:marker",]
      arm1 <- sum(coef(m)[c("marker","arm:marker")])
      se1 <- sqrt(sum(vcov(m)[c("marker","arm:marker"),c("marker","arm:marker")]))
      interaction[[length(interaction)+1]] <- data.frame(target=id,beta=cf[1],low=cf[1]-1.96*cf[2],
        high=cf[1]+1.96*cf[2],p=cf[4],ct_or=exp(coef(m)["marker"]),
        ct_low=exp(coef(m)["marker"]-1.96*sqrt(vcov(m)["marker","marker"])),
        ct_high=exp(coef(m)["marker"]+1.96*sqrt(vcov(m)["marker","marker"])),
        ct_a_or=exp(arm1),ct_a_low=exp(arm1-1.96*se1),ct_a_high=exp(arm1+1.96*se1))
    }
  }
  a <- do.call(rbind,assoc)
  a$q <- a$bonferroni <- NA_real_
  for (t in unique(a$type)) for (m in unique(a$marker)) {
    j <- which(a$type==t & a$marker==m & a$adjustment=="full")
    a$q[j] <- p.adjust(a$p[j],"BH")
    a$bonferroni[j] <- p.adjust(a$p[j],"bonferroni")
  }
  r <- do.call(rbind,lapply(ids,function(id) {
    z <- fits[[id]]
    data.frame(target=id,mean=mean(z$residual),sd=sd(z$residual),n=length(z$residual),
      observed_expected_r=cor(z$change,z$expected[,3]))
  }))
  save_table(r[r$target %in% ids[type=="program"],],"program_residual_summary")
  save_table(r[r$target %in% ids[type=="gene"],],"gene_residual_summary")
  save_table(subset(a,type=="program" & adjustment=="full"),"program_associations")
  save_table(subset(a,type=="gene" & adjustment=="full"),"gene_associations")
  save_table(subset(a,adjustment=="full"),"model_comparison")
  save_table(do.call(rbind,diagnostic),"model_diagnostics")
  save_table(do.call(rbind,equivalence),"ancova_change_equivalence")
  save_table(subset(a,type %in% c("program","gene") & adjustment %in% c("baseline","composition","full")),"composition_sensitivity")
  save_table(subset(a,type %in% c("program","gene") & adjustment %in% c("composition","full","g2m","dna_repair","e2f_no_overlap","dna_repair_no_overlap")),"proliferation_sensitivity")
  save_table(subset(a,type=="secondary"),"scoring_sensitivity")
  save_table(subset(a,type=="omission"),"leave_one_gene_out_associations")
  it <- do.call(rbind,interaction)
  it$q <- p.adjust(it$p,"BH")
  save_table(it,"treatment_interactions")
}
form_map <- c(residual="residual",d1c2="d",change="change")
if (sys.nframe()==0) main()
