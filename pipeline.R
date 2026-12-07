#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
usage <- "Usage: Rscript pipeline.R generate|lambda|stars-fit|stars-summary|test|summary [argument]"
if (!length(args) || !(args[1] %in% c("generate","lambda","stars-fit","stars-summary","test","summary"))) stop(usage)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
root <- dirname(normalizePath(script))
design_p <- 30L
design_q <- 60L
design_n <- 100L
subsample_n <- 80L
nsamples <- 10L
lambda_grid <- c(2.5,3,4,5)
gamma_grid <- c(.3,.4,.5)
out <- file.path(root,"results")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
source(file.path(root,"dgp.R"))
source(file.path(root,"method.R"))
mode <- args[1]
calibration_seed <- 2027101101L
null_seed <- 2027101201L
data_path <- function(experiment,seed) file.path(out,sprintf("%s_seed_%d.rds",experiment,seed))
read_calibration <- function() {
  path <- data_path("alternative",calibration_seed)
  if (!file.exists(path)) stop("Run generate first")
  d <- readRDS(path); check_testing_k5(d)
  stopifnot(d$p==design_p,d$q==design_q,d$n==design_n)
  d
}
selected_lambda <- function() {
  path <- file.path(out,"selected_lambda.csv")
  if (!file.exists(path)) stop("Run lambda first")
  x <- read.csv(path)
  stopifnot(nrow(x)==1L,x$lambda_factor %in% lambda_grid)
  x$lambda_factor
}
selected_gamma <- function() {
  path <- file.path(out,"selected_tuning.csv")
  if (!file.exists(path)) stop("Run stars-summary first")
  x <- read.csv(path)
  stopifnot(nrow(x)==1L,x$gamma_factor %in% gamma_grid)
  x$gamma_factor
}
if (mode=="generate") {
  nrep <- if (length(args)>=2L) as.integer(args[2]) else 1L
  if (is.na(nrep) || nrep<1L || nrep>1000L) stop("Replicate count must be 1..1000")
  for (r in seq_len(nrep)) for (experiment in c("alternative","null")) {
    seed <- if (experiment=="null") null_seed+r-1L else calibration_seed+r-1L
    d <- make_testing_k5(seed,design_p,design_q,design_n,experiment)
    check_testing_k5(d)
    saveRDS(d,data_path(experiment,seed))
    cat("Saved",experiment,seed,"regression changes",sum(d$D_true!=0),
        "baseline edges",d$graph_edges,"network change",
        "none","\n")
  }
} else if (mode=="lambda") {
  load_method(root)
  tab <- lambda_bic(read_calibration(),lambda_grid)
  write.csv(tab,file.path(out,"lambda_trace.csv"),row.names=FALSE)
  choice <- tab[which.min(tab$BIC),,drop=FALSE]
  write.csv(choice,file.path(out,"selected_lambda.csv"),row.names=FALSE)
  print(tab,row.names=FALSE)
  cat("Selected lambda multiplier",choice$lambda_factor,"\n")
} else if (mode=="stars-fit") {
  if (length(args)!=2L) stop("stars-fit needs subsample ID 1..",nsamples)
  id <- as.integer(args[2]); if (is.na(id) || !(id %in% seq_len(nsamples))) stop("Invalid ID")
  load_method(root); d <- read_calibration(); lambda <- selected_lambda()
  rows_path <- file.path(out,sprintf("stars_rows_%02d.rds",id))
  if (file.exists(rows_path)) {
    rows <- readRDS(rows_path)
  } else {
    set.seed(2027112700L+id)
    rows <- lapply(seq_len(d$K),function(k) sample.int(d$n,subsample_n))
    saveRDS(rows,rows_path)
  }
  stopifnot(length(rows)==d$K,
    all(vapply(rows,function(x) length(x)==subsample_n && length(unique(x))==subsample_n &&
      all(x %in% seq_len(d$n)),logical(1))))
  sub <- d; sub$n <- subsample_n
  sub$X_list <- lapply(seq_len(d$K),function(k) d$X_list[[k]][rows[[k]],,drop=FALSE])
  sub$Y_list <- lapply(seq_len(d$K),function(k) d$Y_list[[k]][rows[[k]],,drop=FALSE])
  sub$Y_indices <- lapply(seq_len(d$K),function(k) rep(k,subsample_n))
  for (gamma in gamma_grid) {
    path <- file.path(out,sprintf("stars_%02d_gamma_%02d.rds",id,round(100*gamma)))
    set.seed(2027120000L+100L*id+as.integer(round(100*gamma)))
    z <- tryCatch(fit_fused(sub,lambda,gamma,require_convergence=FALSE),
                  error=function(e) list(status="error",message=conditionMessage(e)))
    z$id <- id; z$seed <- d$seed; z$lambda_factor <- lambda; z$gamma_factor <- gamma
    saveRDS(z,path)
    cat("Subsample",id,"gamma",gamma,z$status,"\n")
  }
} else if (mode=="stars-summary") {
  lambda <- selected_lambda()
  paths <- unlist(lapply(seq_len(nsamples),function(id)
    file.path(out,sprintf("stars_%02d_gamma_%02d.rds",id,round(100*gamma_grid)))))
  if (!all(file.exists(paths))) stop("Missing StARS fits: ",paste(basename(paths[!file.exists(paths)]),collapse=", "))
  z <- lapply(paths,readRDS)
  stopifnot(all(vapply(z,function(x) x$seed==calibration_seed &&
    x$lambda_factor==lambda,logical(1))))
  detail <- do.call(rbind,lapply(z,function(x) data.frame(id=x$id,
    gamma_factor=x$gamma_factor,status=x$status,
    stage1_iter=if (is.null(x$stage1_iter)) NA_integer_ else x$stage1_iter,
    stage1_diffB=if (is.null(x$stage1_diffB)) NA_real_ else x$stage1_diffB,
    union_edges=if (is.null(x$union_edges)) NA_integer_ else sum(x$union_edges),
    message=if (is.null(x$message)) "" else x$message)))
  write.csv(detail,file.path(out,"stars_fit_detail.csv"),row.names=FALSE)
  tab <- do.call(rbind,lapply(gamma_grid,function(g) {
    zz <- z[vapply(z,function(x) x$gamma_factor==g,logical(1))]
    complete <- vapply(zz,function(x) identical(x$status,"complete"),logical(1))
    instability <- mean_edges <- NA_real_
    if (all(complete)) {
      edges <- sapply(zz,function(x) x$union_edges)
      pi <- rowMeans(edges)
      instability <- mean(2*pi*(1-pi)); mean_edges <- mean(colSums(edges))
    }
    data.frame(lambda_factor=lambda,gamma_factor=g,complete_fits=sum(complete),
               instability=instability,mean_union_edges=mean_edges)
  }))
  tab <- tab[order(tab$gamma_factor,decreasing=TRUE),]
  tab$running_max <- if (all(is.finite(tab$instability))) cummax(tab$instability) else NA_real_
  tab$acceptable <- is.finite(tab$running_max) & tab$running_max<=.05
  write.csv(tab,file.path(out,"stars_comparison.csv"),row.names=FALSE)
  print(tab,row.names=FALSE)
  if (!all(is.finite(tab$instability))) stop("Failed candidate fits; inspect stars_fit_detail.csv")
  if (!any(tab$acceptable)) stop("No gamma satisfies StARS threshold .05")
  choice <- min(tab$gamma_factor[tab$acceptable])
  write.csv(data.frame(lambda_factor=lambda,gamma_factor=choice,
    stars_threshold=.05,nsamples=nsamples,subsample_size=subsample_n),
    file.path(out,"selected_tuning.csv"),row.names=FALSE)
  cat("Selected gamma multiplier",choice,"\n")
} else if (mode=="test") {
  if (length(args)!=3L || !(args[2] %in% c("alternative","null")))
    stop("Usage: Rscript pipeline.R test alternative|null REPLICATE")
  r <- as.integer(args[3]); if (is.na(r) || r<1L) stop("Invalid replicate")
  experiment <- args[2]
  seed <- if (experiment=="null") null_seed+r-1L else calibration_seed+r-1L
  path <- data_path(experiment,seed)
  if (!file.exists(path)) stop("Missing data: ",path)
  d <- readRDS(path); check_testing_k5(d)
  load_method(root)
  set.seed(seed+10000L)
  lambda <- selected_lambda()
  gamma <- selected_gamma()
  fit <- fit_fused(d,lambda,gamma)
  test <- run_tests(d,fit)
  prefix <- file.path(out,sprintf("%s_%s_rep_%03d",mode,experiment,r))
  saveRDS(fit,paste0(prefix,"_fit.rds"))
  saveRDS(test,paste0(prefix,"_inference.rds"))
  write.csv(test$summary,paste0(prefix,"_metrics.csv"),row.names=FALSE)
  print(test$summary,row.names=FALSE)
} else if (mode=="summary") {
  paths <- list.files(out,pattern="^test_(alternative|null)_rep_[0-9]+_metrics\\.csv$",full.names=TRUE)
  if (!length(paths)) stop("No test metrics found")
  tab <- do.call(rbind,lapply(paths,read.csv))
  write.csv(tab,file.path(out,"all_metrics.csv"),row.names=FALSE)
  summary <- do.call(rbind,lapply(split(tab,tab$experiment),function(x) {
    avg <- function(v) if (all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
    row <- data.frame(experiment=x$experiment[1],cases=nrow(x),
      global_size=avg(x$global_size),global_power=avg(x$global_power),
      fdr20_power=avg(x$fdr20_power),fdr20_fdp=avg(x$fdr20_fdp))
    metric_cols <- grep("^(global|beta|omega3|omega4|omega_change)_(tpr|tnr|precision|f1)$",
                        names(x),value=TRUE)
    for (name in metric_cols) row[[name]] <- avg(x[[name]])
    row
  }))
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  print(summary,row.names=FALSE)
  alt <- tab[tab$experiment=="alternative",,drop=FALSE]
  nul <- tab[tab$experiment=="null",,drop=FALSE]
  if (nrow(alt) && nrow(nul)) {
    mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
    sd_or_na <- function(x) if (sum(!is.na(x))<2L) NA_real_ else sd(x,na.rm=TRUE)
    full <- data.frame(p=design_p,q=design_q,n=design_n,method="fused",
      global_power_mean=mean_or_na(alt$global_power),
      global_power_sd=sd_or_na(alt$global_power),
      global_size_mean=mean_or_na(nul$global_size),
      global_size_sd=sd_or_na(nul$global_size),
      simultaneous_power_mean=mean_or_na(alt$fdr20_power),
      simultaneous_power_sd=sd_or_na(alt$fdr20_power),
      empirical_fdr_mean=mean_or_na(alt$fdr20_fdp),
      empirical_fdr_sd=sd_or_na(alt$fdr20_fdp),
      n_alternative=nrow(alt),n_null=nrow(nul))
    write.csv(full,file.path(out,"full_testing_summary.csv"),row.names=FALSE)
    print(full,row.names=FALSE)
  }
}
