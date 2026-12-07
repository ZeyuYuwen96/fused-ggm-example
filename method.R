load_method <- function(root) {
  suppressPackageStartupMessages({
    library(Matrix); library(foreach); library(grpreg); library(glmnet)
    library(glasso); library(huge); library(MASS)
  })
  foreach::registerDoSEQ()
  code <- file.path(root, "vendor", "code_final")
  source(file.path(code, "jsem.R"), local=.GlobalEnv)
  source(file.path(code, "l1LS_Main.R"), local=.GlobalEnv)
  source(file.path(root, "vendor", "hmp2_testing_audit",
                   "stage1_diagnostic_helpers.R"), local=.GlobalEnv)
  source(file.path(code, "fused_multilayer_stage2_omega.R"), local=.GlobalEnv)
  inf <- file.path(root, "vendor", "inference", "inference_fused.R")
  needed <- c("safe_solve", "soft_threshold", "jm_inverse_linf_one_row",
              "make_M_jm", "make_M_zhang", "debias_B_array")
  found <- character()
  for (expression in parse(file=inf)) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-")) &&
        is.symbol(expression[[2L]]) && as.character(expression[[2L]]) %in% needed) {
      eval(expression, envir=.GlobalEnv)
      found <- c(found, as.character(expression[[2L]]))
    }
  }
  stopifnot(setequal(found, needed))
  source(file.path(root, "vendor", "inference", "fdr_threshold.R"), local=.GlobalEnv)
}

fit_fused <- function(d, lambda_factor, gamma_factor, require_convergence=TRUE) {
  a <- sqrt(log(d$p)/d$n); b <- sqrt(log(d$q)/d$n)
  start <- proc.time()[["elapsed"]]
  f1 <- fit_stage1_beta_theta(d$X_list, d$Y_list,
    build_theta_groups_same(d$K,d$q), d$Y_indices,
    l1LS_Main=l1LS_Main, JSEM=JSEM,
    lambda_init=lambda_factor*a, gamma=gamma_factor*b,
    rho1=1, rho2=.1, lambdan=lambda_factor*a, zetan=.05*a,
    maxit_B=300L, theta_start_iter=1L, tol=1e-5, verbose=FALSE)
  ok1 <- identical(f1$stopped_for,"diff_B") && is.finite(f1$diff_B) && f1$diff_B<1e-5
  if (!ok1) {
    if (require_convergence) stop("Fused Stage 1 did not converge: ",f1$stopped_for)
    return(list(status="stage1_failed",stage1_iter=f1$iterations,
                stage1_diffB=f1$diff_B,seconds=proc.time()[["elapsed"]]-start))
  }
  support <- build_supports_from_theta(f1$Theta_array,eps=.005,use_union=TRUE)
  f2 <- fit_stage2_omega(f1$S_list,support$Ahat_list,
    rho_omega=.08,xi_n=.15,eta1=2,eta2=2,eta3=2,
    maxit_out=200L,tol_out=1e-4,verbose=FALSE)
  if (!isTRUE(f2$converged)) {
    if (require_convergence) stop("Fused Stage 2 did not converge")
    return(list(status="stage2_failed",stage1_iter=f1$iterations,
                stage1_diffB=f1$diff_B,seconds=proc.time()[["elapsed"]]-start))
  }
  upper <- upper.tri(matrix(FALSE,d$q,d$q))
  edge_by_group <- sapply(f2$Omega_list,function(O) abs(O[upper])>1e-3)
  list(status="complete",B=f1$B_array,Omega=simplify2array(f2$Omega_list),
       union_edges=rowSums(edge_by_group)>0,
       stage1_iter=f1$iterations,stage1_diffB=f1$diff_B,
       stage2_iter=tail(f2$history$iter,1L),
       lambda_factor=lambda_factor,gamma_factor=gamma_factor,
       seconds=proc.time()[["elapsed"]]-start)
}

lambda_bic <- function(d, factors=c(3,4,5)) {
  a <- sqrt(log(d$p)/d$n)
  tab <- do.call(rbind,lapply(factors,function(factor) {
    z <- tryCatch({
      fit <- 0; df <- 0L
      for (k in seq_len(d$K)) {
        X <- d$X_list[[k]]; Y <- d$Y_list[[k]]
        B <- l1LS_Main(Y,X,matrix(1,d$p,d$q),lambda=factor*a,
                       initializer="Lasso")$B0
        for (j in seq_len(d$q)) {
          active <- which(abs(B[,j])>1e-3)
          ref <- numeric(d$p)
          if (length(active)) ref[active] <- qr.solve(X[,active,drop=FALSE],Y[,j],tol=1e-10)
          rss <- sum((Y[,j]-drop(X%*%ref))^2)
          if (!is.finite(rss) || rss<=0) stop("Invalid RSS")
          fit <- fit+d$n*log(rss/d$n); df <- df+length(active)
        }
      }
      list(BIC=fit+df*log(d$n),fit=fit,df=df,status="ok")
    },error=function(e) list(BIC=Inf,fit=NA_real_,df=NA_integer_,status=conditionMessage(e)))
    data.frame(lambda_factor=factor,BIC=z$BIC,fit=z$fit,df=z$df,status=z$status)
  }))
  if (!any(is.finite(tab$BIC))) stop("All lambda candidates failed")
  tab
}

run_tests <- function(d,fit) {
  classification_metrics <- function(pred,truth) {
    stopifnot(identical(dim(pred),dim(truth)) ||
              (is.null(dim(pred)) && is.null(dim(truth)) && length(pred)==length(truth)))
    tp <- sum(pred & truth); fp <- sum(pred & !truth)
    tn <- sum(!pred & !truth); fn <- sum(!pred & truth)
    positives <- tp+fn; selected <- tp+fp
    c(tp=tp,fp=fp,tn=tn,fn=fn,
      tpr=if (positives) tp/positives else NA_real_,
      tnr=if (tn+fp) tn/(tn+fp) else NA_real_,
      precision=if (selected) tp/selected else if (positives) 0 else NA_real_,
      f1=if (positives) 2*tp/(2*tp+fp+fn) else NA_real_)
  }
  db <- debias_B_array(d$X_list,d$Y_list,fit$B,fit$Omega,debias_method="zhang")
  delta <- db$C_hat[,,4]-db$C_hat[,,3]
  G <- numeric(d$p); Z <- matrix(NA_real_,d$p,d$q)
  for (i in seq_len(d$p)) {
    V <- db$Sigma_y_list[[3]]*db$tau_list[[3]][i]/d$n+
         db$Sigma_y_list[[4]]*db$tau_list[[4]][i]/d$n
    V <- (V+t(V))/2
    stopifnot(all(is.finite(V)),min(diag(V))>0)
    G[i] <- as.numeric(delta[i,]%*%safe_solve(V)%*%delta[i,])
    Z[i,] <- delta[i,]/sqrt(diag(V))
  }
  stopifnot(all(is.finite(G)),all(is.finite(Z)))
  row_truth <- rowSums(d$D_true!=0)>0
  truth <- d$D_true!=0
  global <- G>=qchisq(.95,df=d$q)
  fdr <- gaussian_fdr_threshold(Z,alpha=.20,fallback="paper")
  reject <- fdr$rejected
  upper <- upper.tri(matrix(FALSE,d$q,d$q))
  edge_truth3 <- abs(d$Omega_true[,,3][upper])>0
  edge_truth4 <- abs(d$Omega_true[,,4][upper])>0
  edge_fit3 <- abs(fit$Omega[,,3][upper])>1e-3
  edge_fit4 <- abs(fit$Omega[,,4][upper])>1e-3
  changed_truth <- xor(edge_truth3,edge_truth4)
  changed_fit <- xor(edge_fit3,edge_fit4)
  summary <- data.frame(seed=d$seed,experiment=d$experiment,p=d$p,q=d$q,n=d$n,
    lambda_factor=fit$lambda_factor,gamma_factor=fit$gamma_factor,
    fit_seconds=fit$seconds,debias_converge_rate=db$converge_rate,
    n_alt_rows=sum(row_truth),n_alt_entries=sum(truth),
    global_rejections=sum(global),
    global_size=if (d$experiment=="null") mean(global) else NA_real_,
    global_power=if (sum(row_truth)) mean(global[row_truth]) else NA_real_,
    fdr20_rejections=sum(reject),fdr20_false=sum(reject & !truth),
    fdr20_power=if (sum(truth)) sum(reject & truth)/sum(truth) else NA_real_,
    fdr20_fdp=sum(reject & !truth)/max(sum(reject),1L),
    graph_change=if (is.null(d$graph_change)) "none" else d$graph_change,
    omega3_edges=sum(edge_fit3),omega4_edges=sum(edge_fit4),
    omega3_true_edges=sum(edge_fit3 & edge_truth3),
    omega4_true_edges=sum(edge_fit4 & edge_truth4),
    omega3_false_edges=sum(edge_fit3 & !edge_truth3),
    omega4_false_edges=sum(edge_fit4 & !edge_truth4),
    omega_change_detected=any(changed_fit & changed_truth),
    omega_change_false_edges=sum(changed_fit & !changed_truth))
  for (item in list(
    list(prefix="global_",pred=global,truth=row_truth),
    list(prefix="beta_",pred=reject,truth=truth),
    list(prefix="omega3_",pred=edge_fit3,truth=edge_truth3),
    list(prefix="omega4_",pred=edge_fit4,truth=edge_truth4),
    list(prefix="omega_change_",pred=changed_fit,truth=changed_truth))) {
    m <- classification_metrics(item$pred,item$truth)
    summary[paste0(item$prefix,names(m))] <- as.list(m)
  }
  list(summary=summary,G=G,Z=Z,global_reject=global,fdr=fdr,
       delta_hat=delta,debias_converged=db$converged)
}
