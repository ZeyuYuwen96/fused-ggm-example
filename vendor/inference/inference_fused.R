
#inference
`%||%` <- function(x, y) if (is.null(x)) y else x

safe_solve <- function(A, ridge = 1e-6) {
  A <- as.matrix(A)
  A <- (A + t(A)) / 2
  out <- tryCatch(solve(A), error = function(e) NULL)
  if (!is.null(out) && all(is.finite(out))) return(out)
  solve(A + ridge * diag(nrow(A)))
}

soft_threshold <- function(x, lambda) {
  sign(x) * pmax(abs(x) - lambda, 0)
}

jm_inverse_linf_one_row <- function(Sigma, i, mu, maxiter = 100, threshold = 1e-4) {
  p <- nrow(Sigma)
  rho <- max(abs(Sigma[i, -i])) / max(Sigma[i, i], 1e-8)
  mu0 <- rho / (1 + rho)
  beta <- rep(0, p)
  
  if (mu >= mu0) {
    beta[i] <- (1 - mu0) / Sigma[i, i]
    return(list(row = beta, iter = 0L, converged = TRUE))
  }
  
  beta[i] <- (1 - mu0) / Sigma[i, i]
  beta_old <- beta
  Sigma_tilde <- Sigma
  diag(Sigma_tilde) <- 0
  vs <- -Sigma_tilde %*% beta
  
  converged <- FALSE
  for (iter in seq_len(maxiter)) {
    for (j in seq_len(p)) {
      oldval <- beta[j]
      v <- vs[j]
      if (j == i) v <- v + 1
      beta[j] <- soft_threshold(v, mu) / max(Sigma[j, j], 1e-8)
      if (oldval != beta[j]) {
        vs <- vs + as.numeric(oldval - beta[j]) * Sigma_tilde[, j]
      }
    }
    
    diff_norm <- sqrt(sum((beta - beta_old)^2))
    base_norm <- max(sqrt(sum(beta_old^2)), 1e-8)
    if (diff_norm <= threshold * base_norm) {
      converged <- TRUE
      break
    }
    beta_old <- beta
    
    if (iter > 10 && iter %% 10 == 0) {
      vs <- -Sigma_tilde %*% beta
    }
  }
  
  list(row = beta, iter = iter, converged = converged)
}

make_M_jm <- function(X, mu = NULL, maxiter = 100, threshold = 1e-4,
                      ridge = 1e-6) {
  X <- scale(X, center = TRUE, scale = FALSE)
  n <- nrow(X)
  p <- ncol(X)
  Sigma <- crossprod(X) / n
  
  eig <- tryCatch(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values,
                  error = function(e) rep(0, p))
  cond_ok <- min(eig) > 1e-6 && max(eig) / min(eig) < 1e6
  
  if (n >= 2 * p && cond_ok) {
    M <- safe_solve(Sigma, ridge = ridge)
    tau <- rowSums((M %*% Sigma) * M)
    return(list(M = M, tau = tau, converged = rep(TRUE, p), Sigma = Sigma))
  }
  
  if (is.null(mu)) {
    mu <- qnorm(1 - 0.1 / (p^2)) / sqrt(n)
  }
  
  M <- matrix(0, p, p)
  conv <- rep(FALSE, p)
  for (i in seq_len(p)) {
    fit_i <- jm_inverse_linf_one_row(
      Sigma = Sigma,
      i = i,
      mu = mu,
      maxiter = maxiter,
      threshold = threshold
    )
    M[i, ] <- fit_i$row
    conv[i] <- fit_i$converged
  }
  
  tau <- rowSums((M %*% Sigma) * M)
  list(M = M, tau = tau, converged = conv, Sigma = Sigma)
}

make_M_zhang <- function(X, lambda = NULL, ridge = 1e-6) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Package 'glmnet' is required for zhang/nodewise debiasing.")
  }
  
  X <- scale(X, center = TRUE, scale = FALSE)
  n <- nrow(X)
  p <- ncol(X)
  Sigma <- crossprod(X) / n
  
  if (is.null(lambda)) {
    lambda <- sqrt(log(p) / n)
  }
  
  M <- matrix(0, p, p)
  conv <- rep(TRUE, p)
  
  for (i in seq_len(p)) {
    idx <- setdiff(seq_len(p), i)
    xi <- X[, i]
    Xminus <- X[, idx, drop = FALSE]
    
    fit <- tryCatch(
      glmnet::glmnet(
        Xminus, xi,
        alpha = 1,
        lambda = lambda,
        intercept = FALSE,
        standardize = FALSE
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      M[i, ] <- safe_solve(Sigma, ridge = ridge)[i, ]
      conv[i] <- FALSE
      next
    }
    
    gamma <- as.numeric(stats::coef(fit, s = lambda))[-1]
    z <- as.numeric(xi - Xminus %*% gamma)
    denom <- mean(z * xi)
    
    if (!is.finite(denom) || abs(denom) < 1e-8) {
      M[i, ] <- safe_solve(Sigma, ridge = ridge)[i, ]
      conv[i] <- FALSE
      next
    }
    
    m <- rep(0, p)
    m[i] <- 1
    m[idx] <- -gamma
    M[i, ] <- m / denom
  }
  
  tau <- rowSums((M %*% Sigma) * M)
  list(M = M, tau = tau, converged = conv, Sigma = Sigma)
}

debias_B_array <- function(X_list, Y_list, B_hat, Omega_hat,
                           debias_method = c("zhang", "jm"),
                           zhang_lambda = NULL,
                           jm_mu = NULL,
                           ridge = 1e-6) {
  debias_method <- match.arg(debias_method)
  
  K <- length(X_list)
  p <- dim(B_hat)[1]
  q <- dim(B_hat)[2]
  
  C_hat <- array(0, c(p, q, K))
  tau_list <- vector("list", K)
  Sigma_y_list <- vector("list", K)
  conv_list <- vector("list", K)
  
  for (k in seq_len(K)) {
    Xk <- scale(X_list[[k]], center = TRUE, scale = FALSE)
    Yk <- scale(Y_list[[k]], center = TRUE, scale = FALSE)
    Bk <- B_hat[, , k, drop = FALSE][, , 1]
    Ok <- Omega_hat[, , k, drop = FALSE][, , 1]
    
    Mfit <- switch(
      debias_method,
      zhang = make_M_zhang(Xk, lambda = zhang_lambda, ridge = ridge),
      jm = make_M_jm(Xk, mu = jm_mu, ridge = ridge)
    )
    
    resid <- Yk - Xk %*% Bk
    C_hat[, , k] <- Bk + Mfit$M %*% crossprod(Xk, resid) / nrow(Xk)
    
    tau_list[[k]] <- Mfit$tau
    Sigma_y_list[[k]] <- safe_solve(Ok, ridge = ridge)
    conv_list[[k]] <- Mfit$converged
  }
  
  list(
    C_hat = C_hat,
    tau_list = tau_list,
    Sigma_y_list = Sigma_y_list,
    converged = conv_list,
    converge_rate = mean(unlist(conv_list), na.rm = TRUE)
  )
}

bh_matrix <- function(pvals, alpha = 0.05) {
  shp <- dim(pvals)
  padj <- p.adjust(as.vector(pvals), method = "BH")
  array(padj <= alpha, dim = shp)
}

eval_binary_tests <- function(reject, truth_alt) {
  reject <- as.logical(reject)
  truth_alt <- as.logical(truth_alt)
  
  n_alt <- sum(truth_alt, na.rm = TRUE)
  n_null <- sum(!truth_alt, na.rm = TRUE)
  n_rej <- sum(reject, na.rm = TRUE)
  
  tp <- sum(reject & truth_alt, na.rm = TRUE)
  fp <- sum(reject & !truth_alt, na.rm = TRUE)
  
  c(
    power = if (n_alt == 0) NA_real_ else tp / n_alt,
    size = if (n_null == 0) NA_real_ else fp / n_null,
    fdr = fp / max(n_rej, 1)
  )
}

run_B_change_inference <- function(X_list, Y_list, B_true, B_hat, Omega_hat,
                                   debias_method = c("zhang", "jm"),
                                   alpha = 0.05,
                                   diff_thr = 1e-8,
                                   ridge = 1e-6,
                                   zhang_lambda = NULL,
                                   jm_mu = NULL,
                                   pairs = NULL) {
  debias_method <- match.arg(debias_method)
  
  K <- length(X_list)
  p <- dim(B_hat)[1]
  q <- dim(B_hat)[2]
  
  if (is.null(pairs)) {
    pairs <- cbind(seq_len(K - 1), seq_len(K - 1) + 1L)
  }
  n_pairs <- nrow(pairs)
  
  db <- debias_B_array(
    X_list = X_list,
    Y_list = Y_list,
    B_hat = B_hat,
    Omega_hat = Omega_hat,
    debias_method = debias_method,
    zhang_lambda = zhang_lambda,
    jm_mu = jm_mu,
    ridge = ridge
  )
  
  row_p <- matrix(NA_real_, p, n_pairs)
  entry_p <- array(NA_real_, c(p, q, n_pairs))
  row_alt <- matrix(FALSE, p, n_pairs)
  entry_alt <- array(FALSE, c(p, q, n_pairs))
  
  for (ell in seq_len(n_pairs)) {
    k1 <- pairs[ell, 1]
    k2 <- pairs[ell, 2]
    
    n1 <- nrow(X_list[[k1]])
    n2 <- nrow(X_list[[k2]])
    
    Cdiff <- db$C_hat[, , k1] - db$C_hat[, , k2]
    Tdiff <- B_true[, , k1] - B_true[, , k2]
    
    entry_alt[, , ell] <- abs(Tdiff) > diff_thr
    row_alt[, ell] <- apply(entry_alt[, , ell, drop = FALSE][, , 1], 1, any)
    
    Sigma1 <- db$Sigma_y_list[[k1]]
    Sigma2 <- db$Sigma_y_list[[k2]]
    tau1 <- db$tau_list[[k1]]
    tau2 <- db$tau_list[[k2]]
    
    for (i in seq_len(p)) {
      V_i <- Sigma1 * (tau1[i] / n1) + Sigma2 * (tau2[i] / n2)
      V_i <- (V_i + t(V_i)) / 2
      Vinv_i <- safe_solve(V_i, ridge = ridge)
      
      stat_i <- as.numeric(Cdiff[i, ] %*% Vinv_i %*% Cdiff[i, ])
      row_p[i, ell] <- stats::pchisq(stat_i, df = q, lower.tail = FALSE)
      
      se_ij <- sqrt(pmax(diag(V_i), 1e-12))
      z_ij <- Cdiff[i, ] / se_ij
      entry_p[i, , ell] <- 2 * stats::pnorm(abs(z_ij), lower.tail = FALSE)
    }
  }
  
  row_reject <- bh_matrix(row_p, alpha = alpha)
  entry_reject <- bh_matrix(entry_p, alpha = alpha)
  
  row_metrics <- eval_binary_tests(row_reject, row_alt)
  entry_metrics <- eval_binary_tests(entry_reject, entry_alt)
  
  metrics <- c(
    row_power = row_metrics["power"],
    row_size = row_metrics["size"],
    row_fdr = row_metrics["fdr"],
    entry_power = entry_metrics["power"],
    entry_size = entry_metrics["size"],
    entry_fdr = entry_metrics["fdr"],
    debias_converge_rate = db$converge_rate
  )
  
  list(
    metrics = metrics,
    row_p = row_p,
    entry_p = entry_p,
    row_reject = row_reject,
    entry_reject = entry_reject,
    row_alt = row_alt,
    entry_alt = entry_alt,
    debiased = db
  )
}

compare_inference_all_estimators <- function(X_list, Y_list, B_true,
                                             estimates,
                                             alpha = 0.05,
                                             diff_thr = 1e-8,
                                             debias_methods = c("zhang", "jm"),
                                             pairs = NULL) {
  out <- list()
  metrics_rows <- list()
  idx <- 1L
  
  for (est_name in names(estimates)) {
    for (db_method in debias_methods) {
      fit <- run_B_change_inference(
        X_list = X_list,
        Y_list = Y_list,
        B_true = B_true,
        B_hat = estimates[[est_name]]$B,
        Omega_hat = estimates[[est_name]]$Omega,
        debias_method = db_method,
        alpha = alpha,
        diff_thr = diff_thr,
        pairs = pairs
      )
      
      key <- paste(est_name, db_method, sep = "_")
      out[[key]] <- fit
      
      mm <- as.data.frame(as.list(fit$metrics))
      mm$estimator <- est_name
      mm$debias_method <- db_method
      metrics_rows[[idx]] <- mm
      idx <- idx + 1L
    }
  }
  
  metrics_df <- do.call(rbind, metrics_rows)
  rownames(metrics_df) <- NULL
  
  list(
    metrics = metrics_df,
    details = out
  )
}


##estimatiom:
regenerate_Y_from_base <- function(base_dgp, seed) {
  set.seed(seed)
  K <- base_dgp$K
  Y_list <- vector("list", K)
  for (k in seq_len(K)) {
    Xk <- base_dgp$X_list[[k]]
    Bk <- base_dgp$B_true[, , k]
    Sigma_k <- base_dgp$Sigma_list[[k]]
    qk <- ncol(Bk)
    Ek <- MASS::mvrnorm(n = nrow(Xk), mu = rep(0, qk), Sigma = Sigma_k)
    Yk <- Xk %*% Bk + Ek
    Y_list[[k]] <- scale(Yk, center = TRUE, scale = FALSE)
    
  }
  
  Y_list
}
base_dgp <- do.call(generate_fused_multilayer_data, c(dgp_args, list(seed = base_seed)))

run_one_replicate_compare <- function(seed) {
  X_list     <- base_dgp$X_list
  Y_list     <- regenerate_Y_from_base(base_dgp, seed = seed) 
  Y_indices  <- base_dgp$Y_indices
  B_true     <- base_dgp$B_true
  Theta_true <- base_dgp$Theta_true
  Omega_true <- base_dgp$Omega_true
  
  K       <- length(X_list)
  p       <- ncol(X_list[[1]])
  q       <- ncol(Y_list[[1]])
  n_array <- vapply(X_list, nrow, numeric(1))
  
  Theta_groups <- build_theta_groups_same(K = K, q = q)
  skeleton.hat <- matrix(1, p, q)
  
  ## ---------------------------
  ## Proposed fused method
  ## ---------------------------
  fit_stage1 <- fit_stage1_beta_theta(
    X_list           = X_list,
    Y_list           = Y_list,
    Theta_groups     = Theta_groups,
    Y_indices        = Y_indices,
    l1LS_Main        = l1LS_Main,
    JSEM             = JSEM,
    lambda_init      = fused_tune$lambda_init,
    gamma            = fused_tune$gamma,
    rho1             = fused_tune$rho1,
    rho2             = fused_tune$rho2,
    lambdan          = fused_tune$lambdan,
    zetan            = fused_tune$zetan,
    maxit_B          = fused_tune$maxit_B,
    theta_start_iter = fused_tune$theta_start_iter,
    tol              = fused_tune$tol,
    verbose          = FALSE
  )
  
  support_obj <- build_supports_from_theta(
    Theta_array = fit_stage1$Theta_array,
    eps         = fused_tune$eps,
    use_union   = fused_tune$use_union_support
  )
  
  fit_stage2 <- fit_stage2_omega(
    S_list    = fit_stage1$S_list,
    Ahat_list = support_obj$Ahat_list,
    rho_omega = fused_tune$rho_omega,
    xi_n      = fused_tune$xi_n,
    eta1      = fused_tune$eta1,
    eta2      = fused_tune$eta2,
    eta3      = fused_tune$eta3,
    maxit_out = fused_tune$maxit_out,
    tol_out   = fused_tune$tol_out,
    verbose   = FALSE
  )
  
  Omega_fused <- array(0, c(q, q, K))
  for (k in seq_len(K)) Omega_fused[, , k] <- fit_stage2$Omega_list[[k]]
  
  fused_metrics <- c(
    B_TPR   = support_metrics_B(fit_stage1$B_array, B_true, thresholds$B)["TPR"],
    B_TNR   = support_metrics_B(fit_stage1$B_array, B_true, thresholds$B)["TNR"],
    B_FDR   = support_metrics_B(fit_stage1$B_array, B_true, thresholds$B)["FDR"],
    B_MCC   = support_metrics_B(fit_stage1$B_array, B_true, thresholds$B)["MCC"],
    B_F1    = support_metrics_B(fit_stage1$B_array, B_true, thresholds$B)["F1"],
    B_RF    = rel_frob_array(fit_stage1$B_array, B_true),
    Omega_TPR = support_metrics_Omega_avg(Omega_fused, Omega_true, thresholds$Omega)["TPR"],
    Omega_TNR = support_metrics_Omega_avg(Omega_fused, Omega_true, thresholds$Omega)["TNR"],
    Omega_FDR = support_metrics_Omega_avg(Omega_fused, Omega_true, thresholds$Omega)["FDR"],
    Omega_MCC = support_metrics_Omega_avg(Omega_fused, Omega_true, thresholds$Omega)["MCC"],
    Omega_F1  = support_metrics_Omega_avg(Omega_fused, Omega_true, thresholds$Omega)["F1"],
    Omega_RF  = rel_frob_array(Omega_fused, Omega_true)
  )
  
  ## ---------------------------
  ## JMMLE manual block
  ## ---------------------------
  B0.group.array <- array(0, c(p, q, K))
  g <- 1
  for (i in 1:p) {
    for (j in 1:q) {
      B0.group.array[i, j, ] <- g
      g <- g + 1
    }
  }
  
  B_init.array <- array(0, c(p, q, K))
  Theta_init.array <- array(0, c(q, q, K))
  B_new.array <- array(0, c(p, q, K))
  Theta_new.array <- array(0, c(q, q, K))
  BB_new.array <- array(0, c(p, q, K))
  OO_new.array <- array(0, c(q, q, K))
  Ehat_.list <- vector("list", K)
  Ehat.list <- vector("list", K)
  Ahat <- vector("list", K)
  
  for (k in 1:K) {
    LS <- l1LS_Main(
      Y_list[[k]], X_list[[k]],
      skeleton.hat = skeleton.hat,
      lambda = jmmle_tune$lambda,
      initializer = "Lasso"
    )
    B_init.array[, , k] <- LS$B0
    Ehat_.list[[k]] <- Y_list[[k]] - X_list[[k]] %*% LS$B0
  }
  
  init.bic.jsem <- sel.lambda.jsem(
    do.call(rbind, Ehat_.list), do.call(rbind, Ehat_.list),
    unlist(Y_indices), unlist(Y_indices),
    Theta_groups, lambda = jmmle_tune$gamma_grid
  )
  gamma.min <- jmmle_tune$gamma_grid[which.min(init.bic.jsem$BIC)]
  
  init.jsem.model <- JSEM(
    do.call(rbind, Ehat_.list), unlist(Y_indices),
    Theta_groups, lambda = gamma.min
  )
  
  for (k in 1:K) {
    Theta_init.array[, , k] <- init.jsem.model$Theta[[k]]
  }
  
  Y <- do.call(rbind, Y_list)
  X <- as.matrix(do.call(bdiag, X_list))
  
  Ehat.list <- Ehat_.list
  B_new.array <- B_init.array
  Theta_new.array <- Theta_init.array
  updateTheta <- FALSE
  iter <- 0
  
  while (iter < jmmle_tune$maxit) {
    iter <- iter + 1
    B_old.array <- B_new.array
    Theta_old.array <- Theta_new.array
    
    for (j in 1:q) {
      Et.j.list <- vector("list", K)
      for (k in 1:K) {
        Et.j.list[[k]] <- Ehat.list[[k]][, -j, drop = FALSE] %*% Theta_old.array[-j, j, k]
      }
      Ehat.theta.j <- unlist(Et.j.list)
      
      temp <- grpreg(
        X, Y[, j] + Ehat.theta.j,
        group = unlist(as.numeric(B0.group.array[, j, ])),
        family = "gaussian",
        penalty = "grLasso",
        lambda = jmmle_tune$lambda
      )
      B_new.array[, j, ] <- matrix(temp$beta[-1], ncol = K, byrow = FALSE)
      
      if (isTRUE(jmmle_tune$refit_B)) {
        temp1 <- temp$beta[-1]
        B.j.support <- which(abs(temp1) > 1e-6)
        if (length(B.j.support) > 0) {
          temp2 <- lm(Y[, j] + Ehat.theta.j ~ X[, B.j.support] + 0)
          temp1[B.j.support] <- temp2$coef
          B_new.array[, j, ] <- matrix(temp1, ncol = K, byrow = FALSE)
        }
      }
      
      for (k in 1:K) {
        Ehat.list[[k]][, j] <- Y_list[[k]][, j] -
          X_list[[k]] %*% matrix(B_new.array[, j, k], ncol = 1)
      }
    }
    
    if (iter >= jmmle_tune$theta_start_iter ||
        sqrt(sum((B_new.array - B_old.array)^2)) < 0.1 ||
        updateTheta) {
      updateTheta <- TRUE
      bic.jsem <- sel.lambda.jsem(
        do.call(rbind, Ehat.list), do.call(rbind, Ehat.list),
        unlist(Y_indices), unlist(Y_indices),
        Theta_groups, lambda = jmmle_tune$gamma_grid
      )
      gamma.min <- jmmle_tune$gamma_grid[which.min(bic.jsem$BIC)]
      jsem.model <- JSEM(
        do.call(rbind, Ehat.list), unlist(Y_indices),
        Theta_groups, lambda = gamma.min
      )
      for (k in 1:K) {
        Theta_new.array[, , k] <- jsem.model$Theta[[k]]
      }
    } else {
      Theta_new.array <- Theta_old.array
    }
  }
  
  for (k in 1:K) {
    Ahat[[k]] <- matrix(0, q, q)
    Ahat[[k]][which(abs(Theta_new.array[, , k]) > jmmle_tune$eps, arr.ind = TRUE)] <- 1
    diag(Ahat[[k]]) <- 0
  }
  
  Info <- vector("list", K)
  for (k in 1:K) {
    Info[[k]] <- zeroInd(Ahat[[k]], 1)$zeroArr
  }
  
  Theta_refit <- multi.glasso(
    do.call(rbind, Ehat.list),
    unlist(Y_indices),
    gamma.min,
    Info
  )
  
  Omega_jmmle <- array(0, c(q, q, K))
  for (k in 1:K) {
    tmpB <- B_new.array[, , k]
    tmpB[abs(tmpB) < 1e-5] <- 0
    BB_new.array[, , k] <- tmpB
    OO_new.array[, , k] <- Theta_refit$Omega[[k]]
    Omega_jmmle[, , k] <- Theta_refit$Omega[[k]]
  }
  
  jmmle_metrics <- c(
    B_TPR   = support_metrics_B(BB_new.array, B_true, thresholds$B)["TPR"],
    B_TNR   = support_metrics_B(BB_new.array, B_true, thresholds$B)["TNR"],
    B_FDR   = support_metrics_B(BB_new.array, B_true, thresholds$B)["FDR"],
    B_MCC   = support_metrics_B(BB_new.array, B_true, thresholds$B)["MCC"],
    B_F1    = support_metrics_B(BB_new.array, B_true, thresholds$B)["F1"],
    B_RF    = rel_frob_array(BB_new.array, B_true),
    Omega_TPR = support_metrics_Omega_avg(Omega_jmmle, Omega_true, thresholds$Omega)["TPR"],
    Omega_TNR = support_metrics_Omega_avg(Omega_jmmle, Omega_true, thresholds$Omega)["TNR"],
    Omega_FDR = support_metrics_Omega_avg(Omega_jmmle, Omega_true, thresholds$Omega)["FDR"],
    Omega_MCC = support_metrics_Omega_avg(Omega_jmmle, Omega_true, thresholds$Omega)["MCC"],
    Omega_F1  = support_metrics_Omega_avg(Omega_jmmle, Omega_true, thresholds$Omega)["F1"],
    Omega_RF  = rel_frob_array(Omega_jmmle, Omega_true)
  )
  
  ## ---------------------------
  ## Separate
  ## ---------------------------
  B_sep <- array(0, c(p, q, K))
  Omega_sep <- array(0, c(q, q, K))
  
  for (i in 1:K) {
    ff <- l1ML_main(
      Y_list[[i]],
      X_list[[i]],
      lambda = separate_tune$lambda,
      rho = separate_tune$rho,
      initializer = "Lasso",
      screening = separate_tune$screening,
      alpha = separate_tune$alpha,
      method.correction = separate_tune$method.correction,
      ss = separate_tune$ss,
      method.ss = separate_tune$method.ss,
      rho.ss = separate_tune$rho.ss,
      nboot = separate_tune$nboot,
      VERBOSE = FALSE,
      iter_max = separate_tune$iter_max,
      manualbreak = separate_tune$manualbreak
    )
    B_sep[, , i] <- ff$B.est
    Omega_sep[, , i] <- ff$Theta.est
  }
  
  B_sep[abs(B_sep) < 1e-5] <- 0
  Omega_sep[abs(Omega_sep) < 1e-5] <- 0
  
  separate_metrics <- c(
    B_TPR   = support_metrics_B(B_sep, B_true, thresholds$B)["TPR"],
    B_TNR   = support_metrics_B(B_sep, B_true, thresholds$B)["TNR"],
    B_FDR   = support_metrics_B(B_sep, B_true, thresholds$B)["FDR"],
    B_MCC   = support_metrics_B(B_sep, B_true, thresholds$B)["MCC"],
    B_F1    = support_metrics_B(B_sep, B_true, thresholds$B)["F1"],
    B_RF    = rel_frob_array(B_sep, B_true),
    Omega_TPR = support_metrics_Omega_avg(Omega_sep, Omega_true, thresholds$Omega)["TPR"],
    Omega_TNR = support_metrics_Omega_avg(Omega_sep, Omega_true, thresholds$Omega)["TNR"],
    Omega_FDR = support_metrics_Omega_avg(Omega_sep, Omega_true, thresholds$Omega)["FDR"],
    Omega_MCC = support_metrics_Omega_avg(Omega_sep, Omega_true, thresholds$Omega)["MCC"],
    Omega_F1  = support_metrics_Omega_avg(Omega_sep, Omega_true, thresholds$Omega)["F1"],
    Omega_RF  = rel_frob_array(Omega_sep, Omega_true)
  )
  
  out <- list(
    seed = seed,
    metrics = rbind(
      fused = fused_metrics,
      jmmle = jmmle_metrics,
      separate = separate_metrics
    ),
    truth = list(B_true = B_true, Theta_true = Theta_true, Omega_true = Omega_true),
    data = list(X_list = X_list, Y_list = Y_list, Y_indices = Y_indices),
    estimates = list(
      fused = list(B = fit_stage1$B_array, Omega = Omega_fused),
      jmmle = list(B = BB_new.array, Omega = Omega_jmmle),
      separate = list(B = B_sep, Omega = Omega_sep)
    ),
    dgp_args = dgp_args,
    base_dgp_seed = base_seed,
    tuning = list(
      fused = fused_tune,
      jmmle = jmmle_tune,
      separate = separate_tune
    )
  )
  
  inf_res <- compare_inference_all_estimators(
    X_list = X_list,
    Y_list = Y_list,
    B_true = B_true,
    estimates = list(
      fused = list(B = fit_stage1$B_array, Omega = Omega_fused),
      jmmle = list(B = BB_new.array, Omega = Omega_jmmle),
      separate = list(B = B_sep, Omega = Omega_sep)
    ),
    alpha = 0.05,
    diff_thr = 1e-8
  )
  
  inf_res$metrics
  
  if (save_each_rep) {
    saveRDS(out, file.path(out_dir, sprintf("rep_%03d.rds", seed - base_seed + 1L)))
  }
  
  out
}
base_dgp <- generate_testing_dgp_K2(
  n = 120,
  p = 60,
  q = 50,
  pi_B = 5 / 60,
  row_change_prob = 0.30,
  entry_change_prob = 0.10,
  delta_range = c(0.35, 0.55),
  Omega_edge_prob = 5 / 50,
  Omega_weight_range = c(0.14, 0.30),
  Omega_diag_shift = 0.25,
  seed = base_seed
)


#####MAIN:
sim_res <- run_simulation_compare(
  n_rep = 30,
  out_dir = "/blue/li.chen1/zeyu.yuwen/longhdm_run/simulation/sim_results_smooth",
  
  
  dgp_args = list(
    K                  = 10L,
    n                  = 120L,
    p                  = 60L,
    q                  = 50L,
    B_edge_prob        = 0.03,
    B_weight_range     = c(0.35, 0.55),
    B_change_prob      = 0.08,#0.04,
    B_delta_range      = c(0.02, 0.05),
    B_birth_prob       = 0.002,
    B_death_prob       = 0.002,
    B_drift_prob       = 0.15,
    B_drift_range      = c(0.008, 0.015),
    Omega_edge_prob    = 0.10,
    Omega_weight_range = c(0.14, 0.30),
    Omega_diag_shift   = 0.25,
    Omega_change_prob  = 0.10,#0.06,
    Omega_delta_range  = c(0.03, 0.08),
    Omega_birth_prob   = 0.003,
    Omega_death_prob   = 0.003,
    Omega_drift_prob   = 0.25,
    Omega_drift_range  = c(0.01, 0.025)
  ),
  
  fused_tune = list(
    lambda_init = 2.5 * sqrt(log(60) / 100),
    gamma = 0.2 * sqrt(log(30) / 100),
    rho1 = 4.0,
    rho2 = 0.5,
    lambdan =2.5 * sqrt(log(60) / 100),
    zetan = 0.05 * sqrt(log(60) / 100),
    theta_start_iter = 1L,
    maxit_B = 10L,
    tol = 1e-5,
    eps = 5e-3,
    use_union_support = TRUE,
    rho_omega = 0.08,
    xi_n = 0.15,
    eta1 = 2.0,
    eta2 = 2.0,
    eta3 = 2.0,
    maxit_out = 200L,
    tol_out = 1e-4
  )
  ,
  jmmle_tune = list(
    lambda = 0.5 * sqrt(log(60) / 100),
    gamma_grid = sqrt(log(50) / 100) * c(0.3),
    refit_B = FALSE,
    theta_start_iter = 5L,
    maxit = 8L,
    eps = 5e-3
  ),
  separate_tune = list(
    lambda = NULL,
    rho = sqrt(log(50) / 100) * 2.,
    screening = TRUE,
    alpha = 0.3,
    method.correction = "BH",
    ss = TRUE,
    method.ss = "glasso",
    rho.ss = NULL,
    nboot = 10,
    iter_max = 30,
    manualbreak = 30
  )
)

sim_res$summary

