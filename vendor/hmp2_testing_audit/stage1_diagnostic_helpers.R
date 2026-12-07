suppressPackageStartupMessages({
  library(Matrix)
})

## ============================================================
## fused_multilayer_stage1_helpers.R  (final clean version)
##
## All Stage-1 helper functions for the fused multilayer model.
##
## Changes from original:
##   - evaluate(): as.numeric -> as.double (fixes integer overflow in MCC)
##   - build_theta_groups_same(): added (consistent with fused assumption)
##   - verbose progress prints every 5 iterations
## ============================================================

## ---- metrics -----------------------------------------------

evaluate <- function(TP, TN, FP, FN) {
  ## use as.double throughout to avoid integer overflow in MCC denominator
  TP <- as.double(TP); TN <- as.double(TN)
  FP <- as.double(FP); FN <- as.double(FN)

  TPR <- if ((TP+FN)==0) NA else TP/(TP+FN)
  TNR <- if ((TN+FP)==0) NA else TN/(TN+FP)
  FDR <- if ((TP+FP)==0) NA else FP/(TP+FP)

  denom <- (TP+FP)*(TP+FN)*(TN+FP)*(TN+FN)
  MCC   <- if (!is.finite(denom)||denom<=0) NA else
             (TP*TN - FP*FN)/sqrt(denom)
  F1    <- if ((2*TP+FP+FN)==0) NA else 2*TP/(2*TP+FP+FN)

  c(TPR=TPR, TNR=TNR, FDR=FDR, MCC=MCC, F1=F1)
}

sparsity_ <- function(B, tol = 1e-6) mean(abs(c(B)) > tol)

## ---- Theta group structures --------------------------------

## build_theta_groups_same:
## Every (j,j') edge shares ONE group id across all K layers.
## This is consistent with the fused model smoothness assumption:
## if edge (j,j') is active in group k it is very likely active in k+1.
## Replaces dgp$Theta_groups which fragments edges into size-1 groups
## (based on tiny Omega perturbations) giving JSEM no cross-layer borrowing.
build_theta_groups_same <- function(K, q) {
  group_counter <- 0L
  Theta_groups  <- vector("list", q)
  for (j in seq_len(q)) {
    G <- matrix(0L, nrow=K, ncol=q-1L)
    for (col in seq_len(q-1L)) {
      group_counter <- group_counter + 1L
      G[, col]      <- group_counter   ## same group id for all K rows
    }
    Theta_groups[[j]] <- G
  }
  Theta_groups
}

## ---- fused-penalty matrices --------------------------------

## D: (K-1)p x Kp first-difference matrix
make_D <- function(K, p) {
  coef_D <- matrix(0, nrow=K-1, ncol=K)
  for (i in seq_len(K-1)) {
    coef_D[i, i]   <- -1
    coef_D[i, i+1] <-  1
  }
  kronecker(coef_D, diag(p))
}

make_DtD <- function(K, p) {
  D <- make_D(K, p)
  crossprod(D)
}

## ---- soft thresholding -------------------------------------

soft_threshold <- function(x, lambda) sign(x) * pmax(abs(x)-lambda, 0)

## ---- penalty expansion helpers -----------------------------

expand_group_penalty <- function(value, K, name) {
  if (length(value) == 1L) {
    return(rep(as.numeric(value), K))
  }
  if (length(value) == K) {
    return(as.numeric(value))
  }
  stop(sprintf(
    "%s must have length 1 or K=%d; got length %d.",
    name, K, length(value)
  ))
}

expand_group_penalty_matrix <- function(value, K, p, q, name) {
  pen_k <- expand_group_penalty(value, K, name)
  pen_mat <- matrix(0, nrow = p * K, ncol = q)
  for (k in seq_len(K)) {
    rows <- ((k - 1L) * p + 1L):(k * p)
    pen_mat[rows, ] <- pen_k[k]
  }
  pen_mat
}

expand_jsem_penalty <- function(value, q) {
  if (length(value) == 1L) {
    return(rep(as.numeric(value), q))
  }
  if (length(value) == q) {
    return(as.numeric(value))
  }
  stop(sprintf(
    paste(
      "gamma must have length 1 or q=%d for JSEM.",
      "This JSEM implementation supports one penalty per nodewise regression,",
      "not one penalty per layer."
    ),
    q
  ))
}

## ---- B array utilities -------------------------------------

stack_B_array <- function(B_array) {
  do.call(rbind, lapply(seq_len(dim(B_array)[3]), function(k) B_array[,,k]))
}

unstack_B_matrix <- function(B_mat, p, q, K) {
  arr <- array(0, dim=c(p,q,K))
  for (j in seq_len(q)) {
    arr[,j,] <- matrix(B_mat[,j], nrow=p, ncol=K)
  }
  arr
}

## ---- residual / sample-covariance --------------------------

compute_residuals <- function(X_list, Y_list, B_array) {
  lapply(seq_along(X_list), function(k) {
    Y_list[[k]] - X_list[[k]] %*% B_array[,,k]
  })
}

compute_S_list <- function(X_list, Y_list, B_array, n_array=NULL) {
  K <- length(X_list)
  if (is.null(n_array)) n_array <- vapply(X_list, nrow, numeric(1))
  lapply(seq_len(K), function(k) {
    E <- Y_list[[k]] - X_list[[k]] %*% B_array[,,k]
    crossprod(E) / n_array[k]
  })
}

## ---- support construction ----------------------------------

## use_union=TRUE (recommended):
##   any edge present in at least one group enters all Ahat_list entries
##   conservative — avoids missed edges in downstream Omega refit
build_supports_from_theta <- function(Theta_array, eps=1e-5,
                                      use_union=TRUE) {
  K <- dim(Theta_array)[3]
  q <- dim(Theta_array)[1]

  Ehat_list <- lapply(seq_len(K), function(k) {
    A <- (abs(Theta_array[,,k]) > eps) | (abs(t(Theta_array[,,k])) > eps)
    diag(A) <- FALSE
    storage.mode(A) <- "numeric"
    A
  })

  E_union <- Reduce(pmax, Ehat_list)
  diag(E_union) <- 0

  Ahat_list <- if (use_union) {
    replicate(K, E_union, simplify=FALSE)
  } else {
    Ehat_list
  }

  list(Ehat_list=Ehat_list, E_union=E_union, Ahat_list=Ahat_list)
}

## ---- ADMM sub-problem updates ------------------------------

## B-update: solve the normal equation for stacked coefficient matrix
update_B_fixed <- function(XD_inv, Ehat_list, Theta_array,
                            X, Y, a, U, b, V,
                            n_long, D, rho1, rho2,
                            K, q, p) {
  B       <- matrix(0, nrow=p*K, ncol=q)
  B_array <- array(0, dim=c(p,q,K))

  for (j in seq_len(q)) {
    theta_term <- unlist(lapply(seq_len(K), function(k) {
      Ehat_list[[k]][,-j,drop=FALSE] %*% Theta_array[-j,j,k]
    }))
    tilde_y_j <- Y[,j] - theta_term

    rhs <- crossprod(X, (1/n_long) * tilde_y_j) +
      0.5*rho1*(a[,j] - U[,j]) +
      0.5*rho2*crossprod(D, b[,j] - V[,j])

    B[,j]        <- as.vector(XD_inv %*% rhs)
    B_array[,j,] <- matrix(B[,j], nrow=p, ncol=K)
  }

  list(B=B, B_array=B_array)
}

## a-update: elementwise soft-threshold (l1 sparsity on B)
update_a_fixed <- function(B, U, lambdan, rho1) {
  soft_threshold(B + U, lambdan/rho1)
}

## b-update: elementwise soft-threshold (fused penalty on DB)
update_b_fixed <- function(B, V, D, zetan, rho2) {
  soft_threshold(D %*% B + V, zetan/rho2)
}

## ---- Stage-1 main driver -----------------------------------

fit_stage1_beta_theta <- function(X_list, Y_list,
                                  Theta_groups, Y_indices,
                                  l1LS_Main, JSEM,
                                  lambda_init,
                                  gamma,
                                  rho1,
                                  rho2,
                                  lambdan,
                                  zetan,
                                  maxit_B          = 60L,
                                  theta_start_iter = 1L,
                                  tol              = 1e-5,
                                  div_threshold    = 15,
                                  verbose          = TRUE) {
  K       <- length(X_list)
  p       <- ncol(X_list[[1]])
  q       <- ncol(Y_list[[1]])
  n_array <- vapply(X_list, nrow, numeric(1))
  lambda_init_k <- expand_group_penalty(lambda_init, K, "lambda_init")
  lambdan_mat   <- expand_group_penalty_matrix(lambdan, K, p, q, "lambdan")
  gamma_vec     <- expand_jsem_penalty(gamma, q)

  Y      <- do.call(rbind, Y_list)
  X      <- as.matrix(bdiag(X_list))
  n_long <- rep(n_array, n_array)
  X_weighted <- X / sqrt(n_long)

  D   <- make_D(K, p)
  DtD <- make_DtD(K, p)

  ## ---- initialise B with per-group Lasso ----
  B_array   <- array(0, dim=c(p,q,K))
  Ehat_list <- vector("list", K)

  for (k in seq_len(K)) {
    fit_B <- l1LS_Main(
      Y_list[[k]], X_list[[k]],
      skeleton.hat = matrix(1, p, q),
      lambda       = lambda_init_k[k],
      initializer  = "Lasso"
    )
    B_array[,,k]  <- fit_B$B0
    Ehat_list[[k]] <- Y_list[[k]] - X_list[[k]] %*% fit_B$B0
  }

  ## ---- initialise Theta with JSEM on pooled residuals ----
  jsem_init <- JSEM(
    do.call(rbind, Ehat_list),
    unlist(Y_indices),
    Theta_groups,
    lambda = gamma_vec
  )
  Theta_array <- array(0, dim=c(q,q,K))
  for (k in seq_len(K)) Theta_array[,,k] <- jsem_init$Theta[[k]]

  ## ---- precompute (X'X/n + rho1/2 I + rho2/2 D'D)^{-1} ----
  XD_inv <- solve(
    crossprod(X_weighted) +
    0.5*rho1*diag(p*K) +
    0.5*rho2*DtD
  )

  ## ---- ADMM variables ----
  B_long <- stack_B_array(B_array)
  a      <- B_long
  b      <- D %*% B_long
  U      <- matrix(0, nrow=p*K,       ncol=q)
  V      <- matrix(0, nrow=p*(K-1),   ncol=q)
  stopped_for <- "maxit_B"

  ## ---- main loop ----
  for (iter in seq_len(maxit_B)) {
    B_old     <- B_long
    Theta_old <- Theta_array

    ## B-step
    upd <- update_B_fixed(
      XD_inv=XD_inv, Ehat_list=Ehat_list, Theta_array=Theta_old,
      X=X, Y=Y, a=a, U=U, b=b, V=V,
      n_long=n_long, D=D, rho1=rho1, rho2=rho2, K=K, q=q, p=p
    )
    B_long  <- upd$B
    B_array <- upd$B_array

    Ehat_list <- compute_residuals(X_list, Y_list, B_array)

    a <- update_a_fixed(B_long, U, lambdan_mat, rho1)
    b <- update_b_fixed(B_long, V, D, zetan, rho2)
    U <- U + B_long - a
    V <- V + D %*% B_long - b

    ## Theta-step
    if (iter >= theta_start_iter) {
      jsem_fit <- JSEM(
        do.call(rbind, Ehat_list),
        unlist(Y_indices),
        Theta_groups,
        lambda = gamma_vec
      )
      for (k in seq_len(K)) Theta_array[,,k] <- jsem_fit$Theta[[k]]
    }

    diff_B     <- sqrt(sum((B_long - B_old)^2))
    diff_Theta <- sqrt(sum((Theta_array - Theta_old)^2))

    if (verbose && (iter%%5==0 || iter==1)) {
      cat(sprintf(
        "iter=%3d | max|B|=%.4f | max|Th|=%.4f | diffB=%.5f | diffTh=%.5f\n",
        iter, max(abs(B_long)), max(abs(Theta_array)), diff_B, diff_Theta
      ))
    }

    if (max(abs(B_long))>div_threshold ||
        max(abs(Theta_array))>div_threshold) {
      warning(sprintf("Stage 1 diverged at iteration %d", iter))
      stopped_for <- "diverged"
      break
    }
    if (diff_B < tol) {
      if (verbose) cat("Stage 1 converged at iter", iter, "\n")
      stopped_for <- "diff_B"
      break
    }
  }

  list(
    B_array     = B_array,
    a_array     = unstack_B_matrix(a, p, q, K),
    B_a_inf     = max(abs(B_long-a)),
    DB_b_inf    = max(abs(D %*% B_long-b)),
    iterations  = iter,
    stopped_for = stopped_for,
    diff_B      = diff_B,
    diff_Theta  = diff_Theta,
    Theta_array = Theta_array,
    Ehat_list   = Ehat_list,
    S_list      = compute_S_list(X_list, Y_list, B_array, n_array),
    D           = D,
    DtD         = DtD
  )
}
