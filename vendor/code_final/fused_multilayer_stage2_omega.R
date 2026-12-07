suppressPackageStartupMessages({
  library(Matrix)
})

soft_threshold <- function(x, tau) sign(x) * pmax(abs(x) - tau, 0)

soft_threshold_offdiag_support <- function(X, tau, E) {
  Z <- X
  offdiag <- row(Z) != col(Z)
  allowed <- (E != 0) & offdiag
  blocked <- (E == 0) & offdiag
  Z[allowed] <- soft_threshold(Z[allowed], tau)
  Z[blocked] <- 0
  Z <- (Z + t(Z)) / 2
  diag(Z) <- diag(X)
  Z
}

update_omega_k <- function(S, C_H, C_Z, eta1, eta3) {
  c_total <- eta1 + eta3
  R <- eta1 * C_H + eta3 * C_Z - S
  R <- (R + t(R)) / 2
  eig  <- eigen(R, symmetric = TRUE)
  r    <- eig$values
  vecs <- eig$vectors
  d <- (r + sqrt(r^2 + 4 * c_total)) / (2 * c_total)
  Omega <- vecs %*% diag(d) %*% t(vecs)
  Omega <- (Omega + t(Omega)) / 2
  eig2  <- eigen(Omega, symmetric = TRUE)
  d2    <- pmax(eig2$values, 1e-6)
  eig2$vectors %*% diag(d2) %*% t(eig2$vectors)
}

solve_H_cholesky <- function(V_list, W_list, eta_bar, K, q) {
  l <- matrix(0, K, K)
  l[1, 1] <- sqrt(1 + eta_bar)
  for (k in seq_len(K - 2) + 1) {
    l[k, k-1] <- -eta_bar / l[k-1, k-1]
    l[k, k]   <- sqrt(1 + 2*eta_bar - l[k, k-1]^2)
  }
  l[K, K-1] <- -eta_bar / l[K-1, K-1]
  l[K, K]   <- sqrt(1 + eta_bar - l[K, K-1]^2)
  B_list <- vector("list", K)
  B_list[[1]] <- V_list[[1]] - eta_bar * W_list[[1]]
  B_list[[K]] <- V_list[[K]] + eta_bar * W_list[[K-1]]
  if (K >= 3) {
    for (k in seq(2, K-1)) {
      B_list[[k]] <- V_list[[k]] + eta_bar * (W_list[[k-1]] - W_list[[k]])
    }
  }
  f_list <- vector("list", K)
  f_list[[1]] <- B_list[[1]] / l[1, 1]
  for (k in seq(2, K)) {
    f_list[[k]] <- (B_list[[k]] - l[k, k-1] * f_list[[k-1]]) / l[k, k]
  }
  H_list <- vector("list", K)
  H_list[[K]] <- f_list[[K]] / l[K, K]
  for (k in seq(K-1, 1)) {
    H_list[[k]] <- (f_list[[k]] - l[k+1, k] * H_list[[k+1]]) / l[k, k]
  }
  M_list <- lapply(seq_len(K-1), function(k) H_list[[k+1]] - H_list[[k]])
  list(H_list = H_list, M_list = M_list)
}

fit_stage2_omega <- function(S_list,
                             Ahat_list,
                             rho_omega,
                             xi_n,
                             eta1      = 2.0,
                             eta3      = 2.0,
                             eta2      = 2.0,
                             maxit_out = 200L,
                             tol_out   = 1e-4,
                             verbose   = TRUE) {
  K       <- length(S_list)
  q       <- nrow(S_list[[1]])
  eta_bar <- eta2 / eta1

  Omega_list <- lapply(seq_len(K), function(k) {
    O   <- diag(1 / pmax(diag(S_list[[k]]), 0.1))
    E   <- Ahat_list[[k]]
    off <- (E == 0); diag(off) <- FALSE
    O[off] <- 0
    O
  })

  H_list <- lapply(Omega_list, function(O) O)
  Z_list <- lapply(seq_len(K), function(k) {
    soft_threshold_offdiag_support(Omega_list[[k]], rho_omega/eta3, Ahat_list[[k]])
  })
  G_list <- lapply(seq_len(K-1), function(k) Omega_list[[k+1]] - Omega_list[[k]])
  M_list <- lapply(seq_len(K-1), function(k) H_list[[k+1]] - H_list[[k]])
  T_list <- lapply(seq_len(K),   function(k) matrix(0, q, q))
  U_list <- lapply(seq_len(K),   function(k) matrix(0, q, q))
  N_list <- lapply(seq_len(K-1), function(k) matrix(0, q, q))

  history <- data.frame(iter=integer(), maxDiffOmega=numeric(),
                        maxDiffZ=numeric(), maxDiffG=numeric(),
                        maxPrimal=numeric())

  for (iter in seq_len(maxit_out)) {
    Omega_old <- Omega_list
    Z_old     <- Z_list
    G_old     <- G_list

    for (k in seq_len(K)) {
      Omega_list[[k]] <- update_omega_k(
        S    = S_list[[k]],
        C_H  = H_list[[k]] - T_list[[k]],
        C_Z  = Z_list[[k]] - U_list[[k]],
        eta1 = eta1, eta3 = eta3
      )
    }

    for (k in seq_len(K)) {
      Z_list[[k]] <- soft_threshold_offdiag_support(
        Omega_list[[k]] + U_list[[k]], rho_omega/eta3, Ahat_list[[k]])
    }

    for (k in seq_len(K-1)) {
      G_list[[k]] <- soft_threshold(M_list[[k]] - N_list[[k]], xi_n/eta2)
    }

    V_list <- lapply(seq_len(K),   function(k) Omega_list[[k]] + T_list[[k]])
    W_list <- lapply(seq_len(K-1), function(k) G_list[[k]]     + N_list[[k]])
    HM     <- solve_H_cholesky(V_list, W_list, eta_bar, K, q)
    H_list <- HM$H_list
    M_list <- HM$M_list

    for (k in seq_len(K)) {
      T_list[[k]] <- T_list[[k]] + Omega_list[[k]] - H_list[[k]]
      U_list[[k]] <- U_list[[k]] + Omega_list[[k]] - Z_list[[k]]
    }
    for (k in seq_len(K-1)) {
      N_list[[k]] <- N_list[[k]] + G_list[[k]] - M_list[[k]]
    }

    maxDiffOmega <- max(sapply(seq_len(K), function(k)
      max(abs(Omega_list[[k]] - Omega_old[[k]]))))
    maxDiffZ <- max(sapply(seq_len(K), function(k)
      max(abs(Z_list[[k]] - Z_old[[k]]))))
    maxDiffG <- max(sapply(seq_len(K-1), function(k)
      max(abs(G_list[[k]] - G_old[[k]]))))
    maxPrimal <- max(
      max(sapply(seq_len(K),   function(k) max(abs(Omega_list[[k]] - H_list[[k]])))),
      max(sapply(seq_len(K),   function(k) max(abs(Omega_list[[k]] - Z_list[[k]])))),
      max(sapply(seq_len(K-1), function(k) max(abs(G_list[[k]]     - M_list[[k]])))))

    history <- rbind(history, data.frame(iter=iter,
      maxDiffOmega=maxDiffOmega, maxDiffZ=maxDiffZ,
      maxDiffG=maxDiffG, maxPrimal=maxPrimal))

    if (verbose && (iter%%20==0 || iter==1)) {
      cat(sprintf(
        "Omega iter=%3d | dOmega=%.5f | dZ=%.5f | dG=%.5f | primal=%.5f\n",
        iter, maxDiffOmega, maxDiffZ, maxDiffG, maxPrimal))
    }

    if (maxDiffOmega < tol_out && maxPrimal < tol_out) {
      if (verbose) cat("Stage 2 converged at iter", iter, "\n")
      return(list(Omega_list=Z_list, G_list=G_list,
                  converged=TRUE, history=history))
    }
  }

  warning("Stage 2 did not converge within maxit_out iterations")
  list(Omega_list=Z_list, G_list=G_list, converged=FALSE, history=history)
}

summarise_omega <- function(Omega_list, Omega_true=NULL,
                            tol_thresh=1e-3,
                            eval_thresholds=c(5e-3, 2e-2, 5e-2)) {
  K <- length(Omega_list)
  q <- nrow(Omega_list[[1]])
  cat("\n=== Stage 2 Omega summary ===\n")
  cat("K =", K, " q =", q, "\n")
  for (k in seq_len(K)) {
    O  <- Omega_list[[k]]
    sp <- mean(abs(O[upper.tri(O)]) > tol_thresh)
    msg <- sprintf("est sparsity=%.4f  min_eig=%.5f  max|off-diag|=%.4f",
                   sp, min(eigen(O,only.values=TRUE)$values),
                   max(abs(O[upper.tri(O)])))
    if (!is.null(Omega_true)) {
      Ot <- Omega_true[,,k]
      msg <- paste0(msg, sprintf("  |  true sparsity=%.4f", 
                                  mean(abs(Ot[upper.tri(Ot)]) > tol_thresh)))
    }
    cat(sprintf("  Omega^%d : %s\n", k, msg))
  }
  cat("\nOmega fused diagnostics:\n")
  for (k in seq_len(K-1)) {
    cat(sprintf("  k=%d->%d : %.4f\n", k, k+1,
                norm(Omega_list[[k+1]]-Omega_list[[k]],"F")))
  }
  if (!is.null(Omega_true)) {
    ev <- function(TP,TN,FP,FN) {
      TP<-as.double(TP);TN<-as.double(TN)
      FP<-as.double(FP);FN<-as.double(FN)
      TPR <- if((TP+FN)==0) NA else TP/(TP+FN)
      TNR <- if((TN+FP)==0) NA else TN/(TN+FP)
      FDR <- if((TP+FP)==0) NA else FP/(TP+FP)
      d   <- (TP+FP)*(TP+FN)*(TN+FP)*(TN+FN)
      MCC <- if(!is.finite(d)||d<=0) NA else (TP*TN-FP*FN)/sqrt(d)
      F1  <- if((2*TP+FP+FN)==0) NA else 2*TP/(2*TP+FP+FN)
      c(TPR=TPR,TNR=TNR,FDR=FDR,MCC=MCC,F1=F1)
    }
    for (thr in eval_thresholds) {
      cat(sprintf("\nOmega support recovery (threshold=%.0e):\n", thr))
      for (k in seq_len(K)) {
        upper   <- upper.tri(Omega_list[[k]])
        truth_u <- abs(Omega_true[,,k][upper]) > thr
        est_u   <- abs(Omega_list[[k]][upper])  > thr
        m <- ev(sum(truth_u&est_u), sum(!truth_u&!est_u),
                sum(!truth_u&est_u), sum(truth_u&!est_u))
        cat(sprintf("  Group %d: TPR=%.3f TNR=%.3f FDR=%.3f MCC=%.3f F1=%.3f\n",
                    k, m["TPR"],m["TNR"],m["FDR"],m["MCC"],m["F1"]))
      }
    }
  }
  cat("\nPositive definiteness:\n")
  for (k in seq_len(K)) {
    eigs <- eigen(Omega_list[[k]], only.values=TRUE)$values
    cat(sprintf("  Omega^%d: min_eig=%.5f  %s\n", k, min(eigs),
                ifelse(min(eigs)>0,"PD ok","*** NOT PD ***")))
  }
}




