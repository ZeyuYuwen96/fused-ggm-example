# K=5 single-change-point testing DGP, pre-specified contrast groups 3 vs 4.
make_testing_k5 <- function(seed, p, q, n,
                            experiment=c("alternative","null")) {
  experiment <- match.arg(experiment)
  stopifnot(p %in% c(30L,60L),q %in% c(30L,60L),p!=q,n==100L)
  set.seed(as.integer(seed))
  K <- 5L
  B0 <- matrix(0,p,q)
  ids <- sample.int(p*q,floor(.08*p*q))
  B0[ids] <- .6*sample(c(-1,1),length(ids),replace=TRUE)
  D <- if (experiment=="null") matrix(0,p,q) else
    matrix(sample(c(-.6,0,.6),p*q,replace=TRUE,
                  prob=c(.025,.95,.025)),p,q)
  B <- array(0,c(p,q,K))
  for (k in seq_len(K)) B[,,k] <- if (k<=3L) B0 else B0+D

  edge_target <- if (q==60L) 45L else 22L
  pairs <- which(upper.tri(matrix(FALSE,q,q)),arr.ind=TRUE)
  repeat {
    degree <- integer(q)
    chosen <- integer(0)
    for (r in sample.int(nrow(pairs))) {
      i <- pairs[r,1]; j <- pairs[r,2]
      if (degree[i]<2L && degree[j]<2L) {
        chosen <- c(chosen,r)
        degree[i] <- degree[i]+1L
        degree[j] <- degree[j]+1L
        if (length(chosen)==edge_target) break
      }
    }
    if (length(chosen)==edge_target) break
  }
  Omega0 <- diag(q)
  edge_sign <- sample(c(-1,1),edge_target,replace=TRUE)
  for (r in seq_len(edge_target)) {
    i <- pairs[chosen[r],1]; j <- pairs[chosen[r],2]
    Omega0[i,j] <- Omega0[j,i] <- .18*edge_sign[r]
  }
  eig_min <- min(eigen(Omega0,symmetric=TRUE,only.values=TRUE)$values)
  omega_sq <- crossprod(Omega0)
  e3_margin <- min(diag(omega_sq)-
                   (rowSums(abs(omega_sq))-abs(diag(omega_sq))))
  stopifnot(eig_min>0,e3_margin>0,max(degree)<=2L)
  Sigma0 <- solve(Omega0)
  Omega <- array(0,c(q,q,K))
  X <- Y <- E <- vector("list",K)
  for (k in seq_len(K)) {
    Omega[,,k] <- Omega0
    X[[k]] <- matrix(rnorm(n*p),n,p)
    E[[k]] <- MASS::mvrnorm(n,rep(0,q),Sigma0)
    Y[[k]] <- X[[k]]%*%B[,,k]+E[[k]]
  }
  list(seed=as.integer(seed),experiment=experiment,p=p,q=q,n=n,K=K,
       X_list=X,Y_list=Y,E_list=E,
       Y_indices=lapply(seq_len(K),function(k) rep(k,n)),
       B_true=B,B_baseline=B0,D_true=D,Delta_true=D,
       entry_alt=D!=0,row_alt=rowSums(D!=0)>0,
       contrast=c(3L,4L),Omega_true=Omega,
       Sigma_list=replicate(K,Sigma0,simplify=FALSE),
       graph_edges=edge_target,graph_max_degree=max(degree),
       min_omega_eigenvalue=eig_min,min_E3_margin=e3_margin)
}

check_testing_k5 <- function(d) {
  stopifnot(d$K==5L,identical(d$contrast,c(3L,4L)),
            identical(dim(d$B_true),c(d$p,d$q,5L)),
            sum(d$B_baseline!=0)==floor(.08*d$p*d$q),
            all(abs(d$B_baseline[d$B_baseline!=0])==.6),
            all(d$B_true[,,1]==d$B_baseline),
            all(d$B_true[,,2]==d$B_baseline),
            all(d$B_true[,,3]==d$B_baseline),
            max(abs(d$B_true[,,4]-d$B_baseline-d$D_true))<1e-12,
            max(abs(d$B_true[,,5]-d$B_baseline-d$D_true))<1e-12,
            all(abs(d$D_true[d$D_true!=0])==.6),
            all(d$Omega_true[,,1]==d$Omega_true[,,5]),
            d$graph_max_degree<=2L,d$min_omega_eigenvalue>0,
            d$min_E3_margin>0,
            all(vapply(seq_len(5L),function(k)
              identical(d$Y_list[[k]],
                        d$X_list[[k]]%*%d$B_true[,,k]+d$E_list[[k]]),
              logical(1))))
  if (d$experiment=="null") stopifnot(all(d$D_true==0))
  invisible(TRUE)
}
