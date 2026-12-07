# Apply the capped Gaussian exceedance rule to one adjacent-pair Z matrix.
# fallback="paper" reproduces main.tex exactly, including its potentially
# anticonservative rejection at b_pq when no t satisfies the FDP inequality.
# fallback="none" makes no rejection in that case and is safer for FDR use.
gaussian_fdr_threshold <- function(Z, alpha = 0.1,
                                   fallback = c("paper", "none")) {
  fallback <- match.arg(fallback)
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z)))
    stop("Z must be a finite numeric p-by-q matrix")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be strictly between zero and one")
  m <- length(Z)
  if (m < 3L) stop("the b_pq formula requires pq >= 3")
  cap <- sqrt(2 * log(m) - 2 * log(log(m)))
  z <- abs(as.vector(Z))
  fdp_hat <- function(t, r) 2 * m * pnorm(t, lower.tail = FALSE) / max(r, 1L)

  # Between consecutive |Z| values, the exceedance count is constant.
  # The first feasible point in such an interval solves the Gaussian tail
  # equation; checking only observed |Z| values would miss that point.
  cuts <- sort(unique(c(0, z[z < cap], cap)))
  z_sorted <- sort(z)
  r_at <- m - findInterval(cuts, z_sorted, left.open = TRUE)
  r_right <- m - findInterval(cuts, z_sorted)
  threshold <- NA_real_
  for (a in seq_along(cuts)) {
    lo <- cuts[a]
    if (fdp_hat(lo, r_at[a]) <= alpha + 1e-12) {
      threshold <- lo
      break
    }
    if (a == length(cuts)) next
    hi <- cuts[a + 1L]
    r_open <- r_right[a]
    root <- qnorm(alpha * max(r_open, 1L) / (2 * m),
                  lower.tail = FALSE)
    if (root > lo && root <= hi + 1e-12) {
      threshold <- min(root, hi)
      break
    }
  }
  qualified <- !is.na(threshold)
  if (!qualified) threshold <- if (fallback == "paper") cap else Inf
  rejected <- matrix(z >= threshold, nrow = nrow(Z), ncol = ncol(Z),
                     dimnames = dimnames(Z))
  list(threshold = threshold, cap = cap, qualified = qualified,
       rejected = rejected, n_rejected = sum(rejected),
       estimated_fdp = if (is.finite(threshold))
         fdp_hat(threshold, sum(rejected)) else 0)
}
