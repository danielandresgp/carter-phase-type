# ==============================================================================
# Reproducible code for:
# "On the rarity of technological life under major evolutionary transitions"
# Author: Daniel Andres Díaz—Pachón
#
# Uses only base R (no external packages required).
# Reproduces Tables 1-3, Figures 1-2 (data + PDF plots), and all Section 5 C2
# numerical checks.
# ==============================================================================

A <- 3.8   # Lower end of habitable window (Gyr)
B <- 5.5   # Upper end of habitable window (Gyr)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

# Exact Erlang / Gamma(N, rate = lam) probability on [a, b], avoiding
# catastrophic cancellation in both the left and right tails.
prob_gamma_interval <- function(N, lam, a = A, b = B) {
  if (lam * b < 1.0) {
    pgamma(b, shape = N, rate = lam, lower.tail = TRUE) -
      pgamma(a, shape = N, rate = lam, lower.tail = TRUE)
  } else {
    pgamma(a, shape = N, rate = lam, lower.tail = FALSE) -
      pgamma(b, shape = N, rate = lam, lower.tail = FALSE)
  }
}

# Exact phase-type absorption probability P(tau in [a, b]) for constant forward
# rate lam (x -> x+1) and constant nearest-neighbor reverse rate mu (x -> x-1,
# for x = 1, ..., N-1), computed via Abel-summed uniformization:
#
#   P(tau in [a, b]) = sum_{m >= N} d_m * [P(Pois(q*b) >= m) - P(Pois(q*a) >= m)]
#
# where d_m >= 0 is the probability of absorbing on step m of the uniformized
# discrete-time chain. Every summand is nonnegative -> zero cancellation.
prob_ph_extinction <- function(N, lam, mu, a = A, b = B) {
  if (mu == 0 || N == 1) {
    return(prob_gamma_interval(N, lam, a, b))
  }

  # Transient sub-generator S on states 0, ..., N-1 (1-indexed: 1..N)
  S <- matrix(0, nrow = N, ncol = N)
  for (i in seq_len(N)) {
    S[i, i] <- -lam
    if (i < N) S[i, i + 1] <- lam
    if (i > 1) {
      S[i, i - 1] <- mu
      S[i, i] <- S[i, i] - mu
    }
  }

  q <- max(-diag(S))
  T_mat <- diag(N) + S / q
  p_abs <- lam / q

  qa <- q * a
  qb <- q * b
  # Truncation horizon where P(Pois(qb) >= M) < 1e-30
  M <- ceiling(qb + 12 * sqrt(qb) + 50)

  v <- rep(0, N)
  v[1] <- 1.0
  total <- 0.0

  for (m in seq_len(M)) {
    d_m <- v[N] * p_abs
    if (d_m > 0) {
      if (m <= qa) {
        w_m <- ppois(m - 1, qa, lower.tail = TRUE) -
               ppois(m - 1, qb, lower.tail = TRUE)
      } else {
        w_m <- ppois(m - 1, qb, lower.tail = FALSE) -
               ppois(m - 1, qa, lower.tail = FALSE)
      }
      total <- total + d_m * w_m
    }
    v <- as.vector(v %*% T_mat)
  }
  total
}

# Format numbers in scientific notation for LaTeX tables
fmt_e <- function(x) sprintf("%.2e", x)

fmt_latex_sci <- function(x, digits = 2) {
  e <- floor(log10(abs(x)))
  m <- round(x / 10^e, digits)
  if (m >= 10) {
    m <- m / 10
    e <- e + 1
  }
  sprintf("$%.*f \\times 10^{%d}$", digits, m, e)
}

# ------------------------------------------------------------------------------
# TABLE 1: Pure-forward exact suprema P_{k,N}^{lambda}(l), k = -4..0, N = 1..6
# ------------------------------------------------------------------------------
cat("=== TABLE 1: Pure-forward probabilities P_{k,N}^lambda(l) ===\n")
k_vals_t1 <- -4:0
tab1 <- matrix(NA_real_, nrow = 6, ncol = length(k_vals_t1),
               dimnames = list(paste0("N=", 1:6), paste0("k=", k_vals_t1)))

for (N in 1:6) {
  for (j in seq_along(k_vals_t1)) {
    lam <- 10^(k_vals_t1[j] - 1)
    tab1[N, j] <- prob_gamma_interval(N, lam)
  }
  cat(sprintf("%d & %s \\\\\n",
              N, paste(sapply(tab1[N, ], fmt_e), collapse = " & ")))
}

# ------------------------------------------------------------------------------
# TABLE 2: Exact probabilities with nearest-neighbor extinctions mu = 1,5,20,100
# ------------------------------------------------------------------------------
cat("\n=== TABLE 2: Exact phase-type probabilities with extinctions ===\n")
mu_vals <- c(1, 5, 20, 100)
k_vals_t2 <- c(-1, -2, -3)
tab2_rows <- list()

for (N in 2:6) {
  for (k in k_vals_t2) {
    lam <- 10^(k - 1)
    vals <- sapply(mu_vals, function(mu) prob_ph_extinction(N, lam, mu))
    tab2_rows[[length(tab2_rows) + 1]] <- data.frame(
      N = N, k = k, mu1 = vals[1], mu5 = vals[2], mu20 = vals[3], mu100 = vals[4]
    )
    cat(sprintf("%d & %d & %s \\\\\n",
                N, k, paste(sapply(vals, fmt_e), collapse = " & ")))
  }
}
tab2 <- do.call(rbind, tab2_rows)

# ------------------------------------------------------------------------------
# TABLE 3: Theorem 1 & Corollary 1 upper bounds (C2 crossover band & dual C1)
# ------------------------------------------------------------------------------
cat("\n=== TABLE 3: Theorem 1 / Corollary 1 bounds on [3.8, 5.5] Gyr ===\n")
for (N in 1:6) {
  band01 <- pgamma(A, shape = N, rate = 0.1, lower.tail = FALSE) -
            pgamma(B, shape = N, rate = 1.0, lower.tail = FALSE)
  s1 <- pgamma(A, shape = N, rate = 1.0,   lower.tail = FALSE)
  s2 <- pgamma(A, shape = N, rate = 10.0,  lower.tail = FALSE)
  s3 <- pgamma(A, shape = N, rate = 100.0, lower.tail = FALSE)
  cat(sprintf("%d & $%.3f$ & %s & %s & %s \\\\\n",
              N, band01, fmt_latex_sci(s1), fmt_latex_sci(s2), fmt_latex_sci(s3)))
}

# ------------------------------------------------------------------------------
# SECTION 5: Scenario C2 numerical checks
# ------------------------------------------------------------------------------
cat("\n=== SECTION 5: Scenario C2 numerical checks ===\n")
lam_crit <- log(B / A) / (B - A)
cat(sprintf("lambda_crit = %.6f Gyr^-1 (mean step time = %.4f Gyr)\n",
            lam_crit, 1 / lam_crit))

for (N in 1:6) {
  p_crit <- prob_gamma_interval(N, lam_crit)
  p_par  <- prob_gamma_interval(N, N / 10)
  lam_opt <- min(1.0, N * lam_crit)
  p_opt   <- prob_gamma_interval(N, lam_opt)
  p_unc   <- prob_gamma_interval(N, N * lam_crit)
  cat(sprintf("N=%d: P(lam_crit)=%.4e | P(N/10)=%.4f | P_opt[0.1,1]=%.4f (lam=%.4f) | P_unc=%.4f\n",
              N, p_crit, p_par, p_opt, lam_opt, p_unc))
}

cat("\nTheorem 1 upper bound on [0.1, 1] for large N:\n")
for (N in c(6, 10, 15, 20)) {
  ub <- pgamma(A, shape = N, rate = 0.1, lower.tail = FALSE) -
        pgamma(B, shape = N, rate = 1.0, lower.tail = FALSE)
  cat(sprintf("  N=%2d: %.3e\n", N, ub))
}

# ------------------------------------------------------------------------------
# FIGURES 1 & 2: Print exact log10 coordinates (for TikZ/pgfplots) & save PDFs
# ------------------------------------------------------------------------------
cat("\n=== FIGURE 1 coordinates: (k, log10 P_{k,N}^lambda(l)) ===\n")
for (N in 1:6) {
  coords <- paste(sprintf("(%d, %.4f)", k_vals_t1, log10(tab1[N, ])), collapse = " ")
  cat(sprintf("N=%d: %s\n", N, coords))
}

cat("\n=== FIGURE 2 coordinates: mu = 5 dashed curves, k = -3..-1 ===\n")
k_fig2 <- -3:-1
for (N in 1:6) {
  vals_mu5 <- sapply(k_fig2, function(k) prob_ph_extinction(N, 10^(k - 1), mu = 5))
  coords <- paste(sprintf("(%d, %.4f)", k_fig2, log10(vals_mu5)), collapse = " ")
  cat(sprintf("N=%d (mu=5): %s\n", N, coords))
}

# Optional: generate standalone PDF verification plots
cols <- c("#0000CC", "#CC0000", "#8B5A2B", "#000000", "#006666", "#800040")
pchs <- c(19, 15, 19, 8, 18, 17)

pdf("Figure1.pdf", width = 5.5, height = 4.0)
plot(NA, xlim = c(-4, 0), ylim = c(-30, 0),
     xlab = expression(k), ylab = expression(log[10]~P[list(k,N)]^lambda*(l)),
     xaxt = "n", las = 1)
axis(1, at = -4:0)
grid(col = "gray85")
for (N in 1:6) {
  lines(k_vals_t1, log10(tab1[N, ]), type = "b", col = cols[N], pch = pchs[N], lwd = 1.6)
}
legend("bottomright", legend = paste0("N = ", 1:6), col = cols, pch = pchs,
       lwd = 1.6, bg = "white", cex = 0.85)
dev.off()

pdf("Figure2.pdf", width = 5.5, height = 4.0)
plot(NA, xlim = c(-3, -1), ylim = c(-30, 0),
     xlab = expression(k), ylab = expression(log[10]~P(tau %in% l)),
     xaxt = "n", las = 1)
axis(1, at = -3:-1)
grid(col = "gray85")
for (N in 1:6) {
  y0 <- log10(sapply(k_fig2, function(k) prob_gamma_interval(N, 10^(k - 1))))
  y5 <- log10(sapply(k_fig2, function(k) prob_ph_extinction(N, 10^(k - 1), mu = 5)))
  lines(k_fig2, y0, type = "b", col = cols[N], pch = pchs[N], lwd = 1.6, lty = 1)
  lines(k_fig2, y5, type = "b", col = cols[N], pch = pchs[N], lwd = 1.6, lty = 2)
}
legend("bottomright",
       legend = c(paste0("N = ", 1:6), expression(mu == 0), expression(mu == 5)),
       col = c(cols, "black", "black"), pch = c(pchs, NA, NA),
       lty = c(rep(1, 6), 1, 2), lwd = 1.6, ncol = 2, bg = "white", cex = 0.8)
dev.off()

cat("\nDone. Saved Figure1.pdf and Figure2.pdf.\n")
