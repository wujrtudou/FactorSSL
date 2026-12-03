# Core low-rank likelihood utilities for
# High-Dimensional Semi-Supervised Classification under Informative Label Missingness
#
# Model:
#   U | Z=i ~ N_k(a_i, I_k)
#   Y = mu + Lambda U + eps, eps ~ N_p(0, Psi), Psi diagonal
#   logit P(M=1 | Y) = xi0 + xi1 * log(normalized posterior entropy)
#
# The observed-data likelihood is evaluated exactly after marginalizing U and missing Z.
# No p x p covariance matrix is formed or inverted.

softplus <- function(x) {
  # Stable log(1 + exp(x))
  ifelse(x > 30, x, log1p(exp(-abs(x))) + pmax(x, 0))
}

inv_softplus <- function(y) {
  # Inverse of softplus for y > 0
  y <- pmax(y, 1e-12)
  ifelse(y > 30, y, log(expm1(y)))
}

log_sigmoid <- function(x) {
  -softplus(-x)
}

log1m_sigmoid <- function(x) {
  -softplus(x)
}

softmax_from_scores <- function(D) {
  # Shift before normalizing; log1p keeps small non-dominant posterior mass.
  im <- max.col(D, ties.method = 'first')
  ij <- cbind(seq_len(nrow(D)), im)
  mx <- D[ij]
  centered <- D - mx
  w <- exp(centered); w[ij] <- 0
  normalizer <- log1p(rowSums(w))
  logtau <- centered - normalizer
  list(logtau = logtau, tau = exp(logtau), lse = mx + normalizer)
}

log_normalized_entropy_from_logtau <- function(logtau) {
  # Stable log entropy, including highly confident classifications.
  n <- nrow(logtau); g <- ncol(logtau)
  terms <- matrix(-Inf, n, g)
  ok <- is.finite(logtau) & logtau < 0
  terms[ok] <- logtau[ok] + log(-logtau[ok])
  mx <- apply(terms, 1L, max)
  out <- rep(log(.Machine$double.xmin) - log(log(g)), n)
  good <- is.finite(mx)
  if (any(good)) {
    t <- terms[good, , drop = FALSE]
    out[good] <- mx[good] + log(rowSums(exp(t - mx[good]))) - log(log(g))
  }
  out
}

pi_from_alpha <- function(alpha, g) {
  # alpha has length g-1; reference logit alpha_g = 0
  eta <- c(alpha, 0)
  eta <- eta - max(eta)
  w <- exp(eta)
  w / sum(w)
}

A_from_b <- function(bvec, pi, g, k) {
  # b_g = 0; a_i = b_i - sum_h pi_h b_h
  B <- matrix(0, nrow = g, ncol = k)
  if (g > 1L) {
    B[seq_len(g - 1L), ] <- matrix(bvec, nrow = g - 1L, ncol = k, byrow = TRUE)
  }
  bbar <- colSums(B * pi)
  sweep(B, 2L, bbar, FUN = "-")
}

b_from_A <- function(A) {
  g <- nrow(A)
  if (g <= 1L) return(numeric(0))
  Bfree <- sweep(A[seq_len(g - 1L), , drop = FALSE], 2L, A[g, ], FUN = "-")
  as.vector(t(Bfree))
}

psi_from_eta <- function(eta, psi_min) {
  psi_min + softplus(eta)
}

eta_from_psi <- function(psi, psi_min) {
  inv_softplus(pmax(psi - psi_min, 1e-10))
}

chol_solve <- function(ch, B) {
  # Solve (t(ch) %*% ch) X = B for X.
  # ch is upper-triangular output of chol(C).
  y <- forwardsolve(t(ch), B)
  backsolve(ch, y)
}

build_cache <- function(Y, mu, Lambda, psi) {
  R <- sweep(Y, 2L, mu, '-')
  WR <- sweep(R, 2L, psi, '/')
  Lscaled <- sweep(Lambda, 1L, sqrt(psi), '/')
  list(logdetPsi = sum(log(psi)),
       C = diag(ncol(Lambda)) + crossprod(Lscaled),
       tmat = WR %*% Lambda,
       d = rowSums(R * WR))
}

lowrank_terms_from_cache <- function(cache) {
  C <- cache$C
  ch <- tryCatch(chol(C), error = function(e) NULL)
  if (is.null(ch)) return(NULL)

  # s_j = C^{-1} t_j
  S <- t(chol_solve(ch, t(cache$tmat)))
  Cinv <- chol2inv(ch)
  K <- diag(nrow(C)) - Cinv

  quad_reduction <- rowSums(cache$tmat * S)
  quad <- cache$d - quad_reduction
  # Tiny negative values can occur from roundoff only.
  quad[quad < 0 & quad > -1e-8] <- 0

  list(
    cholC = ch,
    S = S,
    Cinv = Cinv,
    K = K,
    logdetC = 2 * sum(log(diag(ch))),
    quad = quad
  )
}

loglik_from_cache <- function(cache, global, z, m, p, g, k,
                              include_missing = TRUE,
                              return_details = FALSE) {
  # global: list(alpha, b, xi)
  lr <- lowrank_terms_from_cache(cache)
  if (is.null(lr) || any(!is.finite(lr$quad))) {
    return(if (return_details) list(loglik = -Inf) else -Inf)
  }

  pivec <- pi_from_alpha(global$alpha, g)
  A <- A_from_b(global$b, pivec, g, k)
  S <- lr$S
  K <- lr$K

  logpi <- log(pivec)
  D <- matrix(0, nrow = nrow(S), ncol = g)
  for (i in seq_len(g)) {
    ai <- A[i, ]
    D[, i] <- logpi[i] + as.vector(S %*% ai) - 0.5 * drop(crossprod(ai, K %*% ai))
  }

  sm <- softmax_from_scores(D)
  logtau <- sm$logtau

  logphi <- -0.5 * (
    p * log(2 * base::pi) + cache$logdetPsi + lr$logdetC + lr$quad
  )
  logfy <- logphi + sm$lse

  obs <- which(m == 0L)
  label_term <- 0
  if (length(obs) > 0L) {
    if (anyNA(z[obs])) stop("Observed labels contain NA values.")
    label_term <- sum(logtau[cbind(obs, z[obs])])
  }

  missing_term <- 0
  log_en <- NULL
  q <- NULL
  if (include_missing) {
    if (length(global$xi) != 2L) stop("global$xi must have length 2 for full likelihood.")
    log_en <- log_normalized_entropy_from_logtau(logtau)
    eta_m <- global$xi[1L] + global$xi[2L] * log_en
    missing_term <- sum(m * log_sigmoid(eta_m) + (1L - m) * log1m_sigmoid(eta_m))
    q <- plogis(eta_m)
  }

  ll <- sum(logfy) + label_term + missing_term
  if (!is.finite(ll)) ll <- -Inf

  if (!return_details) return(ll)
  list(
    loglik = ll,
    logfy = logfy,
    logtau = logtau,
    tau = sm$tau,
    pi = pivec,
    A = A,
    S = S,
    Cinv = lr$Cinv,
    K = K,
    log_entropy = log_en,
    q = q,
    quad = lr$quad
  )
}

make_global <- function(alpha, b, xi = numeric(0)) {
  list(alpha = alpha, b = b, xi = xi)
}

pack_global <- function(global, include_missing = TRUE) {
  if (include_missing) c(global$alpha, global$b, global$xi)
  else c(global$alpha, global$b)
}

unpack_global <- function(par, g, k, include_missing = TRUE) {
  na <- g - 1L
  nb <- (g - 1L) * k
  alpha <- if (na > 0L) par[seq_len(na)] else numeric(0)
  b_start <- na + 1L
  b_end <- na + nb
  b <- if (nb > 0L) par[b_start:b_end] else numeric(0)
  if (include_missing) {
    xi <- par[(b_end + 1L):(b_end + 2L)]
  } else {
    xi <- numeric(0)
  }
  make_global(alpha, b, xi)
}

predict_from_state <- function(state, Y, g, k, psi_min = 1e-6,
                               include_missing = TRUE) {
  psi <- psi_from_eta(state$eta, psi_min)
  cache <- build_cache(Y, state$mu, state$Lambda, psi)
  m0 <- integer(nrow(Y))
  z0 <- rep(1L, nrow(Y))
  det <- loglik_from_cache(
    cache, state$global, z0, m0,
    p = ncol(Y), g = g, k = k,
    include_missing = include_missing,
    return_details = TRUE
  )
  det$class <- max.col(det$tau, ties.method = "first")
  det
}

factor_parameter_count <- function(p, k, g, include_missing = TRUE) {
  # Nominal generic interior dimension used in the manuscript.
  d <- 2 * p + p * k + (g - 1L) * k + (g - 1L) - k * (k - 1L) / 2
  if (include_missing) d <- d + 2
  d
}
