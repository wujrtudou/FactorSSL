# Shared-loading Gaussian factor mixture. The statistical model is unchanged.
# Labeled FA -> short semi-supervised EM -> exact IG likelihood -> bounded
# entropy-logistic initialization -> exact Full likelihood (analytic gradient).

factor_loglik <- function(Y, z, m, state, g, k, psi_min, full = FALSE) {
  loglik_from_cache(build_cache(Y, state$mu, state$Lambda,
                                psi_from_eta(state$eta, psi_min)),
                    state$global, z, m, ncol(Y), g, k, full)
}

# Start from labeled class means and pooled within-class residuals. Reserve
# loading directions for class contrasts, since class means must be mu+Lambda*a.
labeled_factor_start <- function(Y, z, m, g, k, psi_min) {
  obs <- which(m == 0L)
  X <- Y[obs, , drop = FALSE]; zz <- z[obs]
  counts <- tabulate(zz, nbins = g)
  if (any(counts == 0L)) stop('Each class needs at least one observed training label.')
  if (nrow(X) <= k) stop('Too few labeled observations for the requested factor rank.')
  pi <- counts / sum(counts)
  means <- do.call(rbind, lapply(seq_len(g), function(j) colMeans(X[zz == j, , drop = FALSE])))
  mu <- as.vector(crossprod(pi, means))
  contrasts <- sweep(means, 2L, mu, '-')
  R <- X - means[zz, , drop = FALSE]
  d <- svd(contrasts, nu = 0L, nv = min(k, g, ncol(Y)))
  r <- min(k, sum(d$d > max(d$d, 1) * 1e-10))
  B <- d$v[, seq_len(r), drop = FALSE]
  if (r < k) {
    Rperp <- if (r) R - (R %*% B) %*% t(B) else R
    V <- svd(Rperp, nu = 0L, nv = k - r)$v
    B <- qr.Q(qr(cbind(B, V)))[, seq_len(k), drop = FALSE]
  }
  vy <- colMeans(R^2)
  scale <- max(median(vy), 100 * psi_min)
  ev <- colMeans((R %*% B)^2)
  Lambda <- sweep(B, 2L, sqrt(pmax(ev - 0.5 * scale, 0.05 * scale)), '*')
  psi <- pmax(vy - rowSums(Lambda^2), 0.05 * scale, 100 * psi_min)
  WL <- sweep(Lambda, 1L, psi, '/')
  A <- t(solve(crossprod(Lambda, WL) + diag(1e-8, k), crossprod(WL, t(contrasts))))
  A <- sweep(A, 2L, as.vector(crossprod(pi, A)), '-')
  list(mu = mu, Lambda = Lambda, eta = eta_from_psi(psi, psi_min),
       global = make_global(log(pi[seq_len(g-1L)] / pi[g]), b_from_A(A)))
}

# E-step under the unchanged common-loading mixture: U|Y,Z=j is Gaussian
# with covariance C^-1 and mean S+C^-1*a_j. Observed memberships are fixed.
factor_moments <- function(Y, z, m, state, g, k, psi_min) {
  psi <- psi_from_eta(state$eta, psi_min)
  cache <- build_cache(Y, state$mu, state$Lambda, psi)
  det <- loglik_from_cache(cache, state$global, z, m, ncol(Y), g, k,
                           FALSE, TRUE)
  if (!is.finite(det$loglik)) stop('Nonfinite factor likelihood.')
  W <- det$tau
  obs <- which(m == 0L)
  W[obs, ] <- 0
  W[cbind(obs, z[obs])] <- 1
  H <- lapply(seq_len(g), function(j) sweep(det$S, 2L, as.vector(det$Cinv %*% det$A[j, ]), '+'))
  list(psi = psi, det = det, W = W, H = H, Cinv = det$Cinv)
}

factor_em_step <- function(Y, z, m, state, g, k, psi_min) {
  e <- factor_moments(Y, z, m, state, g, k, psi_min)
  n <- nrow(Y); p <- ncol(Y); counts <- colSums(e$W)
  U <- matrix(0, n, k); UU <- n * e$Cinv; A <- matrix(0, g, k)
  for (j in seq_len(g)) {
    WH <- e$H[[j]] * e$W[, j]
    U <- U + WH
    UU <- UU + crossprod(e$H[[j]], WH)
    A[j, ] <- colSums(WH) / counts[j]
  }
  # Joint regression of Y on (1,U), using expected sufficient statistics.
  T <- rbind(c(n, colSums(U)), cbind(colSums(U), UU))
  V <- rbind(colSums(Y), crossprod(U, Y))
  coef <- chol_solve(chol(T), V)
  mu <- as.vector(coef[1L, ]); Lambda <- t(coef[-1L, , drop = FALSE])
  psi <- pmax((colSums(Y^2) - 2 * colSums(coef * V) +
                  colSums(coef * (T %*% coef))) / n, psi_min + 1e-10)
  pi <- counts / n
  # Center latent means without changing the marginal mixture distribution.
  abar <- as.vector(crossprod(pi, A))
  mu <- mu + as.vector(Lambda %*% abar)
  A <- sweep(A, 2L, abar, '-')
  list(mu = mu, Lambda = Lambda, eta = eta_from_psi(psi, psi_min),
       global = make_global(log(pi[seq_len(g-1L)] / pi[g]), b_from_A(A)))
}

run_factor_em <- function(Y, z, m, state, g, k, psi_min, cycles) {
  ll <- factor_loglik(Y, z, m, state, g, k, psi_min)
  history <- ll
  for (i in seq_len(cycles)) {
    candidate <- factor_em_step(Y, z, m, state, g, k, psi_min)
    next_ll <- factor_loglik(Y, z, m, candidate, g, k, psi_min)
    if (!is.finite(next_ll) || next_ll < ll - 1e-7 * max(1, abs(ll)))
      stop('EM update decreased the observed likelihood.')
    state <- candidate; ll <- next_ll; history <- c(history, ll)
  }
  list(state = state, history = history)
}

initial_factor_state <- function(Y, z, m, g, k, psi_min = 1e-6,
                                 labeled_cycles = 5L) {
  obs <- which(m == 0L)
  st <- labeled_factor_start(Y, z, m, g, k, psi_min)
  st <- run_factor_em(Y[obs, , drop = FALSE], z[obs], integer(length(obs)),
                      st, g, k, psi_min, labeled_cycles)$state
  st
}

# Same log(normalized entropy) link and bounds as the original model.
init_missing_link <- function(Y, z, m, state, g, k, psi_min, xi_bounds) {
  e <- factor_moments(Y, z, m, state, g, k, psi_min)
  x <- log_normalized_entropy_from_logtau(e$det$logtau)
  lo <- xi_bounds[c(1, 3)]; hi <- xi_bounds[c(2, 4)]
  start <- pmin(hi, pmax(lo, c(qlogis(pmin(1-1e-6, pmax(1e-6, mean(m)))), 0)))
  obj <- function(b) { h <- b[1] + b[2]*x; -sum(m*log_sigmoid(h)+(1-m)*log1m_sigmoid(h)) }
  grad <- function(b) { r <- plogis(b[1]+b[2]*x)-m; c(sum(r), sum(r*x)) }
  fit <- nlminb(start, obj, gradient = grad, lower = lo, upper = hi,
                control = list(iter.max = 200L, eval.max = 500L, rel.tol = 1e-10))
  if (!all(is.finite(fit$par)) || !is.finite(fit$objective)) stop('Nonfinite missingness initialization.')
  list(xi = fit$par, code = fit$convergence, loglik = -fit$objective)
}

pack_state <- function(state, full) {
  c(pack_global(state$global, full), state$mu, as.vector(state$Lambda), state$eta)
}
unpack_state <- function(x, p, g, k, full) {
  ng <- (g-1L)*(k+1L) + 2L*as.integer(full)
  list(global = unpack_global(x[seq_len(ng)], g, k, full),
       mu = x[ng + seq_len(p)],
       Lambda = matrix(x[ng+p+seq_len(p*k)], p, k),
       eta = x[ng+p+p*k+seq_len(p)])
}

# Exact observed likelihood score via Fisher's identity. For Full, the extra
# entropy score changes the class weights by (m-q)*xi1*d(log H)/d D_j.
# All matrix products are n*p or k-dimensional, never p*p.
factor_value_gradient <- function(Y, z, m, state, g, k, psi_min, full) {
  e <- factor_moments(Y, z, m, state, g, k, psi_min)
  d <- e$det; W <- e$W; ll <- d$loglik; gx <- numeric(0)
  if (full) {
    le <- log_normalized_entropy_from_logtau(d$logtau)
    h <- state$global$xi[1] + state$global$xi[2]*le
    r <- m-plogis(h)
    ll <- ll + sum(m*log_sigmoid(h)+(1-m)*log1m_sigmoid(h))
    gx <- c(sum(r), sum(r*le))
    # entropy term fractions tau_j*(-log tau_j)/H, computed in log space
    lh <- le + log(log(g))
    term <- matrix(0, nrow(Y), g)
    ok <- is.finite(d$logtau) & d$logtau < 0
    lhmat <- matrix(lh, nrow(Y), g)
    term[ok] <- exp(d$logtau[ok]+log(-d$logtau[ok])-lhmat[ok])
    W <- W + (term-d$tau) * (r*state$global$xi[2])
  }
  L <- state$Lambda; psi <- e$psi; p <- ncol(Y)
  LC <- L %*% e$Cinv; v <- rowSums(LC*L)
  R <- sweep(Y, 2L, state$mu, '-')
  gm <- numeric(p); gL <- matrix(0, p, k); gp <- numeric(p)
  ga <- matrix(0, g, k); totals <- colSums(W)
  for (j in seq_len(g)) {
    H <- e$H[[j]]; w <- W[, j]
    E <- R-H %*% t(L); WE <- E*w
    gm <- gm + colSums(WE)
    gL <- gL + crossprod(WE, H) - totals[j]*LC
    gp <- gp + colSums(E*WE) + totals[j]*(v-psi)
    ga[j, ] <- colSums(sweep(H, 2L, d$A[j, ], '-')*w)
  }
  sumga <- colSums(ga); free <- seq_len(g-1L)
  galpha <- totals-d$pi*sum(totals)-d$pi*as.vector(d$A %*% sumga)
  gb <- ga - outer(d$pi, sumga)
  gr <- c(galpha[free], as.vector(t(gb[free, , drop = FALSE])), gx,
          gm/psi, as.vector(sweep(gL, 1L, psi, '/')),
          gp/(2*psi^2)*plogis(state$eta))
  list(value = -ll, gradient = -gr)
}

# Adaptive real-data solver. Parameter scaling is a change of numerical
# coordinates only: the exact likelihood, psi floor and xi bounds are unchanged.
# Convergence requires an explicit projected score check in scaled coordinates
# for the negative log likelihood per training observation, not just factr.
factor_optimizer_scale <- function(Y, z, m, state, g, k, psi_min, full) {
  psi <- psi_from_eta(state$eta, psi_min)
  # Diagonal approximate Fisher scales, capped to avoid pathological steps.
  sd <- pmin(10, pmax(0.01, sqrt(psi)))
  eta_scale <- pmin(20, pmax(0.1, sqrt(2)*psi/pmax(plogis(state$eta), 1e-12)))
  global_scale <- rep(1, (g-1L)*(k+1L))
  if (full) {
    e <- factor_moments(Y,z,m,state,g,k,psi_min)
    le <- log_normalized_entropy_from_logtau(e$det$logtau)
    global_scale <- c(global_scale, 1, 1/max(1,sqrt(mean(le^2))))
  }
  c(global_scale, sd, rep(sd,k), eta_scale)
}

factor_projected_score <- function(x, gradient, lo, hi, scale, n) {
  # Unit-step projected gradient mapping in the scaled coordinates x/scale.
  grad <- gradient*scale/n
  max(abs(pmin((x-lo)/scale,pmax((x-hi)/scale,grad))))
}

optimize_factor_adaptive <- function(Y,z,m,state,g,k,psi_min,full,
                                     maxit,rel_tol,xi_bounds,trace=FALSE,
                                     batch_maxit=500L,gradient_tol=1e-4,
                                     parameter_scale=NULL) {
  p <- ncol(Y); n <- nrow(Y); x <- pack_state(state,full)
  lo <- rep(-Inf,length(x)); hi <- rep(Inf,length(x))
  if (full) {
    ix <- (g-1L)*(k+1L)+1:2
    lo[ix] <- xi_bounds[c(1,3)]; hi[ix] <- xi_bounds[c(2,4)]
  }
  scale <- if (is.null(parameter_scale)) factor_optimizer_scale(Y,z,m,state,g,k,psi_min,full) else parameter_scale
  stopifnot(length(scale)==length(x), all(is.finite(scale)&scale>0),
            all(x>=lo & x<=hi), batch_maxit>=1, gradient_tol>0)
  exact <- function(a) {
    v <- tryCatch(factor_value_gradient(Y,z,m,unpack_state(a,p,g,k,full),g,k,psi_min,full),
                  error=function(e) NULL)
    if (is.null(v) || !is.finite(v$value) || any(!is.finite(v$gradient))) return(NULL)
    v
  }
  val <- exact(x)
  if (is.null(val)) stop('Nonfinite initial likelihood/score.')
  initial <- val$value; rejected <- 0L; evaluations <- 0L
  history <- list(); attempts <- list(); used <- 0L; attempt <- 0L
  code <- NA_integer_; message <- 'Initial point satisfies projected-score tolerance'
  score <- function(a,v) factor_projected_score(a,v$gradient,lo,hi,scale,n)
  # R optim does not expose accepted iteration counts. Allocate a finite sum
  # of per-call maxit caps; count actual likelihood evaluations separately.
  while (score(x,val)>gradient_tol && used<maxit) {
    attempt <- attempt+1L; budget <- min(batch_maxit,maxit-used); used <- used+budget
    start <- x; start_val <- val; last <- NULL; cached <- NULL; hist <- numeric(0)
    invalid_before <- rejected
    ev <- function(a) {
      if (!identical(a,last)) {
        v <- exact(a)
        if (is.null(v)) {
          rejected <<- rejected+1L
          # Reject invalid trial points, never certify convergence there.
          v <- list(value=1e100,gradient=sign(a-start)/scale)
          hist <<- c(hist,NA_real_)
        } else hist <<- c(hist,-v$value)
        last <<- a; cached <<- v
      }
      cached
    }
    # L-BFGS-B uses parscale for coordinates and fnscale for objective/score.
    # A tighter factr prevents a large absolute likelihood from stopping early.
    fit <- tryCatch(optim(start,function(a) ev(a)$value,function(a) ev(a)$gradient,
                          method='L-BFGS-B',lower=lo,upper=hi,
                          control=list(maxit=budget,lmm=20L,parscale=scale,fnscale=n,
                                       factr=rel_tol/.Machine$double.eps,pgtol=gradient_tol/2,
                                       trace=if(trace) 1L else 0L)),error=function(e) e)
    if (inherits(fit,'error')) {
      code <- 99L; message <- conditionMessage(fit); candidate <- NULL
    } else {
      code <- fit$convergence; message <- if(is.null(fit$message)) '' else fit$message
      # Undo only possible floating-point roundoff from rescaling bounds.
      feasible <- all(is.finite(fit$par)) && all(fit$par>=lo-1e-10 & fit$par<=hi+1e-10)
      if (feasible) fit$par <- pmin(hi,pmax(lo,fit$par))
      candidate <- if (feasible) exact(fit$par) else NULL
    }
    accepted <- !is.null(candidate) && candidate$value<=start_val$value
    if (accepted) { x <- fit$par; val <- candidate }
    # A line search may terminate with a nonzero code. Only an independently
    # recomputed finite projected score at a non-inferior point can certify it.
    evaluations <- evaluations+length(hist)
    history[[attempt]] <- data.frame(attempt=rep(attempt,length(hist)),
                                     evaluation=seq_along(hist),loglik=hist)
    attempts[[attempt]] <- data.frame(attempt=attempt,iteration_cap=budget,
      evaluations=length(hist),invalid_evaluations=rejected-invalid_before,
      optimizer_code=code,optimizer_message=message,accepted=accepted,moved=!identical(x,start),
      loglik=-val$value,scaled_projected_gradient=score(x,val))
    cat(sprintf('  %s attempt %d: loglik %.8f, scaled projected score %.3g, code %s\n',
                if(full) 'Full' else 'IG/CC',attempt,-val$value,score(x,val),code)); flush.console()
    # Retrying with no progress at all can loop on an identical line search.
    # Stop honestly after two consecutive no-movement attempts.
    if (attempt>=2L && identical(x,start) &&
        !attempts[[attempt-1L]]$moved) break
  }
  grad <- val$gradient
  grad[(x<=lo & grad>0) | (x>=hi & grad<0)] <- 0
  scaled <- score(x,val)
  empty_trace <- data.frame(attempt=integer(),evaluation=integer(),loglik=numeric())
  empty_attempts <- data.frame(attempt=integer(),iteration_cap=integer(),evaluations=integer(),
    invalid_evaluations=integer(),optimizer_code=integer(),optimizer_message=character(),
    accepted=logical(),moved=logical(),loglik=numeric(),scaled_projected_gradient=numeric())
  list(state=unpack_state(x,p,g,k,full),loglik=-val$value,
       converged=is.finite(scaled)&&scaled<=gradient_tol,optimizer_code=code,message=message,
       invalid_evaluations=rejected,evaluations=evaluations,projected_gradient=max(abs(grad)),
       scaled_projected_gradient=scaled,gradient_tolerance=gradient_tol,
       parameter_scale=scale,initial_loglik=-initial,iteration_cap_used=used,
       trace=if(length(history)) do.call(rbind,history) else empty_trace,
       optimizer_attempts=if(length(attempts)) do.call(rbind,attempts) else empty_attempts)
}

# CC / IG share the fast fitting path; Full receives the actual IG state.
# One deterministic start; no random restarts are hidden.
fit_factor_ssl <- function(Y, z, m, g=2L, k=3L, include_missing=FALSE,
                           psi_min=1e-6, labeled_cycles=5L, mfa_cycles=5L,
                           maxit=4000L, rel_tol=1e-13,
                           xi_bounds=c(-30,30,0,30), ig_state=NULL, trace=FALSE,
                           batch_maxit=500L, gradient_tol=1e-4,
                           resume_fit=NULL) {
  Y <- as.matrix(Y); storage.mode(Y) <- 'double'; z <- as.integer(z); m <- as.integer(m)
  n <- nrow(Y); p <- ncol(Y)
  stopifnot(length(z)==n, length(m)==n, all(is.finite(Y)), all(m %in% 0:1),
            all(z[m==0L] %in% seq_len(g)), g>=2L, k>=1L, k<min(n,p),
            psi_min>0, labeled_cycles>=0, mfa_cycles>=0, maxit>=1, rel_tol>0)
  t0 <- proc.time()[3L]; stages <- list(); xi_init <- c(NA_real_,NA_real_); xi_code <- NA_integer_
  if (!is.null(resume_fit)) {
    if (include_missing && is.null(ig_state)) stop('Resuming Full requires its IG warm start.')
    stopifnot(identical(resume_fit$include_missing,include_missing),
              resume_fit$n==n,resume_fit$p==p,resume_fit$g==g,resume_fit$k==k,
              resume_fit$psi_min==psi_min,!isTRUE(resume_fit$converged))
    st <- resume_fit$state; stages <- resume_fit$stages
    xi_init <- resume_fit$xi_init; xi_code <- resume_fit$xi_init_code
  } else if (include_missing) {
    if (is.null(ig_state)) stop('Full requires the IG fit from the same training data.')
    st <- ig_state; st$global$xi <- numeric(0)
    t <- proc.time()[3L]
    xi <- init_missing_link(Y,z,m,st,g,k,psi_min,xi_bounds)
    xi_init <- xi$xi; xi_code <- xi$code; st$global$xi <- xi_init
    stages$xi <- as.numeric(proc.time()[3L]-t)
  } else {
    if (!is.null(ig_state)) stop('IG/CC should not receive an IG warm start.')
    t <- proc.time()[3L]
    st <- initial_factor_state(Y,z,m,g,k,psi_min,labeled_cycles=labeled_cycles)
    stages$labeled <- as.numeric(proc.time()[3L]-t)
    t <- proc.time()[3L]
    # For CC all labels are already used in labeled FA: do not repeat that EM stage.
    pre <- run_factor_em(Y,z,m,st,g,k,psi_min,if (any(m==1L)) mfa_cycles else 0L)
    st <- pre$state; stages$mfa <- as.numeric(proc.time()[3L]-t)
    stages$mfa_loglik <- pre$history
  }
  t <- proc.time()[3L]
  fit <- optimize_factor_adaptive(Y,z,m,st,g,k,psi_min,include_missing,
    maxit,rel_tol,xi_bounds,trace,batch_maxit,gradient_tol,
    if(is.null(resume_fit)) NULL else resume_fit$parameter_scale)
  stages$optimization <- as.numeric(proc.time()[3L]-t)
  fit$elapsed <- as.numeric(proc.time()[3L]-t0)
  if (!is.null(resume_fit)) {
    offset <- nrow(resume_fit$optimizer_attempts)
    fit$trace$attempt <- fit$trace$attempt+offset
    fit$optimizer_attempts$attempt <- fit$optimizer_attempts$attempt+offset
    fit$trace <- rbind(resume_fit$trace,fit$trace)
    fit$optimizer_attempts <- rbind(resume_fit$optimizer_attempts,fit$optimizer_attempts)
    fit$initial_loglik <- resume_fit$initial_loglik
    fit$evaluations <- fit$evaluations+resume_fit$evaluations
    fit$invalid_evaluations <- fit$invalid_evaluations+resume_fit$invalid_evaluations
    fit$iteration_cap_used <- fit$iteration_cap_used+resume_fit$iteration_cap_used
    stages$optimization <- stages$optimization+resume_fit$stages$optimization
    fit$elapsed <- fit$elapsed+resume_fit$elapsed
  }
  fit$stages <- stages
  fit$xi_init <- xi_init; fit$xi_init_code <- xi_code
  fit$g <- g; fit$k <- k; fit$p <- p; fit$n <- n; fit$psi_min <- psi_min
  fit$include_missing <- include_missing
  fit$bic <- -2*fit$loglik+factor_parameter_count(p,k,g,include_missing)*log(n)
  class(fit) <- 'factor_ssl_fit'; fit
}

predict.factor_ssl_fit <- function(object, newdata, ...) {
  # Class prediction uses p(Z|Y), not held-out missing indicators or labels.
  predict_from_state(object$state, as.matrix(newdata), object$g, object$k,
                     object$psi_min, include_missing=FALSE)
}
