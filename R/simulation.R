# Simulation infrastructure only; estimator files are copied verbatim.
sim_entropy <- function(d) {
  log_normalized_entropy_from_logtau(softmax_from_scores(cbind(d, 0))$logtau)
}

# Equal priors: true log posterior odds D|Z=1 ~ N(delta^2/2,delta^2).
# Entropy is even in D, so integrate over class 1 only. Calibrate at population,
# not empirical sample, level; xi0 of the DGP need not obey fitting bounds.
sim_calibrate <- function(delta, gamma, xi1) {
  if (xi1 == 0) return(qlogis(gamma))
  f <- function(a) integrate(function(t) dnorm(t)*plogis(a + xi1*sim_entropy(delta^2/2+delta*t)),
                              -10, 10, rel.tol=1e-9, abs.tol=1e-10)$value-gamma
  lo <- -40; hi <- 40
  while (f(lo)>0) lo <- 2*lo
  while (f(hi)<0) hi <- 2*hi
  uniroot(f,c(lo,hi),tol=1e-10)$root
}

# Stable ID seed, independent of order, worker count and selected scenario subset.
sim_seed <- function(id, rep, base_seed) {
  code <- match(substr(id,1,1),LETTERS)*1000 + as.integer(substr(id,2,nchar(id)))
  as.integer((as.double(base_seed)+100003*code+rep) %% 2147483646 + 1)
}

sim_generate <- function(s, rep, base_seed) {
  RNGkind('Mersenne-Twister','Inversion','Rejection')
  seed <- sim_seed(s$id, rep, base_seed); set.seed(seed)
  n <- s$n; p <- s$p; k <- s$k_true
  # Random orthonormal loading basis; singular values exactly as in Section 5.1.
  L <- sweep(qr.Q(qr(matrix(rnorm(p*k),p,k))),2,2.5*0.8^(seq_len(k)-1),'*')
  psi <- sample(seq(.5,1.5,length.out=5000L),p,replace=FALSE)
  WL <- sweep(L,1,psi,'/'); C <- diag(k)+crossprod(L,WL)
  K <- diag(k)-chol2inv(chol(C))
  direction <- rnorm(k); direction <- direction/sqrt(sum(direction^2))
  delta <- direction*s$delta/sqrt(drop(crossprod(direction,K%*%direction)))
  A <- rbind(delta/2,-delta/2)
  z <- sample.int(2L,n,replace=TRUE)
  U <- matrix(rnorm(n*k),n,k)+A[z,,drop=FALSE]
  Y <- U%*%t(L)+sweep(matrix(rnorm(n*p),n,p),2,sqrt(psi),'*')
  st <- list(mu=rep(0,p),Lambda=L,eta=eta_from_psi(psi,1e-6),global=make_global(0,b_from_A(A),c(s$xi0,s$xi1)))
  truth <- predict_from_state(st,Y,2L,k,1e-6,TRUE)
  m <- rbinom(n,1L,truth$q); zo <- z; zo[m==1L] <- NA_integer_
  sd <- apply(Y,2,stats::sd); keep <- which(is.finite(sd)&sd>0)
  center <- colMeans(Y)[keep]; sd <- sd[keep]
  X <- sweep(sweep(Y[,keep,drop=FALSE],2,center,'-'),2,sd,'/')
  list(X=X,z=z,zo=zo,m=m,seed=seed,keep=keep,center=center,sd=sd,
       L=L,psi=psi,A=A,delta_actual=sqrt(drop(crossprod(delta,K%*%delta))),
       qmean=mean(truth$q),bayes=pnorm(-s$delta/2))
}

# Linear discriminant for class 1 vs 2, expressed in original feature coordinates.
# No p*p covariance, and exact conditional test risk under the generating model.
sim_discriminant <- function(fit,d) {
  st <- fit$state; L <- st$Lambda; psi <- psi_from_eta(st$eta,fit$psi_min)
  pi <- pi_from_alpha(st$global$alpha,2L); A <- A_from_b(st$global$b,pi,2L,fit$k)
  WL <- sweep(L,1,psi,'/'); C <- diag(fit$k)+crossprod(L,WL)
  K <- diag(fit$k)-chol2inv(chol(C))
  wstd <- drop(WL%*%chol_solve(chol(C),A[1,]-A[2,]))
  cstd <- log(pi[1])-log(pi[2])-.5*(drop(crossprod(A[1,],K%*%A[1,]))-drop(crossprod(A[2,],K%*%A[2,])))-sum(wstd*st$mu)
  w <- numeric(nrow(d$L)); w[d$keep] <- wstd/d$sd
  list(w=w,c=cstd-sum(w[d$keep]*d$center))
}
sim_risk <- function(fit,d) {
  rule <- sim_discriminant(fit,d); w <- rule$w
  if (!all(is.finite(c(w,rule$c)))) stop('Nonfinite discriminant')
  if (all(w==0)) return(.5)
  # rescale the decision rule to avoid under/overflow without changing decisions
  scale <- max(abs(w)); w <- w/scale; intercept <- rule$c/scale
  lw <- drop(crossprod(d$L,w)); v <- sum(lw^2)+sum(d$psi*w^2)
  u <- intercept+drop(d$A%*%lw)
  r <- .5*(pnorm(-u[1]/sqrt(v))+pnorm(u[2]/sqrt(v)))
  if (!is.finite(r)||r<d$bayes-1e-8||r>1) stop('Invalid analytic risk')
  r
}

sim_diag <- function(method,ctrl) {
  data.frame(method=method,status='not_run',risk=NA_real_,candidate_risk=NA_real_,
    elapsed_s=NA_real_,fit_s=NA_real_,labeled_s=NA_real_,mfa_s=NA_real_,xi_init_s=NA_real_,optimization_s=NA_real_,
    loglik=NA_real_,initial_loglik=NA_real_,gradient=NA_real_,gradient_tol=ctrl$gradient_tol,
    optimizer_code=NA_integer_,evaluations=NA_integer_,invalid_evaluations=NA_integer_,iteration_cap=NA_integer_,
    xi0_init=NA_real_,xi1_init=NA_real_,xi0=NA_real_,xi1=NA_real_,message='',warnings='',stringsAsFactors=FALSE)
}

sim_fit_one <- function(method,d,s,ctrl,ig_state=NULL) {
  out <- sim_diag(method,ctrl); full <- method=='Full'; cc <- method=='CC'
  if(full && is.null(ig_state)) {out$status <- 'blocked_by_IG'; return(list(diag=out,state=NULL))}
  t <- proc.time()[3]; warns <- character()
  f <- tryCatch(withCallingHandlers(do.call(fit_factor_ssl,c(list(Y=d$X,z=if(cc) d$z else d$zo,
      m=if(cc) integer(length(d$z)) else d$m,g=2L,k=s$k_fit,include_missing=full,
      ig_state=if(full) ig_state else NULL),ctrl)),warning=function(w) {
        warns <<- c(warns,conditionMessage(w)); invokeRestart('muffleWarning')
      }),error=function(e)e)
  out$elapsed_s <- unname(proc.time()[3]-t); out$warnings <- paste(unique(warns),collapse=' | ')
  if(inherits(f,'error')) {out$status <- 'fit_error';out$message <- conditionMessage(f);return(list(diag=out,state=NULL))}
  out$fit_s <- f$elapsed; out$loglik <- f$loglik; out$initial_loglik <- f$initial_loglik
  out$gradient <- f$scaled_projected_gradient; out$optimizer_code <- f$optimizer_code
  out$evaluations <- f$evaluations;out$invalid_evaluations <- f$invalid_evaluations;out$iteration_cap <- f$iteration_cap_used
  out$message <- f$message
  for (pair in list(c('labeled_s','labeled'),c('mfa_s','mfa'),c('xi_init_s','xi'),c('optimization_s','optimization'))) {
    if(!is.null(f$stages[[pair[2]]])) out[[pair[1]]] <- f$stages[[pair[2]]]
  }
  if(full) {out$xi0_init <- f$xi_init[1];out$xi1_init <- f$xi_init[2];out$xi0 <- f$state$global$xi[1];out$xi1 <- f$state$global$xi[2]}
  rr <- tryCatch(sim_risk(f,d),error=function(e)e)
  if(!inherits(rr,'error')) out$candidate_risk <- rr
  ok <- isTRUE(f$converged)&&is.finite(f$loglik)&&is.finite(out$gradient)&&out$gradient<=ctrl$gradient_tol
  out$status <- if(!ok) 'not_converged' else if(inherits(rr,'error')) 'risk_error' else 'converged'
  if(inherits(rr,'error')) out$message <- paste(out$message,conditionMessage(rr))
  if(out$status=='converged') out$risk <- rr
  list(diag=out,state=if(out$status=='converged') f$state else NULL,attempts=f$optimizer_attempts)
}

sim_replicate <- function(s,rep,base_seed,ctrl) {
  t0 <- proc.time()[3]; d <- NULL
  ans <- tryCatch({
    d <- sim_generate(s,rep,base_seed); gen_s <- unname(proc.time()[3]-t0)
    cc <- sim_fit_one('CC',d,s,ctrl); ig <- sim_fit_one('IG',d,s,ctrl)
    full <- sim_fit_one('Full',d,s,ctrl,ig$state)
    diag <- rbind(cc$diag,ig$diag,full$diag)
    list(diag=diag,attempts=list(CC=cc$attempts,IG=ig$attempts,Full=full$attempts),gen_s=gen_s,
         gamma_real=mean(d$m),qmean=d$qmean,delta_actual=d$delta_actual,
         n_label1=sum(d$zo==1,na.rm=TRUE),n_label2=sum(d$zo==2,na.rm=TRUE),p_used=ncol(d$X))
  },error=function(e) {
    diag <- do.call(rbind,lapply(c('CC','IG','Full'),sim_diag,ctrl=ctrl))
    diag$status <- 'replicate_error';diag$message <- conditionMessage(e)
    list(diag=diag,attempts=NULL,gen_s=NA_real_,gamma_real=NA_real_,qmean=NA_real_,delta_actual=NA_real_,
         n_label1=NA_integer_,n_label2=NA_integer_,p_used=NA_integer_)
  })
  ans$id <- s$id;ans$rep <- rep;ans$seed <- sim_seed(s$id,rep,base_seed);ans$maxit <- ctrl$maxit
  ans$wall_s <- unname(proc.time()[3]-t0);ans$complete <- all(ans$diag$status=='converged')
  ans
}
