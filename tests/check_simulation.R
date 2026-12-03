# Base R mathematical and interface tests. Run from root: Rscript tests/check_simulation.R
source('R/load_all.R');source('R/simulation.R');source('R/report.R')
s<-data.frame(id='T01',study='test',n=100,p=15,k_true=3,k_fit=3,delta=2.5,gamma=.5,xi1=3)
s$xi0<-sim_calibrate(s$delta,s$gamma,s$xi1)
stopifnot(abs(integrate(function(t)dnorm(t)*plogis(s$xi0+s$xi1*sim_entropy(s$delta^2/2+s$delta*t)),-10,10)$value-s$gamma)<1e-6)
stopifnot(abs(sim_calibrate(2.5,.3,0)-qlogis(.3))<1e-12)
d<-sim_generate(s,1,123);d2<-sim_generate(s,1,123);stopifnot(identical(d,d2),abs(d$delta_actual-s$delta)<1e-10,all(is.na(d$zo)==(d$m==1)),max(abs(colMeans(d$X)))<1e-10)
# Oracle state in standardized coordinates must yield Bayes risk and agree with dense solve.
Lstd<-sweep(d$L,1,d$sd,'/');mustd<- -d$center/d$sd;psistd<-d$psi/d$sd^2
oracle<-list(state=list(mu=mustd,Lambda=Lstd,eta=eta_from_psi(psistd,1e-6),global=make_global(0,b_from_A(d$A))),psi_min=1e-6,k=3L)
stopifnot(abs(sim_risk(oracle,d)-d$bayes)<1e-9)
rule<-sim_discriminant(oracle,d);dense<-solve(tcrossprod(d$L)+diag(d$psi),drop(d$L%*%(d$A[1,]-d$A[2,])))
stopifnot(max(abs(rule$w-dense))<1e-9,abs(rule$c)<1e-9)
# Verify posterior predictions and original-coordinate discriminant agree for a fitted/start state.
st<-initial_factor_state(d$X,d$zo,d$m,2L,3L);f<-list(state=st,psi_min=1e-6,k=3L)
rule<-sim_discriminant(f,d);raw<-sweep(sweep(d$X,2,d$sd,'*'),2,d$center,'+')
posterior<-predict_from_state(st,d$X,2L,3L,include_missing=FALSE)
stopifnot(max(abs(drop(raw%*%rule$w)+rule$c-(posterior$logtau[,1]-posterior$logtau[,2])))<1e-8)
# Finite difference check of upstream Full analytic gradient at a regular point.
st$global$xi<-c(1,2);x<-pack_state(st,TRUE);v<-factor_value_gradient(d$X,d$zo,d$m,st,2L,3L,1e-6,TRUE)
fn<-function(a) -factor_loglik(d$X,d$zo,d$m,unpack_state(a,s$p,2L,3L,TRUE),2L,3L,1e-6,TRUE)
ix<-unique(round(seq(1,length(x),length.out=20)));fd<-sapply(ix,function(j){a<-b<-x;a[j]<-a[j]+1e-5;b[j]<-b[j]-1e-5;(fn(a)-fn(b))/2e-5})
stopifnot(abs(v$value-fn(x))<1e-8,max(abs(fd-v$gradient[ix])/(1+abs(fd)))<1e-4)
# Paired delta-method ratio with perfectly proportional excesses.
r<-sim_ratio(c(.02,.04,.06),c(.01,.02,.03));stopifnot(abs(r[1]-2)<1e-12,abs(r[2])<1e-12)
cat('Mathematical checks passed. Running small interface smoke fit...\n')
ctrl<-list(psi_min=1e-6,labeled_cycles=5L,mfa_cycles=5L,maxit=50L,rel_tol=1e-13,xi_bounds=c(-30,30,0,30),trace=FALSE,batch_maxit=50L,gradient_tol=1e-4)
a<-sim_replicate(s,1,123,ctrl);stopifnot(nrow(a$diag)==3,identical(a$diag$method,c('CC','IG','Full')),all(is.finite(a$diag$elapsed_s[1:2])),all(is.finite(a$diag$loglik[1:2])))
# A short budget is not expected to converge. Test checkpoint/report round trip.
out<-tempfile();dir.create(out);dir.create(sim_checkpoint(out,s$id,1),recursive=TRUE);a$attempt<-1L
sim_atomic_rds(a,file.path(sim_checkpoint(out,s$id,1),'attempt_000001.rds'));sim_report(out,s,2L)
ledger<-read.csv(file.path(out,'replicate_results.csv'));stopifnot(nrow(ledger)==2,ledger$status[2]=='PENDING',ledger$status[1]!='PENDING');unlink(out,recursive=TRUE)
cat('Smoke and reporting checks passed.\n')
