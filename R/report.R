sim_bind <- function(x) if(length(x)) do.call(rbind,x) else data.frame()
sim_num <- function(x,fun) {x<-x[is.finite(x)];if(length(x)) fun(x) else NA_real_}
sim_mcse <- function(x) if(length(x)>1) sd(x)/sqrt(length(x)) else NA_real_
sim_ratio <- function(a,b) {
  # a=paired CC excess; b=paired comparator excess. Ratio of means, not mean ratios.
  n<-length(a); A<-if(n)mean(a) else NA_real_; B<-if(n)mean(b) else NA_real_
  if(!n || !is.finite(B) || B<=1e-12) return(c(RE=NA,MCSE=NA,lo=NA,hi=NA))
  re<-A/B; se<-sim_mcse((a-re*b)/B)
  c(RE=re,MCSE=se,lo=re-1.96*se,hi=re+1.96*se)
}
sim_atomic_rds <- function(x,path) {
  tmp <- tempfile(pattern='.tmp_',tmpdir=dirname(path));on.exit(unlink(tmp))
  saveRDS(x,tmp);if(!file.rename(tmp,path)) stop('Cannot commit ',path)
}
sim_write <- function(x,path) write.csv(x,path,row.names=FALSE,na='')
sim_checkpoint <- function(out,id,rep) file.path(out,'checkpoints',id,sprintf('rep_%05d',rep))
sim_latest <- function(out,id,rep) {
  f<-sort(list.files(sim_checkpoint(out,id,rep),pattern='^attempt_[0-9]+[.]rds$',full.names=TRUE))
  if(length(f)) readRDS(tail(f,1)) else NULL
}
sim_report <- function(out,scenarios,B) {
  diaglist<-list(); replist<-list(); histlist<-list(); tries<-list(); sums<-list(); timing<-list(); comparisons<-list()
  for(i in seq_len(nrow(scenarios))) {
    s<-scenarios[i,]; rs<-lapply(seq_len(B),function(r)sim_latest(out,s$id,r));present<-!vapply(rs,is.null,logical(1))
    rr<-rs[present]; complete<-vapply(rr,function(x)x$complete,logical(1)); good<-rr[complete]
    risk<-function(m) vapply(good,function(x)x$diag$risk[x$diag$method==m],numeric(1))
    risks<-lapply(c('CC','IG','Full'),risk); names(risks)<-c('CC','IG','Full'); bayes<-pnorm(-s$delta/2)
    # Keep every planned replication, including failed and pending, in ledger.
    for(r in seq_len(B)) {
      x<-rs[[r]]; status<-if(is.null(x))'PENDING' else if(x$complete)'COMPLETE' else 'INCOMPLETE'
      row<-data.frame(id=s$id,rep=r,status=status,bayes=bayes,seed=NA_integer_,attempt=NA_integer_,maxit=NA_integer_,run_id=NA_character_,workers=NA_integer_,
          gamma_real=NA_real_,qmean=NA_real_,delta_actual=NA_real_,n_label1=NA_integer_,n_label2=NA_integer_,p_used=NA_integer_,generation_s=NA_real_,rep_wall_s=NA_real_,CC=NA_real_,IG=NA_real_,Full=NA_real_)
      if(!is.null(x)) {
        for(nm in c('seed','attempt','maxit','gamma_real','qmean','delta_actual','n_label1','n_label2','p_used')) row[[nm]]<-x[[nm]]
        if(!is.null(x$run_id)) row$run_id<-x$run_id
        if(!is.null(x$workers)) row$workers<-x$workers
        row$generation_s<-x$gen_s;row$rep_wall_s<-x$wall_s
        row[c('CC','IG','Full')]<-as.list(x$diag$risk)
        diaglist[[length(diaglist)+1]]<-cbind(id=s$id,rep=r,seed=x$seed,attempt=x$attempt,maxit=x$maxit,x$diag)
        for(m in names(x$attempts)) {h<-x$attempts[[m]];if(!is.null(h)&&nrow(h)) histlist[[length(histlist)+1]]<-cbind(id=s$id,rep=r,method=m,run_attempt=x$attempt,h)}
        # Historical retries remain accessible and their costs are counted separately.
        fs<-list.files(sim_checkpoint(out,s$id,r),pattern='^attempt_[0-9]+[.]rds$',full.names=TRUE)
        for(f in fs) {a<-readRDS(f);tries[[length(tries)+1]]<-data.frame(id=s$id,rep=r,attempt=a$attempt,maxit=a$maxit,run_id=if(is.null(a$run_id))NA_character_ else a$run_id,workers=if(is.null(a$workers))NA_integer_ else a$workers,complete=a$complete,rep_wall_s=a$wall_s,CC_s=a$diag$elapsed_s[1],IG_s=a$diag$elapsed_s[2],Full_increment_s=a$diag$elapsed_s[3])}
      }
      replist[[length(replist)+1]]<-row
    }
    for(m in names(risks)) {
      v<-risks[[m]]; re<-if(m=='CC') c(RE=if(length(v)&&mean(v-bayes)>1e-12)1 else NA_real_,MCSE=NA,lo=NA,hi=NA) else sim_ratio(risks$CC-bayes,v-bayes)
      sums[[length(sums)+1]]<-cbind(s, data.frame(method=m,B_planned=B,B_attempted=sum(present),B_paired=length(good),B_failed=sum(present)-length(good),all_complete=length(good)==B,bayes=bayes,
         mean_gamma=sim_num(vapply(rr,function(x)x$gamma_real,numeric(1)),mean),risk=sim_num(v,mean),risk_MCSE=sim_mcse(v),excess=sim_num(v-bayes,mean),RE=unname(re[1]),RE_MCSE=unname(re[2]),RE_lo=unname(re[3]),RE_hi=unname(re[4])))
      attempted<-lapply(rr,function(x)x$diag[x$diag$method==m,,drop=FALSE]); ds<-sim_bind(attempted)
      secs<-vapply(good,function(x){t<-x$diag$elapsed_s; if(m=='Full') t[2]+t[3] else t[match(m,c('CC','IG','Full'))]},numeric(1))
      inc<-vapply(good,function(x)x$diag$elapsed_s[match(m,c('CC','IG','Full'))],numeric(1))
      timing[[length(timing)+1]]<-cbind(s,data.frame(method=m,B_planned=B,B_paired=length(good),n_converged=if(nrow(ds))sum(ds$status=='converged') else 0L,
        n_started=if(nrow(ds))sum(is.finite(ds$elapsed_s)) else 0L,n_blocked=if(nrow(ds))sum(ds$status=='blocked_by_IG') else 0L,
        mean_total_s=sim_num(secs,mean),sd_total_s=sim_num(secs,sd),median_total_s=sim_num(secs,median),p90_total_s=sim_num(secs,function(x)unname(quantile(x,.9))),mean_increment_s=sim_num(inc,mean),
        latest_attempt_sum_s=if(nrow(ds))sum(ds$elapsed_s,na.rm=TRUE) else 0))
    }
    for(m in c('CC','IG')) {
      dif<-risks$Full-risks[[m]]; md<-sim_num(dif,mean); se<-sim_mcse(dif)
      comparisons[[length(comparisons)+1]]<-cbind(s,data.frame(comparator=m,B_paired=length(good),mean_difference=md,MCSE=se,lo=md-1.96*se,hi=md+1.96*se,Full_lower=sum(dif<0),equal=sum(dif==0),Full_higher=sum(dif>0)))
    }
  }
  repdf<-sim_bind(replist); summary<-sim_bind(sums); times<-sim_bind(timing); history<-sim_bind(tries)
  sim_write(repdf,file.path(out,'replicate_results.csv'));sim_write(sim_bind(diaglist),file.path(out,'fit_diagnostics.csv'))
  sim_write(sim_bind(histlist),file.path(out,'optimizer_attempts.csv'));sim_write(history,file.path(out,'retry_history.csv'))
  sim_write(summary,file.path(out,'summary_risk_RE.csv'));sim_write(times,file.path(out,'summary_time.csv'))
  sim_write(sim_bind(comparisons),file.path(out,'paired_comparisons.csv'))
  if(nrow(history)) sim_write(aggregate(cbind(rep_wall_s,CC_s,IG_s,Full_increment_s)~id,data=transform(history,CC_s=ifelse(is.na(CC_s),0,CC_s),IG_s=ifelse(is.na(IG_s),0,IG_s),Full_increment_s=ifelse(is.na(Full_increment_s),0,Full_increment_s)),FUN=sum),file.path(out,'total_worker_cost.csv'))
  writeLines(c(sprintf('COMPLETE %d / %d',sum(repdf$status=='COMPLETE'),nrow(repdf)),sprintf('INCOMPLETE %d; PENDING %d',sum(repdf$status=='INCOMPLETE'),sum(repdf$status=='PENDING')), 'Only complete paired replications enter primary summary; incomplete scenarios are provisional.'),file.path(out,'run_status.txt'))
  invisible(summary)
}
