sim_int <- function(name,default,min=1,max=.Machine$integer.max) {
  x<-suppressWarnings(as.numeric(Sys.getenv(name,as.character(default))))
  if(!is.finite(x)||x!=floor(x)||x<min||x>max)stop('Invalid ',name)
  as.integer(x)
}
sim_task <- function(task) {
  s<-task$s;r<-task$rep;dir<-sim_checkpoint(sim_out,s$id,r)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  f<-list.files(dir,pattern='^attempt_[0-9]+[.]rds$')
  a<-length(f)+1L
  x<-sim_replicate(s,r,sim_base_seed,sim_ctrl);x$attempt<-a;x$run_id<-sim_run_id;x$workers<-sim_workers
  sim_atomic_rds(x,file.path(dir,sprintf('attempt_%06d.rds',a)))
  c(id=s$id,rep=r,attempt=a,complete=x$complete,wall_s=round(x$wall_s,3))
}
sim_main <- function() {
  # PSOCK works on Windows, macOS and Linux. Set before creating workers.
  Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',BLIS_NUM_THREADS='1')
  profile<-Sys.getenv('SIM_PROFILE','core');if(!profile %in% c('core','extended','pilot')) stop('SIM_PROFILE: core, extended or pilot')
  B<-sim_int('SIM_B',if(profile=='pilot') 4L else if(profile=='core') 1000L else 500L,max=100000L)
  cores<-sim_int('SIM_CORES',12L,max=128L); batch<-sim_int('SIM_REPORT_EVERY',max(cores,100L))
  sim_base_seed<-sim_int('SIM_BASE_SEED',20261203L,max=1000000000L)
  sim_ctrl<-list(psi_min=1e-6,labeled_cycles=5L,mfa_cycles=5L,maxit=sim_int('SIM_MAXIT',4000L),rel_tol=1e-13,xi_bounds=c(-30,30,0,30),trace=FALSE,batch_maxit=500L,gradient_tol=1e-4)
  config<-Sys.getenv('SIM_CONFIG','config/scenarios.csv'); all<-read.csv(config,stringsAsFactors=FALSE)
  stopifnot(identical(names(all),c('id','study','n','p','k_true','k_fit','delta','gamma','xi1')),nrow(all)>0,!anyDuplicated(all$id),all(grepl('^[A-Z][0-9]{2,3}$',all$id)))
  for(nm in c('n','p','k_true','k_fit'))stopifnot(all(is.finite(all[[nm]])&all[[nm]]==floor(all[[nm]])&all[[nm]]>0))
  stopifnot(all(all$p<=5000),all(all$k_true<all$p),all(all$k_fit<pmin(all$n,all$p)),all(all$n>=5),all(is.finite(all$delta)&all$delta>0),all(is.finite(all$gamma)&all$gamma>0&all$gamma<1),all(is.finite(all$xi1)&all$xi1>=0))
  # Reject ambiguous ID aliases such as C01 and C001.
  stopifnot(!anyDuplicated(vapply(all$id,function(id)sim_seed(id,1L,sim_base_seed),integer(1))))
  ids<-Sys.getenv('SIM_IDS','')
  scenarios<-if(nzchar(ids)) {ids<-trimws(strsplit(ids,',',fixed=TRUE)[[1]]);stopifnot(all(ids %in% all$id),!anyDuplicated(ids));all[match(ids,all$id),,drop=FALSE]} else if(profile=='core') all[all$study=='core',,drop=FALSE] else if(profile=='pilot') all[all$id %in% c('C04','C07','S01'),,drop=FALSE] else all
  stopifnot(nrow(scenarios)>0)
  scenarios$xi0<-mapply(sim_calibrate,scenarios$delta,scenarios$gamma,scenarios$xi1)
  rownames(scenarios)<-NULL
  sim_out<-Sys.getenv('SIM_OUT',file.path('results',profile));dir.create(sim_out,recursive=TRUE,showWarnings=FALSE);sim_out<-normalizePath(sim_out)
  lock<-file.path(sim_out,'.running_lock');if(!dir.create(lock,showWarnings=FALSE))stop('Output locked: ',lock,'; remove only after confirming no other process is running.')
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  files<-c('R/core_model.R','R/optimizer.R','R/load_all.R','R/simulation.R','R/report.R','scripts/run_simulation.R','RUN_SIMULATION.R')
  meta<-list(scenarios=scenarios,base_seed=sim_base_seed,ctrl=sim_ctrl[names(sim_ctrl)!='maxit'],R=R.version.string,hash=tools::md5sum(files))
  mp<-file.path(sim_out,'manifest.rds');if(file.exists(mp)) {if(!identical(readRDS(mp),meta))stop('Settings/source/R version changed: use a new SIM_OUT. B, cores and maxit may change.')} else sim_atomic_rds(meta,mp)
  sim_write(scenarios,file.path(sim_out,'scenarios_used.csv'))
  writeLines(as.character(B),file.path(sim_out,'planned_B.txt'))
  tasks<-list();for(i in seq_len(nrow(scenarios)))for(r in seq_len(B)) {
    s<-scenarios[i,,drop=FALSE];old<-sim_latest(sim_out,s$id,r)
    if(is.null(old)||!old$complete)tasks[[length(tasks)+1L]]<-list(s=s,rep=r)
  }
  sim_run_id<-paste0(format(Sys.time(),'%Y%m%dT%H%M%OS3'),'-',Sys.getpid());sim_workers<-min(cores,length(tasks))
  dir.create(file.path(sim_out,'run_metadata'),showWarnings=FALSE)
  session<-capture.output(sessionInfo());writeLines(session,file.path(sim_out,'session_info.txt'))
  machine<-Sys.info();cpu<-if(file.exists('/proc/cpuinfo')) unique(grep('^model name',readLines('/proc/cpuinfo'),value=TRUE)) else Sys.getenv('PROCESSOR_IDENTIFIER');writeLines(c(paste(names(machine),machine,sep=': '),paste('CPU:',paste(cpu,collapse='; ')),paste('workers requested:',cores),paste('workers used:',sim_workers),paste('thread env:',paste(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')),collapse=',')),paste('logical cores:',parallel::detectCores()),'BLAS thread environment set; actual count not verified for an already-running RStudio session.'),file.path(sim_out,'machine_info.txt'))
  file.copy(file.path(sim_out,'machine_info.txt'),file.path(sim_out,'run_metadata',paste0(sim_run_id,'_machine.txt')))
  writeLines(session,file.path(sim_out,'run_metadata',paste0(sim_run_id,'_session.txt')))
  cat(sprintf('Scenarios: %d; B=%d; pending/retry: %d; workers: %d (requested %d)\n',nrow(scenarios),B,length(tasks),sim_workers,cores))
  t0<-proc.time()[3];started<-as.character(Sys.time());cl<-NULL
  if(length(tasks)&&cores>1L) {
    cl<-parallel::makeCluster(sim_workers,outfile=file.path(sim_out,'workers.log'))
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(wd){setwd(wd);source('R/load_all.R');source('R/simulation.R');source('R/report.R');source('scripts/run_simulation.R');NULL},getwd())
    parallel::clusterExport(cl,c('sim_out','sim_base_seed','sim_ctrl','sim_run_id','sim_workers'),envir=environment())
  }
  # Single-core uses a closure to supply the same values as worker globals.
  task_local<-sim_task;environment(task_local)<-environment()
  # Report in batches; checkpoints commit as workers finish, even between reports.
  if(length(tasks)) for(start in seq.int(1L,length(tasks),by=batch)) {
    subset<-tasks[start:min(length(tasks),start+batch-1L)]
    res<-if(is.null(cl)) lapply(subset,task_local) else parallel::parLapplyLB(cl,subset,sim_task)
    print(do.call(rbind,res));sim_report(sim_out,scenarios,B)
  }
  sim_report(sim_out,scenarios,B)
  run<-data.frame(run_id=sim_run_id,start=started,end=as.character(Sys.time()),B=B,workers=sim_workers,maxit=sim_ctrl$maxit,tasks=length(tasks),wall_s=unname(proc.time()[3]-t0),stringsAsFactors=FALSE)
  path<-file.path(sim_out,'run_history.csv');if(file.exists(path))run<-rbind(read.csv(path,stringsAsFactors=FALSE),run);sim_write(run,path)
  cat('Finished reporting: ',sim_out,'\n')
}
