# Rebuild CSVs from committed checkpoints without fitting; do not run during fitting.
source('R/report.R')
out<-Sys.getenv('SIM_OUT','results/core')
if(file.exists(file.path(out,'.running_lock')))stop('Run in progress or stale lock; inspect first.')
meta<-readRDS(file.path(out,'manifest.rds'))
B<-as.integer(Sys.getenv('SIM_B',readLines(file.path(out,'planned_B.txt'),n=1)))
stopifnot(length(B)==1,is.finite(B),B>=1,B<=100000)
sim_report(out,meta$scenarios,B)
