# Publication-oriented CSV-derived figures; no new simulation runs.
# Run after RUN_SIMULATION.R with same SIM_OUT. Incomplete scenarios are marked.
out<-Sys.getenv('SIM_OUT','results/core')
a<-read.csv(file.path(out,'summary_risk_RE.csv'));b<-read.csv(file.path(out,'summary_time.csv'))
cols<-c(IG='#C55A11',Full='#21618C',CC='#555555'); pch<-c(IG=15,Full=16,CC=17)
plot_panel<-function(ids,x,xlab,main,y='RE') {
  z<-a[a$id %in% ids & a$method %in% c('IG','Full'),];z$x<-x[match(z$id,ids)]
  vv<-c(z$RE,z$RE_lo,z$RE_hi,1);vv<-vv[is.finite(vv)];ylim<-range(vv);if(diff(ylim)==0)ylim<-ylim+c(-.1,.1)
  plot(range(x),ylim,type='n',xlab=xlab,ylab='Relative efficiency vs CC',main=main,xaxt='n');axis(1,at=x);abline(h=1,lty=3,col='gray50');grid(nx=NA,ny=NULL,col='gray90')
  for(m in c('IG','Full')) {q<-z[z$method==m & is.finite(z$RE),];q<-q[order(q$x),];if(nrow(q)){lines(q$x,q$RE,col=cols[m]);points(q$x,q$RE,pch=ifelse(q$all_complete,pch[m],1),col=cols[m]);ok<-is.finite(q$RE_lo)&is.finite(q$RE_hi);if(any(ok))arrows(q$x[ok],q$RE_lo[ok],q$x[ok],q$RE_hi[ok],angle=90,code=3,length=.04,col=cols[m])}}
  legend('topright',c('IG','Full'),col=cols[c('IG','Full')],pch=pch[c('IG','Full')],bty='n',cex=.8)
}
if(all(sprintf('C%02d',1:9) %in% a$id)) {
  pdf(file.path(out,'figure_core_RE.pdf'),width=10,height=8);par(mfrow=c(2,2),mar=c(4,4,3,1))
  plot_panel(c('C01','C02'),c(1.5,2.5),'Class separation','(a) Missing rate = 0.30')
  plot_panel(c('C03','C04'),c(1.5,2.5),'Class separation','(b) Missing rate = 0.50')
  plot_panel(c('C04','C05','C06','C07'),c(100,300,500,800),'Feature dimension p','(c) Feature dimension')
  plot_panel(c('C08','C06','C09'),c(2,3,5),'Factor dimension k','(d) Factor dimension');dev.off()
}
ids<-unique(b$id);t<-sapply(c('CC','IG','Full'),function(m){q<-b[b$method==m,];q$mean_total_s[match(ids,q$id)]});rownames(t)<-ids
if(any(is.finite(t))) {pdf(file.path(out,'figure_runtime.pdf'),width=max(9,length(ids)*.38),height=5.5);par(mar=c(6,4,3,1));barplot(t(t),beside=TRUE,col=cols[c('CC','IG','Full')],las=2,ylab='Mean elapsed seconds (paired converged)',main='End-to-end fitting time',legend.text=c('CC','IG','Full incl. IG'),args.legend=list(x='topright',bty='n'));dev.off()}
