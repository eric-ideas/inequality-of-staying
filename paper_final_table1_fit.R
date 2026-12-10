# Sample sizes and fit statistics for Table 1 (FE2 earnings capacity, initial size controlled).
# Re-fits the point estimates of portability_sorting.rmd (worker-effect-estimation) without the bootstrap.
# Run: Rscript paper_final_table1_fit.R   -> output/paper_final/table1_fit.csv
library(data.table);library(fixest)
x<-readRDS('data/derived/worker_effect_analysis.rds');wpre<-x$pre;wpost<-x$post;wnew<-x$new
z<-copy(wpre)
mod<-feols(lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|id+calendar,data=z,notes=FALSE,warn=FALSE)
alpha<-fixef(mod)$id;res<-resid(mod)
tt<-z[,.(n=.N),by=id];tt[,raw:=unname(alpha[as.character(id)])];tt[,raw:=raw-mean(raw)]
sigma2<-sum(res^2)/(nrow(z)-nrow(tt)-(mod$nparams-length(alpha)))
tau2<-max(0,mean(tt$raw^2)-mean(sigma2/tt$n))
tt[,alpha:=tau2/(tau2+sigma2/n)*raw];tt[,score:=(alpha-mean(alpha))/sqrt(mean((alpha-mean(alpha))^2))]
rhs<-'score+A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
out<-list()
for(s in list(list('lw','New destination'),list('large','Later panel'),list('logs','New destination'))){
 v<-merge(if(s[[2]]=='Later panel')copy(wpost)else copy(wnew),tt[,.(id,score)],by='id');v[,wt:=1/.N,by=id]
 f<-as.formula(paste(s[[1]],'~',rhs))
 if(s[[1]]=='large'){
  m<-feglm(f,data=v,weights=~wt,family=binomial('probit'),notes=FALSE,warn=FALSE)
  XX<-model.matrix(m,type='rhs');eta<-drop(XX%*%coef(m));est<-100*coef(m)['score']*weighted.mean(dnorm(eta),v$wt)
  fit<-as.numeric(fitstat(m,'pr2')[[1]]);stat<-'McFadden pseudo-R2'
 }else{m<-feols(f,data=v,weights=~wt,notes=FALSE,warn=FALSE);est<-coef(m)['score'];fit<-as.numeric(fitstat(m,'r2')[[1]]);stat<-'R2'}
 out[[s[[1]]]]<-data.table(Outcome=s[[1]],Sample=s[[2]],Estimate=as.numeric(est),Observations=nobs(m),Workers=uniqueN(v$id),Fit=fit,Statistic=stat)
}
out<-rbindlist(out);print(out);fwrite(out,'output/paper_final/table1_fit.csv')
