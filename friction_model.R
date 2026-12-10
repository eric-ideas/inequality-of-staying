# Reproduce: Rscript friction_model.R (from the project root).
# Additive wage posting with common versus type-dependent exogenous contacts.
library(data.table); library(fixest); library(jsonlite); library(digest)
setFixest_nthreads(1);setDTthreads(1)
od<-'output/friction_model';dir.create(od,recursive=TRUE,showWarnings=FALSE)
seed<-20261101L;set.seed(seed)
wd<-readRDS('data/derived/worker_effect_analysis.rds')
sp<-readRDS('data/derived/model_spells.rds');pre<-copy(wd$pre)
scorefit<-function(mult=NULL){
 if(is.null(mult))mult<-data.table(id=unique(pre$id),mult=1)
 z<-merge(pre,mult,by='id')[mult>0]
 f<-feols(lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|id+calendar,z,weights=~mult,notes=FALSE,warn=FALSE)
 a<-fixef(f)$id;t<-z[,.(Reports=.N,mult=mult[1]),by=id];t[,raw:=unname(a[as.character(id)])];t[,raw:=raw-weighted.mean(raw,mult)]
 sig<-sum(z$mult*resid(f)^2)/(sum(z$mult)-sum(t$mult)-(f$nparams-nrow(t)))
 tau<-max(0,weighted.mean(t$raw^2,t$mult)-weighted.mean(sig/t$Reports,t$mult))
 t[,score:=tau/(tau+sig/Reports)*raw];t[,score:=(score-weighted.mean(score,mult))/sqrt(weighted.mean((score-weighted.mean(score,mult))^2,mult))]
 t[,.(id,score,mult)]
}
types<-scorefit();bounds<-quantile(types$score,c(.2,.4,.6,.8));types[,g:=findInterval(score,bounds,left.open=TRUE)+1L]
support<-types[,.(z=mean(score)),by=g][order(g)];support[,aunit:=(z-min(z))/(max(z)-min(z))]
d<-merge(copy(wd$post),types[,.(id,score,g)],by='id')
epoch<-as.Date('1977-12-31');d[,obs:=.I];d[,firstdate:=as.Date(sprintf('%04d-%02d-01',calendar,month))];d[,lastdate:=as.Date(format(firstdate+32,'%Y-%m-01'))-1]
d[,`:=`(lo=floor(as.numeric(firstdate-epoch)/7),hi=ceiling(as.numeric(lastdate-epoch)/7))]
links<-merge(d[,.(id,job,obs,lo,hi)],sp[state=='E',.(id,job,startweek,endweek)],by=c('id','job'),allow.cartesian=TRUE)
d<-d[obs%in%unique(links[startweek<=hi&endweek>=lo,obs])];setorder(d,id,calendar,month)
anchor<-pre[order(calendar,month),.SD[.N],by=id][,.(id,t0=calendar+month/12)]
d<-merge(d,anchor,by='id');setorder(d,id,calendar,month)
d[,time:=calendar+month/12];d[,horizon:=time-t0];d[,previous:=shift(time,fill=t0[1]),by=id]
d[,newhorizon:=time-previous];stopifnot(all(d$horizon>0),all(d$newhorizon>0))
cpi<-c(148.2,152.4,156.9,160.5,163,166.6,172.2);d[,real_lw:=lw+log(251.107/cpi[calendar-1993])]
d[,wt:=1/.N,by=id]
# Rank-initialize from preperiod workplace size, never a postperiod size outcome.
people<-unique(d[,.(id,g,score,initiallogs)]);setorder(people,id)
people[,v0:=(frank(initiallogs,ties.method='average')-.5)/.N]
d<-merge(d,people[,.(id,v0)],by='id');setorder(d,id,calendar,month)
n<-d[new==TRUE,.SD[1],by=id];n[,wt:=1]
sf<-copy(sp[id%in%people$id]);last<-floor(as.numeric(as.Date('2000-12-31')-epoch)/7)
sf<-sf[startweek<=last];sf[endweek>last,`:=`(endweek=last,event='Censored')];sf[,weeks:=endweek-startweek+1]
sf<-merge(sf,people[,.(id,g,score)],by='id')
pairs<-copy(d);pairs[,`:=`(priorw=shift(real_lw),priorjob=shift(job),priorlogs=shift(logs),priorcal=shift(time)),by=id]
pairs<-pairs[between(time-priorcal,1.5,2.5)&job!=priorjob];pairs[,wt:=1/.N,by=id]
controls<-'A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
formula_for<-function(y,extra='')as.formula(paste(y,'~score+',controls,extra))
wvar<-function(x,w)weighted.mean((x-weighted.mean(x,w))^2,w)
wq<-function(x,w,p){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=p,rule=2)$y}
reg<-function(y,z,extra='')feols(formula_for(y,extra),z,weights=~wt,vcov=~id,notes=FALSE,warn=FALSE)
flow<-function(z,ev){m<-if('mult'%in%names(z))z$mult else rep(1,nrow(z));st<-if(ev=='UE')'U'else'E';sum(m*(z$event==ev))/sum(m[z$state==st]*z$weeks[z$state==st]/52)}
empirical<-function(dd,nn,ss,s=support){
 out<-c(UE=flow(ss,'UE'),EE=flow(ss,'EE'),EU=flow(ss,'EU'),
  Portability=coef(reg('real_lw',nn))['score'],Sorting=coef(reg('large',dd))['score'],
  Destination=coef(reg('logs',nn))['score'],SizeSD=sqrt(wvar(dd$logs,dd$wt)),Median=wq(exp(dd$real_lw),dd$wt,.5),LargeShare=weighted.mean(dd$large,dd$wt))
 fw<-reg('real_lw',dd);out<-c(out,WageSD=sqrt(wvar(resid(fw)+coef(fw)['score']*dd$score,dd$wt)))
 ss<-copy(ss);if(!'mult'%in%names(ss))ss[,mult:=1]
 rr<-ss[state=='E',.(r=sum(mult*(event=='EE'))/sum(mult*weeks/52)),by=g]
 out<-c(out,EEGradient=coef(lm(r~s$z,rr[order(g)]))[2])
 # Destination wage-size association is a distinct selection-conditioned check.
 out<-c(out,DestinationWageSize=coef(reg('real_lw',nn,'+logs'))['logs'])
 names(out)<-sub('\\..*$','',names(out));out
}
target<-empirical(d,n,sf)
# Remove observed controls, but retain the score component, for wage dispersion.
fw<-reg('real_lw',d);wageadjustment<-d$real_lw-resid(fw)-coef(fw)['score']*d$score
# For model regressions, the exact observed covariate matrices and weights are used.
proj<-function(z){X<-model.matrix(formula_for('real_lw'),z);i<-which(colnames(X)=='score');qrw<-qr(X*sqrt(z$wt));list(X=X,weights=z$wt,score=i,qr=qrw)}
PD<-proj(d);PN<-proj(n)
slope<-function(y,P)qr.coef(P$qr,y*sqrt(P$weights))[P$score]
partial_resid<-function(y,P){b<-qr.coef(P$qr,y*sqrt(P$weights));b[is.na(b)]<-0;y-drop(P$X%*%b)+b[P$score]*P$X[,P$score]}
mu<-people[,.N,by=g][order(g)]$N;mu<-mu/sum(mu)
delta<-unname(target['EU']);rho<--log(.95);home<-0
# Predeclared main target sets: sorting is omitted only for the common-rate benchmark.
mainkeys<-c('UE','EE','Portability','Sorting','WageSD')
scales<-c(UE=.05,EE=.005,Portability=.02,Sorting=.01,WageSD=.02)
trap<-function(q,x)sum(diff(q)*(head(x,-1)+tail(x,-1))/2)
cumtrap<-function(q,x)c(0,cumsum(diff(q)*(head(x,-1)+tail(x,-1))/2))
# Literal closed-form BM wage solution, with numerical one-dimensional integrals.
equilibrium<-function(v,common=FALSE,N=401){
 lu0<-exp(v[1]);le0<-exp(v[2]);eta<-if(common)0 else v[3]
 off<-if(common)2L else 3L;Aspan<-exp(v[off+1]);B<-exp(v[off+2]);q<-seq(0,1,length.out=N)
 lu<-lu0*exp(eta*support$z);le<-le0*exp(eta*support$z);a<-Aspan*support$aunit
 if(any(!is.finite(c(lu,le,a,B)))||max(c(lu,le))>100||min(c(lu,le))<1e-5)stop('Invalid rates')
 tt<-lapply(1:5,function(g){D<-delta+le[g]*(1-q);d0<-D[1]
  im<-trap(q,(1-q)*2*le[g]*D/(d0^2*(rho+D)))
  ip<-trap(q,(1-q)*2*le[g]*B*q/(d0*(rho+D)))
  m0<-(a[g]+1-home-(lu[g]-le[g])*ip)/(1+(lu[g]-le[g])*im)
  if(m0<=0)stop('Outside all-active equilibrium')
  margin<-m0*D^2/d0^2+B*D*q/d0;w<-a[g]+1+B*q-margin
  if(min(w)<=0||any(diff(w)< -1e-8))stop('Invalid wages')
  u<-delta/(delta+lu[g]);G<-delta*q/D;dens<-delta*(delta+le[g])/D^2
  wp<-2*le[g]*margin/D
  J<-tail(cumtrap(q,(1-q)*wp/(rho+D)),1)-cumtrap(q,(1-q)*wp/(rho+D))
  U<-(home+lu[g]*J[1])/rho;V<-U+cumtrap(q,wp/(rho+D))
  list(w=w,u=u,G=G,dens=dens,n=(1-u)*dens,margin=margin,D=D,wp=wp,J=J,U=U,V=V,m0=m0)
 })
 emp<-mu*vapply(tt,function(t)1-t$u,0.);emp<-emp/sum(emp)
 sizebase<-Reduce('+',Map(function(t,m)m*t$n,tt,mu))
 # Workplace count/mass is anchored to the overall large-workplace share.
 mixG<-Reduce('+',Map(function(t,m)m*t$G,tt,emp));cut<-approx(mixG,q,1-target['LargeShare'])$y
 M<-100/approx(q,sizebase,cut)$y;size<-M*sizebase
 list(v=v,common=common,q=q,tt=tt,lu=lu,le=le,a=a,B=B,eta=eta,emp=emp,M=M,size=size,mixG=mixG,cut=cut)
}
# Exact transient employment CDF from an initially employed worker at rank q0.
# F(q,t)=1[q0<=q]exp(-d(q)t)+lambda_U*q*u_ss*integral.
transition<-function(q,T,q0,lu,le){
 D<-delta+le*(1-q);aa<-delta+lu
 E<-exp(-outer(T,D));EA<-exp(-aa*T)
 den<-D-aa;ratio<-sweep(EA-E,2,den,'/')
 near<-abs(den)<1e-9;if(any(near))ratio[,near]<-T*exp(-aa*T)
 I<-sweep(1-E,2,D,'/')-ratio
 out<-E*(outer(q0,q,'<=')*1)+sweep(I,2,lu*q*delta/aa,'*')
 out[,q==0]<-0;out
}
# Expected observations conditional on employment; new destinations condition on a change.
predict_rows<-function(e,rows,new=FALSE,N=151){
 edges<-seq(0,1,length.out=N+1);mid<-(head(edges,-1)+tail(edges,-1))/2
 ls<-log(approx(e$q,e$size,mid)$y);large<-as.numeric(mid>=e$cut)
 out<-matrix(NA_real_,nrow(rows),5,dimnames=list(NULL,c('lw','lw2','logs','large','employment')))
 q0<-approx(e$mixG,e$q,rows$v0,rule=2)$y
 for(g in 1:5){ix<-which(rows$g==g);T<-if(new)rows$newhorizon[ix] else rows$horizon[ix]
  F<-transition(edges,T,q0[ix],e$lu[g],e$le[g]);mass<-F[,-1,drop=FALSE]-F[,-ncol(F),drop=FALSE]
  atom<-exp(-(delta+e$le[g]*(1-q0[ix]))*T);bin<-pmin(N,pmax(1,findInterval(q0[ix],edges)))
  mass[cbind(seq_along(ix),bin)]<-mass[cbind(seq_along(ix),bin)]-atom
  if(min(mass)< -1e-7)stop('Negative transition mass');mass<-pmax(mass,0)
  lw<-log(approx(e$q,e$tt[[g]]$w,mid)$y)
  den<-rowSums(mass);num<-cbind(drop(mass%*%lw),drop(mass%*%(lw^2)),drop(mass%*%ls),drop(mass%*%large))
  if(!new){w0<-log(approx(e$q,e$tt[[g]]$w,q0[ix])$y);s0<-log(approx(e$q,e$size,q0[ix])$y)
   num<-num+atom*cbind(w0,w0^2,s0,as.numeric(q0[ix]>=e$cut));den<-den+atom}
  Fcut<-as.numeric(transition(e$cut,T,q0[ix],e$lu[g],e$le[g]))
  totalE<-1-delta/(delta+e$lu[g])*(1-exp(-(delta+e$lu[g])*T))
  num[,4]<-totalE-Fcut-if(new)atom*as.numeric(q0[ix]>e$cut)else 0
  out[ix,]<-cbind(num/den,den)
 }
 out
}
modelmom<-function(e,N=151,full=FALSE){
 P<-predict_rows(e,d,FALSE,N);PNN<-predict_rows(e,n,TRUE,N)
 un<-vapply(e$tt,function(t)t$u,0.);UE<-sum(mu*un*e$lu)/sum(mu*un)
 k<-e$le/delta;ee<-delta*((1+k)/k*log1p(k)-1);EE<-sum(e$emp*ee)
 # Identical regression controls on data and model. Model wage residual variance
 # includes the conditional within-rank variance rather than just predicted means.
 pres<-partial_resid(P[,'lw'],PD)
 variance<-wvar(pres,d$wt)+weighted.mean(pmax(0,P[,'lw2']-P[,'lw']^2),d$wt)
 mm<-c(UE=UE,EE=EE,Portability=unname(slope(PNN[,'lw'],PN)),Sorting=unname(slope(P[,'large'],PD)),WageSD=sqrt(variance),
  Destination=unname(slope(PNN[,'logs'],PN)),EEGradient=unname(coef(lm(ee~support$z))[2]))
 q<-e$q;LS<-log(e$size);mn<-sum(vapply(1:5,function(g)e$emp[g]*trap(q,e$tt[[g]]$dens*LS),0.))
 mm<-c(mm,SizeSD=sqrt(sum(vapply(1:5,function(g)e$emp[g]*trap(q,e$tt[[g]]$dens*(LS-mn)^2),0.))))
 # Destination wage-size regression from full within-observation rank distribution
 # is evaluated separately at final fits; do not regress conditional means.
 if(full)return(list(m=mm,panel=P,new=PNN));mm
}
objective<-function(v,common=FALSE,N=151,ret=FALSE){
 keys<-if(common)setdiff(mainkeys,'Sorting')else mainkeys
 z<-tryCatch({e<-equilibrium(v,common,N=401);m<-modelmom(e,N);loss<-sum(((m[keys]-target[keys])/scales[keys])^2)
  list(e=e,m=m,loss=loss,v=v)},error=function(err)NULL)
 if(ret)return(z);if(is.null(z))1e8+sum(v^2)else z$loss
}
fwrite(data.table(Key=names(target),Data=as.numeric(target)),file.path(od,'data_moments.csv'))
fwrite(data.table(Sample=c('Later panel','First new employer','Flow spells','Adjacent different-employer pairs'),Observations=c(nrow(d),nrow(n),nrow(sf),nrow(pairs)),Workers=c(uniqueN(d$id),uniqueN(n$id),uniqueN(sf$id),uniqueN(pairs$id))),file.path(od,'samples.csv'))
fwrite(support,file.path(od,'type_support.csv'))
saveRDS(list(d=d,n=n,sf=sf,pre=pre,types=types,people=people,pairs=pairs,target=target),file.path(od,'inputs.rds'))
 history<-pre[id%in%d$id,.(Employers=uniqueN(job)),by=id]
 fwrite(history[,.(Workers=.N,MultipleEmployerWorkers=sum(Employers>1),Share=mean(Employers>1))],file.path(od,'source_history_diagnostic.csv'))
if(!isTRUE(getOption('friction.library_only',FALSE))&&getOption('friction.stage','all')%in%c('exploratory','fit')){
 fits<-list()
 for(common in c(TRUE,FALSE)){
  name<-if(common)'M1'else'M2';starts<-if(common)list(log(c(1.8,.4,2,.1)),log(c(1.8,.4,3,.3)))else list(c(log(c(1.8,.4)),.3,log(c(2,.1))),c(log(c(1.8,.4)),.8,log(c(3,.1))))
  attempts<-list()
  for(j in seq_along(starts)){
   oo<-optim(starts[[j]],objective,common=common,N=101,method='Nelder-Mead',control=list(maxit=1500,reltol=1e-9))
   zz<-objective(oo$par,common,101,TRUE);if(!is.null(zz)){zz$convergence<-oo$convergence;attempts[[j]]<-zz}
   cat(name,'start',j,'loss',oo$value,'\n');flush.console();saveRDS(attempts,file.path(od,paste0(name,'_attempts.rds')))
  }
  best<-attempts[[which.min(vapply(attempts,function(x)x$loss,0.))]]
  oo<-optim(best$v,objective,common=common,N=301,method='Nelder-Mead',control=list(maxit=1500,reltol=1e-9))
  best<-objective(oo$par,common,601,TRUE);best$convergence<-oo$convergence
  fits[[name]]<-best;saveRDS(best,file.path(od,paste0(name,'_fit.rds')))
  cat(name,'FINAL loss',best$loss,'\n');print(best$m);flush.console()
 }
 saveRDS(fits,file.path(od,'fits.rds'))
}

if(!isTRUE(getOption('friction.library_only',FALSE))&&getOption('friction.stage','all')%in%c('all','data')){
 # Conditional interaction diagnostics; retain both signs and both control sets.
 interaction<-list()
 for(term in c('experience','score'))for(fe in c(FALSE,TRUE)){
  f<-if(fe)feols(as.formula(paste0('real_lw~logs+experience+experience2+',term,':logs+factor(occ)+factor(ind)+factor(region)|id+calendar')),d,vcov=~id,notes=FALSE,warn=FALSE)else reg('real_lw',d,paste0('+logs+',term,':logs'))
  ct<-coeftable(f);ix<-grep(':',rownames(ct));interaction[[paste(term,fe)]]<-data.table(Interaction=term,WorkerFE=fe,Estimate=ct[ix,1],SE=ct[ix,2],P=ct[ix,4],Lower=ct[ix,1]-1.96*ct[ix,2],Upper=ct[ix,1]+1.96*ct[ix,2],Observations=nobs(f))
 }
 fwrite(rbindlist(interaction),file.path(od,'wage_interactions.csv'))
 # Empirically anchored transitory-wage diagnostic; not silently added to fitting.
 f<-feols(real_lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|id+calendar,d,fixef.rm='none',notes=FALSE,warn=FALSE)
 zz<-copy(d);zz[,res:=resid(f)];setorder(zz,id,time);zz[,`:=`(dr=res-shift(res),pj=shift(job),dt=time-shift(time)),by=id];zz<-zz[job==pj&between(dt,.5,2.5)]
 fwrite(data.table(SD=sqrt(var(zz$dr)/2),Observations=nrow(zz),Workers=uniqueN(zz$id)),file.path(od,'transitory_wage_diagnostic.csv'))
 Bboot<-399L;ids<-unique(pre$id);draws<-vector('list',Bboot)
 brange<-seq.int(getOption('friction.bootstrap_start',1L),getOption('friction.bootstrap_end',Bboot))
 for(b in brange){
  set.seed(seed+b)
  mult<-data.table(id=sample(ids,length(ids),replace=TRUE))[,.(mult=.N),by=id]
  val<-tryCatch({bt<-scorefit(mult);cuts<-vapply(c(.2,.4,.6,.8),function(p)wq(bt$score,bt$mult,p),0.)
   bt[,g:=findInterval(score,cuts,left.open=TRUE)+1L];bs<-bt[,.(z=weighted.mean(score,mult)),by=g][order(g)]
   dd<-merge(as.data.table(as.data.frame(d)[,setdiff(names(d),c('score','g')),drop=FALSE]),bt,by='id');dd[,wt:=mult/.N,by=id]
   nn<-merge(as.data.table(as.data.frame(n)[,setdiff(names(n),c('score','g')),drop=FALSE]),bt,by='id');nn[,wt:=mult]
   ss<-merge(as.data.table(as.data.frame(sf)[,setdiff(names(sf),c('score','g')),drop=FALSE]),bt,by='id')
   empirical(dd,nn,ss,bs)
  },error=function(e){message('Bootstrap ',b,': ',conditionMessage(e));setNames(rep(NA_real_,length(target)),names(target))})
  draws[[b]]<-data.table(Draw=b,Key=names(val),Estimate=as.numeric(val))
  if(b%%50==0){cat('Bootstrap',b,'of',Bboot,'\n');flush.console()}
 }
 boot<-rbindlist(draws);fwrite(boot,file.path(od,sprintf('bootstrap_%03d_%03d.csv',min(brange),max(brange))))
 if(length(brange)<Bboot){
  files<-list.files(od,pattern='^bootstrap_[0-9]+_[0-9]+.csv$',full.names=TRUE)
  files<-files[basename(files)!='bootstrap_001_399.csv']
  boot<-unique(rbindlist(lapply(files,fread)),by=c('Draw','Key'))
 }
 fwrite(boot,file.path(od,'bootstrap_draws.csv'))
 ci<-boot[,.(Lower=quantile(Estimate,.025,na.rm=TRUE),Upper=quantile(Estimate,.975,na.rm=TRUE),Valid=sum(is.finite(Estimate))),by=Key]
 fwrite(ci,file.path(od,'data_intervals.csv'));stopifnot(min(ci$Valid)>=.95*uniqueN(boot$Draw))
}

# Primary parsimonious specification: identical employer output, BM wage posting.
# B>0 cases are disclosed perturbations, not externally calibrated values.
minimal_equilibrium<-function(eta,B=0,N=801){
 ur<-delta/(delta+target['UE']);fac<-exp(eta*support$z)
 lu<-uniroot(function(x)sum(mu*delta/(delta+exp(x)*fac))-ur,log(c(1e-5,100)),tol=1e-11)$root
 emp<-mu*(1-delta/(delta+exp(lu)*fac));emp<-emp/sum(emp)
 le<-uniroot(function(x){k<-exp(x)*fac/delta;sum(emp*delta*((1+k)/k*log1p(k)-1))-target['EE']},log(c(1e-5,100)),tol=1e-11)$root
 list(lu=lu,le=le,eta=eta,B=B)
}
minimal_fit<-function(common=FALSE,B=0,N=401,identify='Sorting'){
 build<-function(eta,logA=0){p<-minimal_equilibrium(eta,B);equilibrium(c(p$lu,p$le,eta,logA,log(B)),FALSE,N=1601)}
 fun<-function(eta)modelmom(build(eta),N)[identify]-target[identify]
 eta<-if(common)0 else uniroot(fun,c(-.5,1),tol=1e-8)$root
 aa<-uniroot(function(logA)modelmom(build(eta,logA),N)['Portability']-target['Portability'],log(c(.001,100)),tol=1e-8)$root
 e<-build(eta,aa);m<-modelmom(e,N,TRUE)
 # Money scale matches the unconditional observed real wage median, conditional on the observation design.
 wagecdf<-function(w){z<-numeric(nrow(d));q0<-approx(e$mixG,e$q,d$v0)$y
  for(g in 1:5){ix<-which(d$g==g);q1<-approx(e$tt[[g]]$w,e$q,w,rule=2)$y
   f<-if(w<min(e$tt[[g]]$w))rep(0,length(ix))else if(w>=max(e$tt[[g]]$w))m$panel[ix,'employment']else as.numeric(transition(q1,d$horizon[ix],q0[ix],e$lu[g],e$le[g]))
   z[ix]<-f/m$panel[ix,'employment']};weighted.mean(z,d$wt)}
 modelmedian<-uniroot(function(w)wagecdf(w)-.5,range(unlist(lapply(e$tt,function(t)t$w))),tol=1e-9)$root
 money<-target['Median']/modelmedian
 list(e=e,m=m$m,pred=m,money=money,modelmedian=modelmedian,v=c(log(e$lu[3]/exp(eta*support$z[3])),log(e$le[3]/exp(eta*support$z[3])),eta,aa),B=B,common=common)
}
if(!isTRUE(getOption('friction.library_only',FALSE))&&getOption('friction.stage','all')%in%c('all','minimal')){
 simple<-list()
 for(nm in c('M1','M2')){
  z<-minimal_fit(nm=='M1',0,401);simple[[nm]]<-z;saveRDS(z,file.path(od,paste0(nm,'_minimal.rds')))
  cat(nm,'minimal parameters',z$v,'\n');print(z$m);flush.console()
 }
 saveRDS(simple,file.path(od,'minimal_fits.rds'))
 sens<-list()
 for(B in c(.1,.3)){
  z<-tryCatch(minimal_fit(FALSE,B,401),error=function(e)list(Error=conditionMessage(e)))
  sens[[as.character(B)]]<-z;cat('Productivity dispersion sensitivity',B,if(is.null(z$Error))'complete'else z$Error,'\n');flush.console()
 }
 saveRDS(sens,file.path(od,'dispersion_sensitivity.rds'))
}

if(!isTRUE(getOption('friction.library_only',FALSE))&&getOption('friction.stage','all')%in%c('all','final')){
 fits<-readRDS(file.path(od,'minimal_fits.rds'))
 fine<-minimal_fit(FALSE,0,801);drift<-max(abs(fine$m-fits$M2$m));fits$M2<-fine
 mobility<-minimal_fit(FALSE,0,801,identify='EEGradient');saveRDS(mobility,file.path(od,'mobility_identified.rds'))
 # Destination sensitivity to the continuum's no-return/source-employer approximation.
 one<-n[id%in%history[Employers==1,id]];keep<-match(one$id,n$id)
 datafit<-reg('logs',one);modelbeta<-slope(fine$pred$new[keep,'logs'],proj(one))
 se1<-fixest::se(datafit)['score'];bb<-coef(datafit)['score']
 fwrite(data.table(Workers=nrow(one),Data=bb,Model=modelbeta,Lower=bb-1.96*se1,Upper=bb+1.96*se1,Inference='Worker-clustered, conditional on earnings scores'),file.path(od,'single_source_sensitivity.csv'))
 # Independent checks: Bellman equations, flow identity, firm deviations, and transition ODE.
 checks<-list()
 for(nm in names(fits)){
  e<-fits[[nm]]$e;q<-e$q
  for(g in 1:5){t<-e$tt[[g]];arrival<-t$u*e$lu[g]+e$le[g]*(1-t$u)*t$G
   profit<-t$margin*t$n
   bell<-rho*t$V-t$w-delta*(t$U-t$V)-e$le[g]*t$J
   checks[[paste(nm,g)]]<-data.table(Model=nm,Type=g,MassError=abs(trap(q,t$n)-(1-t$u)),FlowError=max(abs(arrival-t$D*t$n)),BellmanError=max(abs(bell)),ReservationError=abs(t$w[1]-home-(e$lu[g]-e$le[g])*t$J[1]),GlobalProfitRange=diff(range(profit)),MinWage=min(t$w),MinWageSlope=min(diff(t$w)))
  }
 }
 ck<-rbindlist(checks);fwrite(ck,file.path(od,'equilibrium_checks.csv'))
 stopifnot(max(ck$MassError)<1e-4,max(ck$FlowError)<1e-8,max(ck$BellmanError)<1e-3,max(ck$GlobalProfitRange)<1e-7,min(ck$MinWage)>0,min(ck$MinWageSlope)>0)
 ode_errors<-c()
 for(g in c(1,3,5))for(qq in c(.2,.7)){
  lu<-fine$e$lu[g];le<-fine$e$le[g];q0<-.4;T<-2.3;D<-delta+le*(1-qq)
  rhs<-function(t,y,p)list(c(delta*(1-y[1])-lu*y[1],lu*qq*y[1]-D*y[2]))
  zz<-deSolve::ode(c(U=0,F=as.numeric(q0<=qq)),c(0,T),rhs,NULL,rtol=1e-11,atol=1e-12)
  ode_errors<-c(ode_errors,abs(tail(zz[,'F'],1)-transition(qq,T,q0,lu,le)))
 }
 stopifnot(max(ode_errors)<1e-8,drift<1e-3)
 # Local identification in raw log-rate / gradient / log-productivity coordinates.
 vv<-fine$v;keys<-c('UE','EE','Sorting','Portability')
 getm<-function(v)modelmom(equilibrium(c(v,log(0)),FALSE,1601),401)[keys]
 J<-sapply(seq_along(vv),function(j){vp<-vm<-vv;vp[j]<-vp[j]+.0001;vm[j]<-vm[j]-.0001;(getm(vp)-getm(vm))/.0002})
 dimnames(J)<-list(keys,c('log_lambda_U','log_lambda_E','eta','log_A'))
 s<-svd(J/ scales[keys])$d;fwrite(as.data.table(J,keep.rownames='Moment'),file.path(od,'identification_jacobian.csv'))
 ci<-fread(file.path(od,'data_intervals.csv'));tabs<-list()
 for(nm in names(fits)){
  z<-fits[[nm]];tab<-merge(data.table(Key=names(z$m),Model=as.numeric(z$m)),data.table(Key=names(target),Data=as.numeric(target)),by='Key')
  tab<-merge(tab,ci,by='Key');tab[,Specification:=nm]
  tab[,Role:=ifelse(Key%in%c('UE','EE','Portability')|(nm=='M2'&Key=='Sorting'),'Targeted','Untargeted')]
  tab[,InsideCI:=ifelse(Role=='Untargeted',ifelse(Model>=Lower&Model<=Upper,'Yes','No'),'')];tabs[[nm]]<-tab
 }
 fwrite(rbindlist(tabs),file.path(od,'comparison.csv'))
 pars<-data.table(Parameter=c('Annual discount rate','Nonemployment payoff','Unemployed offer baseline','Employed offer baseline','Offer-access gradient','Worker productivity span','Separation rate','Common employer productivity','Workers per unit firm mass'),
  Value=c(rho,home,exp(fine$v[1]),exp(fine$v[2]),fine$e$eta,max(fine$e$a)*fine$money,delta,fine$money,fine$e$M),
  Input=c(.95,0,target['UE'],target['EE'],target['Sorting'],target['Portability'],target['EU'],target['Median'],target['LargeShare']),
  Role=c('Borrowed convention','Borrowed convention',rep('Jointly calibrated',4),rep('Data anchor',3)))
 fwrite(pars,file.path(od,'parameters.csv'))
 # Counterfactual removes the access gradient, holding all remaining primitives fixed.
 v0<-fine$v;v0[3]<-0;ec<-equilibrium(c(v0,log(0)),FALSE,1601);ec$M<-fine$e$M
 ec$size<-ec$M*Reduce('+',Map(function(t,m)m*t$n,ec$tt,mu));ec$cut<-if(max(ec$size)<100)1 else if(min(ec$size)>=100)0 else approx(ec$size,ec$q,100)$y
 cf<-function(e){gg<-vapply(e$tt,function(t)1-approx(e$q,t$G,e$cut)$y,0.);u<-vapply(e$tt,function(t)t$u,0.);k<-e$le/delta
  c(UE=sum(mu*u*e$lu)/sum(mu*u),EE=sum(e$emp*delta*((1+k)/k*log1p(k)-1)),Unemployment=sum(mu*u),LargeShare=sum(e$emp*gg),LargeGap=tail(gg,1)-gg[1])}
 fwrite(rbind(cbind(data.table(Case='Calibrated'),as.data.table(as.list(cf(fine$e)))),cbind(data.table(Case='Equal access, no refit'),as.data.table(as.list(cf(ec))))),file.path(od,'counterfactual.csv'))
 profile<-d[,.(Workers=uniqueN(id),DataLarge=weighted.mean(large,wt)),by=g][order(g)]
 profile[,ModelLarge:=vapply(1:5,function(j)weighted.mean(fine$pred$panel[d$g==j,'large'],d$wt[d$g==j]),0.)]
 profile[,`:=`(MeanScore=support$z,OfferU=fine$e$lu,OfferE=fine$e$le)]
 fwrite(profile,file.path(od,'type_profile.csv'))
 saveRDS(fits,file.path(od,'final_fits.rds'))
 mf<-list(timestamp=as.character(Sys.time()),seed=seed,bootstrap=399,worker_bootstrap='Re-estimates preperiod earnings effects; uncertainty in data moments, not structural parameters',
  code_sha256=digest(file='friction_model.R',algo='sha256'),inputs=lapply(c('Paper.tex','data/derived/worker_effect_analysis.rds','data/derived/model_spells.rds','references/moscarini_postel_vinay_2015_author.pdf'),function(p)list(path=p,sha256=digest(file=p,algo='sha256'))),
  R=R.version.string,packages=as.list(sapply(c('data.table','fixest','deSolve','jsonlite','digest'),function(p)as.character(packageVersion(p)))),
  grid_moment_drift=drift,transition_ode_error=max(ode_errors),jacobian_rank=sum(s>max(s)*1e-6),scaled_jacobian_condition=max(s)/min(s),
  maintained_assumptions=c('Five earnings-score types with data-anchored relative productivity support','Additive production','Common firm wage ranking; homogeneous-employer limit of positively dispersed employer productivity','Firm-observed worker type and type-specific posted wages','Common type gradient across employment states','Exogenous common destruction','No employer returns in a continuum','Rank-based initialization from preperiod workplace size'))
 write_json(mf,file.path(od,'manifest.json'),auto_unbox=TRUE,pretty=TRUE)
 print(pars);print(rbindlist(tabs));cat('Mobility-identified eta',mobility$e$eta,'sorting',mobility$m['Sorting'],'destination',mobility$m['Destination'],'\n')
}
