# Run from the project root: Rscript m1.R
# M1 equilibrium verification and focused wage/persistence/flow calibration.
library(data.table)
library(deSolve)
started <- Sys.time()
complementarity_only <- isTRUE(getOption('m1.complementarity_only', FALSE))
minimal_only <- isTRUE(getOption('m1.minimal_only', FALSE)) || complementarity_only
literature_floor <- isTRUE(getOption('m1.literature_floor', FALSE))
literature_only <- isTRUE(getOption('m1.literature_only', FALSE)) || literature_floor
redesign_only <- isTRUE(getOption('m1.redesign_only', FALSE)) || literature_only
library_only <- isTRUE(getOption('m1.library_only', FALSE)) || minimal_only || redesign_only
validation_only <- isTRUE(getOption('m1.validation_only', FALSE))
final_only <- isTRUE(getOption('m1.final_only', FALSE))
compact_only <- isTRUE(getOption('m1.compact_only', FALSE)) || final_only
audit_only <- isTRUE(getOption('m1.audit_only', FALSE)) || compact_only
policy_only <- isTRUE(getOption('m1.policy_only', FALSE)) || audit_only || validation_only || library_only
out <- 'output/m1'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
inputs <- c('data/derived/model_spells.rds','data/derived/stylizedfact_analysis.rds')
sp <- readRDS(inputs[1]); panel <- readRDS(inputs[2])$panel
rates <- function(x) c(UE=x[event=='UE',.N]/(x[state=='U',sum(weeks)]/52),
 EU=x[event=='EU',.N]/(x[state=='E',sum(weeks)]/52),
 EE=x[event=='EE',.N]/(x[state=='E',sum(weeks)]/52))
rt <- rates(sp[split=='Training']); rv <- rates(sp[split!='Training'])
trids <- unique(sp[split=='Training',id])
ps <- panel[id %in% trids]
size_target <- ps[,mean(large),by=id][,mean(V1)]
targets <- data.table(Moment=names(rt),Training=as.numeric(rt),Validation=as.numeric(rv))
if(!library_only){
 fwrite(targets,file.path(out,'flow_targets.csv'))
 fwrite(sp[,.(Spells=.N,Workers=uniqueN(id),ExposureYears=sum(weeks)/52),by=.(split,state)],file.path(out,'sample_counts.csv'))
}
# Existing panel wages are hourly 2018 dollars. These are validation inputs for
# subsequent joint wage calibration, not interpreted as structural ability.
wt <- ps[is.finite(logw),.(Rows=.N,Workers=uniqueN(id),P10=quantile(exp(logw),.1),
 Median=median(exp(logw)),P90=quantile(exp(logw),.9),SDlog=sd(logw))]
if(!library_only)fwrite(wt,file.path(out,'wage_targets.csv'))
af <- ps[is.finite(A)&is.finite(Q),.(A=A[1],Q=Q[1]),by=id]
if(!library_only)fwrite(data.table(Workers=nrow(af),Correlation=cor(af$A,af$Q),
 Slope=coef(lm(Q~A,af))[2]),file.path(out,'proxy_diagnostic.csv'))
trap <- function(q,x) sum(diff(q)*(head(x,-1)+tail(x,-1))/2)
cumtrap <- function(q,x) c(0,cumsum(diff(q)*(head(x,-1)+tail(x,-1))/2))
pa <- list(lu=unname(rt['UE']),le=NA_real_,delta=unname(rt['EU']),rho=.04,
 b=.2,p0=4,B=1,a=c(0,1),mu=c(.5,.5),eps=0,kU=1,kE=1,M=1)
kk <- uniroot(function(k)pa$delta*((1+k)/k*log1p(k)-1)-rt['EE'],c(1e-5,100))$root
pa$le <- kk*pa$delta

firm_output <- function(p,q){
 if(identical(p$firm_family,'MPV2016'))p$p0*(1-q*(1-10^(-2.5)))^(-1/2.5) else p$p0+p$B*q
}
firm_slope <- function(p,q){
 if(identical(p$firm_family,'MPV2016'))p$p0*(1-10^(-2.5))/2.5*(1-q*(1-10^(-2.5)))^(-1/2.5-1) else p$B
}
analytic <- function(p,a,q){
 if(identical(p$firm_family,'MPV2016')){
  stopifnot(p$lu==p$le)
  d<-function(z)p$delta+p$le*(1-z)
  m<-d(q)^2*((a+p$p0-p$b)/d(0)^2+vapply(q,function(x)
   if(x==0)0 else integrate(function(z)firm_slope(p,z)/d(z)^2,0,x,rel.tol=1e-8)$value,0.))
  return(list(m=m,w=a+firm_output(p,q)-m,m0=a+p$p0-p$b,derivative=(d(0)/d(1))^2))
 }
 d <- function(z)p$delta+p$le*(1-z)
 im <- integrate(function(z)(1-z)*2*p$le*d(z)/(d(0)^2*(p$rho+d(z))),0,1)$value
 ip <- integrate(function(z)(1-z)*2*p$le*p$B*z/(d(0)*(p$rho+d(z))),0,1)$value
 m0 <- (a+p$p0-p$b-(p$lu-p$le)*ip)/(1+(p$lu-p$le)*im)
 m <- m0*d(q)^2/d(0)^2+p$B*d(q)*q/d(0)
 list(m=m,w=a+p$p0+p$B*q-m,m0=m0,derivative=(d(0)/d(1))^2*(1+(p$lu-p$le)*im))
}
solve_type <- function(p,a,N=401L,check=TRUE){
 thetaU <- if(is.null(p$thetaU))p$eps*p$kU else p$thetaU
 thetaE <- if(is.null(p$thetaE))p$eps*p$kE else p$thetaE
 q <- seq(0,1,length.out=N)
 if(analytic(p,a,c(0,1))$m0<=0)stop('M0 endpoint outside all-active class')
 rhs <- function(q,y,unused){
  m<-y[1];J<-y[2];h<-p$le+thetaE*J;d<-p$delta+h*(1-q)
  den<-d-thetaE*m*(1-q)^2/(p$rho+d)
  if(!is.finite(den)||den<=0||h<=0)stop('Nonregular branch')
  wp<-2*m*h/den
  list(c(firm_slope(p,q)-wp,-(1-q)*wp/(p$rho+d)))
 }
 shoot <- function(t,full=FALSE){
  sol<-suppressWarnings(ode(c(m=t,J=0),rev(q),rhs,NULL,rtol=2e-9,atol=2e-10))
  if(nrow(sol)!=N)stop('Incomplete integration')
  z<-sol[N,];res<-z['m']-(a+p$p0-p$b)+(p$lu-p$le)*z['J']+(thetaU-thetaE)*z['J']^2/2
  if(full)return(list(sol=sol[N:1,],res=unname(res)))
  unname(res)
 }
 t0<-tail(analytic(modifyList(p,list(eps=0)),a,q)$m,1)
 # Search only valid shooting branches; reject singular solutions.
 lo<-0; flo<-shoot(lo);hi<-max(t0,1e-5);fhi<-tryCatch(shoot(hi),error=function(e)NA_real_)
 if(is.na(fhi)||flo*fhi>0){
  left<-0;right<-hi;bad<-Inf;found<-FALSE
  for(it in 1:70){
   ft<-tryCatch(shoot(right),error=function(e)NA_real_)
   if(is.finite(ft)&&flo*ft<=0){lo<-left;hi<-right;found<-TRUE;break}
   if(is.finite(ft)){left<-right;flo<-ft}else bad<-right
   right<-if(is.finite(bad))(left+bad)/2 else right*2
  }
  if(!found)stop('No regular shooting bracket')
 }
 root<-uniroot(shoot,c(lo,hi),tol=1e-10)$root
 zz<-shoot(root,TRUE);m<-zz$sol[,'m'];J<-zz$sol[,'J']
 h<-p$le+thetaE*J;d<-p$delta+h*(1-q)
 den<-d-thetaE*m*(1-q)^2/(p$rho+d)
 if(min(m)<=0||min(J)< -1e-8||min(den)<=0)stop('Outside all-active regular class')
 w<-a+firm_output(p,q)-m;wp<-2*m*h/den;vp<-wp/(p$rho+d)
 hu<-p$lu+thetaU*J[1];u<-p$delta/(p$delta+hu)
 H<-u*hu*exp(cumtrap(q,h/d));n<-H/d
 U<-(p$b+p$lu*J[1]+thetaU*J[1]^2/2)/p$rho
 V<-U+cumtrap(q,vp)
 step<-1e-5*max(1,root)
 derivative<-if(check)(shoot(root+step)-shoot(root-step))/(2*step)else NA_real_
 list(q=q,m=m,J=J,h=h,d=d,den=den,w=w,wp=wp,vp=vp,hu=hu,u=u,n=n,U=U,V=V,
 residual=zz$res,derivative=derivative,root=root)
}
type_parameters <- function(p,a){
 if(!is.null(p$complementarity))p$B<-p$B*(1+p$complementarity*a/p$p0)
 p
}
solve_eq <- function(p,N=401L,check=TRUE) list(p=p,t=lapply(p$a,function(a)
 solve_type(type_parameters(p,a),a,N,check)))
metrics <- function(e,scale=FALSE){
 p<-e$p;q<-e$t[[1]]$q
 size<-p$M*Reduce('+',Map(function(t,mu)mu*t$n,e$t,p$mu))
 surv<-function(t,q0){h<-p$delta*exp(cumtrap(q,t$h/t$d));(1-q0)*approx(q,h,xout=q0)$y/p$delta}
 if(scale){
  emp<-p$mu*vapply(e$t,function(t)1-t$u,0.)
  cut<-uniroot(function(x)sum(emp*vapply(e$t,surv,0.,q0=x))/sum(emp)-size_target,c(0,1))$root
  factor<-100/approx(q,size,xout=cut)$y
  p$M<-p$M*factor;e$p$M<-p$M
  size<-size*factor
 }
 cut<-if(min(size)>=100)0 else if(max(size)<100)1 else approx(size,q,xout=100)$y
 lg<-vapply(e$t,surv,0.,q0=cut);u<-vapply(e$t,function(t)t$u,0.)
 ee<-vapply(e$t,function(t)trap(q,t$n*t$h*(1-q))/(1-t$u),0.)
 emp<-p$mu*(1-u);UE<-sum(p$mu*u*vapply(e$t,function(t)t$hu,0.))/sum(p$mu*u)
 # Employed wage moments in normalized output units.
 meanw<-sum(p$mu*vapply(e$t,function(t)trap(q,t$n*t$w),0.))/sum(emp)
 positive_wages<-all(vapply(e$t,function(t)min(t$w)>0,TRUE))
 ml<-if(positive_wages)sum(p$mu*vapply(e$t,function(t)trap(q,t$n*log(t$w)),0.))/sum(emp)else NA_real_
 vl<-if(positive_wages)sum(p$mu*vapply(e$t,function(t)trap(q,t$n*log(t$w)^2),0.))/sum(emp)-ml^2 else NA_real_
 welfare<-sum(p$mu*vapply(e$t,function(t)t$u*t$U+trap(q,t$n*t$V),0.))
 list(e=e,row=data.table(epsilon=p$eps,UE=UE,EE=sum(emp*ee)/sum(emp),U=sum(p$mu*u),
  LargeLow=lg[1],LargeHigh=tail(lg,1),SizeGap=tail(lg,1)-lg[1],EEGap=tail(ee,1)-ee[1],
  MeanWage=meanw,SDlog=sqrt(max(0,vl)),Welfare=welfare,M=p$M,SizeCut=cut))
}
verify <- function(e){
 p<-e$p;q<-e$t[[1]]$q
 rbindlist(lapply(seq_along(e$t),function(j){t<-e$t[[j]]
  inflow<-t$u*t$hu+cumtrap(q,t$h*t$n)
  pt<-type_parameters(p,p$a[j])
  gain<-max(vapply(seq(1,length(q),length.out=51),function(i){i<-round(i);max(0,(p$a[j]+firm_output(pt,q[i])-t$w)*t$n)-t$m[i]*t$n[i]},0.))
  thetaE<-if(is.null(p$thetaE))p$eps*p$kE else p$thetaE
  bell<-p$rho*t$V-t$w-p$delta*(t$U-t$V)-p$le*t$J-thetaE*t$J^2/2
  data.table(Type=j,Boundary=abs(t$residual),ShootingDerivative=t$derivative,
   Denominator=min(t$den),Mass=abs(trap(q,t$n)-(1-t$u)),Flow=max(abs(inflow-t$d*t$n)),
   Bellman=max(abs(bell)),ProfitGain=max(0,gain),MinSizeSlope=min(diff(t$n)),
   IntegralJ=max(abs(t$J-(tail(cumtrap(q,(1-q)*t$vp),1)-cumtrap(q,(1-q)*t$vp)))))
 }))
}
if(!policy_only){
base<-metrics(solve_eq(pa),TRUE);pa$M<-base$e$p$M;base<-metrics(solve_eq(pa))
basecheck<-rbindlist(lapply(1:2,function(j){t<-base$e$t[[j]];an<-analytic(pa,pa$a[j],t$q)
 data.table(Type=j,WageError=max(abs(t$w-an$w)),DerivativeNumeric=t$derivative,DerivativeAnalytic=an$derivative)}))
stopifnot(max(basecheck$WageError)<1e-6,max(abs(basecheck$DerivativeNumeric-basecheck$DerivativeAnalytic))<1e-3)
fwrite(basecheck,file.path(out,'m0_reproduction.csv'))
epsgrid<-c(0,1e-6,1e-5,1e-4,.001,.003,.01,.03,.1,.3)
continuation<-list();checks<-list();eqs<-list()
for(ep in epsgrid){
 cat('Continuation epsilon',ep,'\n')
 e<-tryCatch(solve_eq(modifyList(pa,list(eps=ep))),error=function(e)e)
 if(inherits(e,'error')){continuation[[length(continuation)+1]]<-data.table(epsilon=ep,Status=conditionMessage(e));break}
 z<-metrics(e)$row;z[,`:=`(Status='Regular',MaxWageChange=max(abs(e$t[[1]]$w-base$e$t[[1]]$w)),
  MinValueSlopeGap=min(e$t[[2]]$vp-e$t[[1]]$vp),MinJGapInterior=min(head(e$t[[2]]$J-e$t[[1]]$J,-1)),
  MinContactGapInterior=min(head(e$t[[2]]$h-e$t[[1]]$h,-1)))]
 continuation[[length(continuation)+1]]<-z;v<-verify(e);v[,epsilon:=ep];checks[[length(checks)+1]]<-v;eqs[[as.character(ep)]]<-e
}
continuation<-rbindlist(continuation,fill=TRUE);checks<-rbindlist(checks)
fwrite(continuation,file.path(out,'continuation.csv'));fwrite(checks,file.path(out,'equilibrium_checks.csv'))
stopifnot(min(checks$Denominator)>0,min(checks$ShootingDerivative)>0,max(checks$ProfitGain)<1e-5,
 max(checks$Mass)<1e-4,max(checks$Flow)<1e-4,max(checks$Bellman)<1e-3)
# Preliminary conditional mobility fits. Contact floors are assumptions, NOT
# published measurements. kU=kE=1; production/type scales remain illustrative.
# Fit epsilon and unemployed floor, holding employed floor fixed. No sorting target.
profiles<-list();fits<-list()
for(fr in c(.5,.75,1)){
 pp<-modifyList(pa,list(le=pa$le*fr,rho=.05))
 objective<-function(v,ret=FALSE){
  pp$lu<-exp(v[1]);pp$eps<-exp(v[2])
  if(pp$lu<pp$le||pp$lu>rt['UE']||pp$eps>1)return(if(ret)NULL else 1e5+sum(v^2))
  e<-tryCatch(solve_eq(pp,N=151L),error=function(e)NULL)
  if(is.null(e))return(if(ret)NULL else 1e5+sum(v^2))
  z<-metrics(e)$row
  if(ret)return(e)
  sum((log(c(z$UE,z$EE)/rt[c('UE','EE')]))^2)
 }
 opt<-optim(log(c(pa$lu*.8,.01)),objective,method='Nelder-Mead',control=list(maxit=160,reltol=1e-9))
 e<-objective(opt$par,TRUE)
 if(is.null(e)){profiles[[length(profiles)+1]]<-data.table(FloorFraction=fr,Status='No regular fit');next}
 e<-solve_eq(e$p,N=801L);fit<-metrics(e,TRUE);e<-fit$e
 stopifnot(abs(sum(e$p$mu*vapply(e$t,function(t)1-t$u,0.)*c(fit$row$LargeLow,fit$row$LargeHigh))/sum(e$p$mu*vapply(e$t,function(t)1-t$u,0.))-size_target)<1e-4)
 cf<-metrics(solve_eq(modifyList(e$p,list(eps=0)),N=801L))
 z<-fit$row;z[,`:=`(FloorFraction=fr,UnsolicitedU=e$p$lu,UnsolicitedE=e$p$le,
  Objective=objective(opt$par),Convergence=opt$convergence,Status='Conditional pilot',
  CFSizeGap=cf$row$SizeGap,CFUE=cf$row$UE,CFEE=cf$row$EE,CFWelfare=cf$row$Welfare)]
 profiles[[length(profiles)+1]]<-z;fits[[as.character(fr)]]<-list(fit=e,cf=cf$e)
 cat('Conditional fit',fr,'epsilon',e$p$eps,'size gap',z$SizeGap,'\n')
}
profiles<-rbindlist(profiles,fill=TRUE);fwrite(profiles,file.path(out,'mobility_profiles.csv'))
fitchecks<-rbindlist(lapply(names(fits),function(nm){z<-verify(fits[[nm]]$fit);z[,Profile:=nm];z}))
fwrite(fitchecks,file.path(out,'fit_checks.csv'))
stopifnot(max(fitchecks$Mass)<1e-4,max(fitchecks$Bellman)<1e-3,max(fitchecks$ProfitGain)<1e-5)
# Independent discretized continuous-rank transition system. Retain full rank
# states: endogenous effort invalidates M0's three-state aggregation.
persistence<-function(e,N=180L,T=8){
 p<-e$p;q<-(seq_len(N)-.5)/N
 ns<-lapply(e$t,function(t)approx(t$q,t$n,xout=q)$y)
 size<-p$M*Reduce('+',Map(function(n,mu)n*mu,ns,p$mu));large<-size>=100
 sums<-matrix(0,2,2,dimnames=list(c('Small','Large'),c('Num','Den')))
 for(j in seq_along(e$t)){
  t<-e$t[[j]];h<-approx(t$q,t$h,xout=q)$y
  Q<-matrix(0,N+1,N+1);Q[1,-1]<-t$hu/N;Q[-1,1]<-p$delta
  for(i in seq_len(N))if(i<N)Q[i+1,(i+2):(N+1)]<-h[i]/N
  diag(Q)<- -rowSums(Q);rate<-max(-diag(Q));R<-diag(N+1)+Q/rate
  # Backward semigroup applied to terminal E and L indicators.
  x<-cbind(c(0,as.numeric(large)),c(0,rep(1,N)));acc<-dpois(0,rate*T)*x
  for(k in seq_len(qpois(1-1e-13,rate*T))){x<-R%*%x;acc<-acc+dpois(k,rate*T)*x}
  same<-exp(-(p$delta+h*(1-q))*T)
  for(st in 1:2){take<-large==(st==2);mass<-p$mu[j]*ns[[j]][take]/N
   sums[st,1]<-sums[st,1]+sum(mass*(acc[-1,1][take]-as.numeric(large[take])*same[take]))
   sums[st,2]<-sums[st,2]+sum(mass*(acc[-1,2][take]-same[take]))}
 }
 sums[2,1]/sums[2,2]-sums[1,1]/sums[1,2]
}
pers<-rbindlist(lapply(names(fits),function(nm)rbindlist(lapply(c(180L,360L,720L),function(N){
 f<-fits[[nm]];data.table(Profile=nm,Grid=N,M1=persistence(f$fit,N),M0=persistence(f$cf,N))}))))
fwrite(pers,file.path(out,'persistence.csv'))
stopifnot(all(is.finite(pers$M1)),all(is.finite(pers$M0)))
# Independent exact-event simulation of continuous ranks, solely to verify the
# persistence calculation. Not used in fitting. Reset seed for each profile.
mc_persistence<-function(e,seed,N=300000L,T=8){
 set.seed(seed);p<-e$p;emp<-p$mu*vapply(e$t,function(t)1-t$u,0.)
 j<-sample(seq_along(e$t),N,TRUE,prob=emp);q<-numeric(N)
 for(k in seq_along(e$t)){
  t<-e$t[[k]];G<-1-(1-t$q)*exp(cumtrap(t$q,t$h/t$d));ii<-which(j==k)
  q[ii]<-approx(G,t$q,xout=runif(length(ii)),rule=2)$y
 }
 originlog<-numeric(N)
 for(k in seq_along(e$t)){ii<-which(j==k);t<-e$t[[k]];originlog[ii]<-log(approx(t$q,t$w,xout=q[ii],rule=2)$y)}
 cut<-metrics(e)$row$SizeCut;origin<-q>=cut;state<-rep(TRUE,N);same<-rep(TRUE,N);tt<-numeric(N)
 repeat{
  ii<-which(tt<T);if(!length(ii))break
  hazard<-numeric(length(ii));h<-numeric(length(ii))
  for(k in seq_along(e$t)){take<-which(j[ii]==k);t<-e$t[[k]];h[take]<-approx(t$q,t$h,xout=q[ii[take]],rule=2)$y
   hazard[take]<-ifelse(state[ii[take]],p$delta+h[take]*(1-q[ii[take]]),t$hu)}
  dt<-rexp(length(ii),hazard);jump<-tt[ii]+dt<T;tt[ii[!jump]]<-T
  old<-ii[jump];hh<-h[jump];hz<-hazard[jump];tt[old]<-tt[old]+dt[jump]
  if(!length(old))next
  eu<-state[old]&runif(length(old))<p$delta/hz
  ee<-state[old]&!eu;ue<-!state[old]
  same[old]<-FALSE;state[old[eu]]<-FALSE;q[old[eu]]<-0
  q[old[ee]]<-q[old[ee]]+runif(sum(ee))*(1-q[old[ee]])
  state[old[ue]]<-TRUE;q[old[ue]]<-runif(sum(ue))
 }
 take<-state&!same;n1<-sum(take&origin);n0<-sum(take&!origin)
 p1<-mean(q[take&origin]>=cut);p0<-mean(q[take&!origin]>=cut)
 destlog<-numeric(N)
 for(k in seq_along(e$t)){ii<-which(j==k&state);t<-e$t[[k]];destlog[ii]<-log(approx(t$q,t$w,xout=q[ii],rule=2)$y)}
 x<-as.numeric(scale(originlog[state]));y<-as.numeric(scale(destlog[state]));r<-cor(x,y)
 rse<-sd(x*y-r*(x^2+y^2)/2)/sqrt(length(x))
 data.table(Paths=N,Seed=seed,Simulation=p1-p0,MCSE=sqrt(p1*(1-p1)/n1+p0*(1-p0)/n0),
  WageCorrelation=r,WageCorrelationSE=rse)
}
mc<-rbindlist(lapply(seq_along(fits),function(i){nm<-names(fits)[i];z<-mc_persistence(fits[[i]]$fit,20261026L+i)
 z[,`:=`(Profile=nm,GridResult=pers[Profile==nm&Grid==720,M1])];z[,Z:=(Simulation-GridResult)/MCSE];z}))
stopifnot(max(abs(mc$Z))<5)
fwrite(mc,file.path(out,'persistence_simulation_checks.csv'))
# External separation benchmark sensitivity (0.03 per month = 0.36 per year),
# and common payoff/search-cost-ratio sensitivities. Hold other primitives fixed.
ss<-list('Reference'=list(),'External separation'=list(delta=.36),
 'Half relative unemployed search'=list(kU=.5),'Double relative unemployed search'=list(kU=2),
 'Lower common payoff'=list(b=.1),'Higher common payoff'=list(b=.4))
sens<-rbindlist(lapply(names(ss),function(nm){p<-modifyList(modifyList(pa,list(eps=.03,rho=.05)),ss[[nm]])
 e<-tryCatch(solve_eq(p),error=function(e)NULL)
 if(is.null(e))return(data.table(Scenario=nm,Status='Outside solved regular class'))
 z<-metrics(e)$row;z[,`:=`(Scenario=nm,Status='Regular')];z}))
fwrite(sens,file.path(out,'sensitivity.csv'))
# Grid refinement for representative continuation, including global deviations.
refine<-rbindlist(lapply(c(201L,801L,1601L),function(N){e<-solve_eq(modifyList(pa,list(eps=.03)),N);z<-verify(e);z[,Grid:=N];z}))
fwrite(refine,file.path(out,'grid_checks.csv'))
# FOCUSED CALIBRATION: retain additive output and fit productivity dispersions.
# Five equally weighted, equally spaced permanent worker types. p(q)=1+B*q;
# a in [0,A]. Location and money scale are normalizations; A and B are fitted.
wpairs<-copy(ps[is.finite(logw)])
setorder(wpairs,id,week)
wpairs[,`:=`(lagw=shift(logw),lagweek=shift(week)),by=id]
wpairs<-wpairs[(week-lagweek)/52>=1.5&(week-lagweek)/52<=2.5]
earn_target<-cor(wpairs$lagw,wpairs$logw)
horizon<-mean((wpairs$week-wpairs$lagweek)/52)
fwrite(data.table(Pairs=nrow(wpairs),Workers=uniqueN(wpairs$id),Years=horizon,
 LogWageCorrelation=earn_target),file.path(out,'earnings_persistence_target.csv'))

# O(N) application of the full rank generator; no aggregation to size states.
wage_moments<-function(e,N=100L,T=horizon){
 p<-e$p;q<-(seq_len(N)-.5)/N
 terms<-numeric(6);pooled<-list()
 for(j in seq_along(e$t)){
  t<-e$t[[j]];h<-approx(t$q,t$h,xout=q)$y
  lw<-log(approx(t$q,t$w,xout=q)$y);n<-approx(t$q,t$n,xout=q)$y
  weight<-p$mu[j]*n/N
  pooled[[j]]<-data.table(w=exp(lw),weight=weight)
  rate<-max(t$hu,p$delta+max(h))
  gen<-function(f){
   fu<-f[1,];fe<-f[-1,,drop=FALSE]
   tailf<-apply(fe,2,function(x)rev(cumsum(rev(x)))-x)/N
   qe<-p$delta*(matrix(fu,N,ncol(fe),byrow=TRUE)-fe)+h*(tailf-((N-seq_len(N))/N)*fe)
   rbind(t$hu*(colMeans(fe)-fu),qe)
  }
  f<-cbind(c(0,rep(1,N)),c(0,lw),c(0,lw^2));res<-dpois(0,rate*T)*f
  for(k in seq_len(qpois(1-1e-12,rate*T))){f<-f+gen(f)/rate;res<-res+dpois(k,rate*T)*f}
  P<-res[-1,1];Y<-res[-1,2];Y2<-res[-1,3]
  terms<-terms+c(sum(weight*P),sum(weight*lw*P),sum(weight*Y),
   sum(weight*lw^2*P),sum(weight*Y2),sum(weight*lw*Y))
 }
 z<-rbindlist(pooled);z[,weight:=weight/sum(weight)];setorder(z,w)
 quant<-function(probs)approx(cumsum(z$weight),z$w,xout=probs,rule=2)$y
 ml<-sum(z$weight*log(z$w));sdlog<-sqrt(sum(z$weight*(log(z$w)-ml)^2))
 t<-terms/terms[1];corr<-(t[6]-t[2]*t[3])/sqrt((t[4]-t[2]^2)*(t[5]-t[3]^2))
 qu<-quant(c(.1,.5,.9))
 c(P10=qu[1],Median=qu[2],P90=qu[3],SDlog=sdlog,EarningsCorrelation=corr)
}
fit_focused<-function(fr,start=NULL,N=161L,Nmom=100L,maxit=650L){
 p<-modifyList(pa,list(p0=1,b=.05,rho=.05,le=pa$le*fr,M=1,mu=rep(.2,5)))
 decode<-function(v){z<-exp(v);p$a<-seq(0,z[1],length.out=5);p$B<-z[2];p$eps<-z[3];p$lu<-p$le+(rt['UE']-p$le)*plogis(v[4]);p}
 objective<-function(v,ret=FALSE){
  pp<-decode(v)
  if(any(!is.finite(v))||pp$lu<pp$le||pp$lu>rt['UE']||pp$eps>3||pp$eps<1e-9||max(pp$a)>1000||pp$B>100)
   return(if(ret)NULL else 1e6+sum(v^2))
  e<-tryCatch(solve_eq(pp,N,check=FALSE),error=function(e)NULL)
  if(is.null(e))return(if(ret)NULL else 1e6+sum(v^2))
  if(min(vapply(e$t,function(t)t$m[1],0.))<1e-5*pp$p0)return(if(ret)NULL else 1e6+sum(v^2))
  if(ret)return(e)
  m<-wage_moments(e,Nmom);r<-metrics(e)$row
  sum(c(log(r$UE/rt['UE'])/.001,log(r$EE/rt['EE'])/.001,
   (m['SDlog']-wt$SDlog)/.01,(m['EarningsCorrelation']-earn_target)/.01)^2)
 }
 if(is.null(start))start<-c(log(c(6,.5,.04)),qlogis((rt['UE']*.65-p$le)/(rt['UE']-p$le)))
 opt<-optim(start,objective,method='Nelder-Mead',control=list(maxit=maxit,reltol=1e-9))
 e<-objective(opt$par,TRUE)
 if(is.null(e))stop('Focused fit did not find a regular solution')
 list(e=e,par=opt$par,objective=opt$value,convergence=opt$convergence,counts=opt$counts)
}
focused<-list();focused_rows<-list();focused_fit<-list();focused_branch<-list();focused_checks<-list();focused_grids<-list()
for(fr in c(.75,.5,1)){
 cat('Focused calibration contact fraction',fr,'\n');flush.console()
 starts<-list(c(log(c(6,.5,.04)),qlogis((rt['UE']*.65-pa$le*fr)/(rt['UE']-pa$le*fr))),
  c(log(c(6,.02,.04)),qlogis((rt['UE']*.65-pa$le*fr)/(rt['UE']-pa$le*fr))))
 trials<-parallel::mclapply(starts,function(s)fit_focused(fr,start=s,maxit=550L),mc.cores=2L,mc.set.seed=FALSE)
 fit<-trials[[which.min(vapply(trials,function(t)t$objective,0.))]]
 cat('Multistart objectives',vapply(trials,function(t)t$objective,0.),'\n');flush.console()
 # Tighten moment quadrature and refine the selected optimum.
 fit<-fit_focused(fr,start=fit$par,N=321L,Nmom=200L,maxit=600L)
 e<-solve_eq(fit$e$p,1601L);wm<-wage_moments(e,800L)
 money<-unname(wt$Median/wm['Median'])
 p<-e$p;p$a<-p$a*money;p$p0<-p$p0*money;p$B<-p$B*money;p$b<-p$b*money;p$eps<-p$eps/money
 # Exact change of money units; recompute the equilibrium at scaled primitives.
 e<-metrics(solve_eq(p,1601L),TRUE)$e
 cf<-solve_eq(modifyList(e$p,list(eps=0)),1601L)
 nm<-if(fr==.75)'Benchmark' else if(fr==.5)'Lower contacts' else 'Higher contacts'
 focused[[nm]]<-list(fit=e,cf=cf)
 common_start_cf<-sum(e$p$mu*vapply(seq_along(e$t),function(j){t<-e$t[[j]];c<-cf$t[[j]];t$u*c$U+trap(t$q,t$n*c$V)},0.))*e$p$rho
 for(which in c('M1','M0')){
  ee<-if(which=='M1')e else cf;r<-metrics(ee)$row;w<-wage_moments(ee,800L)
  r[,`:=`(Case=nm,Model=which,P10=w['P10'],Median=w['Median'],P90=w['P90'],
   SDlog=w['SDlog'],EarningsCorrelation=w['EarningsCorrelation'],AnnuityWelfare=ee$p$rho*r$Welfare,
   AnnuityAtM1Start=if(which=='M1')ee$p$rho*r$Welfare else common_start_cf)]
  focused_rows[[length(focused_rows)+1]]<-r
  v<-verify(ee);v[,`:=`(Case=nm,Model=which)];focused_checks[[length(focused_checks)+1]]<-v
 }
 focused_fit[[nm]]<-data.table(Case=nm,ContactFraction=fr,WorkerRange=max(e$p$a),WorkerSD=sd(e$p$a)*sqrt(4/5),
  FirmMin=e$p$p0,FirmRange=e$p$B,FirmSD=e$p$B/sqrt(12),b=e$p$b,epsilon=e$p$eps,
  UnsolicitedU=e$p$lu,UnsolicitedE=e$p$le,Objective=fit$objective,Convergence=fit$convergence)
 fwrite(rbindlist(focused_fit),file.path(out,'focused_parameters.csv'))
 fwrite(rbindlist(focused_rows),file.path(out,'focused_results.csv'))
 for(fraction in c(0,.01,.05,.1,.25,.5,.75,1)){
  ep<-solve_eq(modifyList(e$p,list(eps=e$p$eps*fraction)),401L)
  v<-verify(ep);vp<-do.call(cbind,lapply(ep$t,function(t)t$vp))
  J<-do.call(cbind,lapply(ep$t,function(t)head(t$J,-1)))
  slope_gap<-min(vp[,2:5]-vp[,1:4]);j_gap<-min(J[,2:5]-J[,1:4])
  focused_branch[[length(focused_branch)+1]]<-data.table(Case=nm,Fraction=fraction,
   Denominator=min(v$Denominator),BottomMargin=min(vapply(ep$t,function(t)t$m[1],0.)),
   ShootingDerivative=min(v$ShootingDerivative),ValueSlopeGap=slope_gap,GainGap=j_gap,
   ProfitGain=max(v$ProfitGain),SizeGap=metrics(ep)$row$SizeGap)
 }
 for(N in c(200L,400L,800L)){
  mm<-wage_moments(e,N);focused_grids[[length(focused_grids)+1]]<-data.table(Case=nm,Grid=N,t(mm))
 }
 cat('Focused result',nm,'objective',fit$objective,'sigma_a',focused_fit[[nm]]$WorkerSD,'sigma_p',focused_fit[[nm]]$FirmSD,'\n');flush.console()
}
focused_rows<-rbindlist(focused_rows);focused_fit<-rbindlist(focused_fit)
focused_branch<-rbindlist(focused_branch);focused_checks<-rbindlist(focused_checks);focused_grids<-rbindlist(focused_grids)
focused_persistence<-rbindlist(lapply(names(focused),function(nm)rbindlist(lapply(c(360L,720L),function(N){
 f<-focused[[nm]];data.table(Case=nm,Grid=N,M1=persistence(f$fit,N),M0=persistence(f$cf,N))}))))
stopifnot(abs(wage_moments(focused[['Benchmark']]$fit,200L,T=0)['EarningsCorrelation']-1)<1e-10)
earn_mc<-mc_persistence(focused[['Benchmark']]$fit,20261030L,N=500000L,T=horizon)
earn_mc[,ModelCorrelation:=focused_rows[Case=='Benchmark'&Model=='M1',EarningsCorrelation]]
earn_mc[,Z:=(WageCorrelation-ModelCorrelation)/WageCorrelationSE]
stopifnot(abs(earn_mc$Z)<5)
fwrite(earn_mc[,.(Paths,Seed,WageCorrelation,WageCorrelationSE,ModelCorrelation,Z)],file.path(out,'focused_earnings_validation.csv'))
fwrite(focused_rows,file.path(out,'focused_results.csv'));fwrite(focused_fit,file.path(out,'focused_parameters.csv'))
fwrite(focused_branch,file.path(out,'focused_branch.csv'));fwrite(focused_checks,file.path(out,'focused_checks.csv'))
fwrite(focused_grids,file.path(out,'focused_grids.csv'));fwrite(focused_persistence,file.path(out,'focused_persistence.csv'))
stopifnot(min(focused_branch$Denominator)>0,min(focused_branch$BottomMargin)>0,
 min(focused_branch$ShootingDerivative)>0,min(focused_branch$ValueSlopeGap)>0,
 min(focused_branch$GainGap)>0,max(focused_checks$ProfitGain)<1e-4,
 max(focused_checks$Mass)<1e-4,max(focused_checks$Bellman)<1e-3)
saveRDS(focused,file.path(out,'focused_equilibria.rds'))
saveRDS(list(base=base,continuation=eqs,fits=fits,parameters=pa),file.path(out,'equilibria.rds'))
capture.output(sessionInfo(),file=file.path(out,'session_info.txt'))
git<-function(args)tryCatch(suppressWarnings(system2('git',args,stdout=TRUE,stderr=FALSE)),error=function(e)NA_character_)
hashes<-setNames(lapply(c(inputs,'m1.R','m1.rmd','renv.lock'),function(f)if(file.exists(f))digest::digest(file=f,algo='sha256')else NA_character_),c(inputs,'m1.R','m1.rmd','renv.lock'))
jsonlite::write_json(list(timestamp=as.character(Sys.time()),runtime_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),
 inputs_and_code_sha256=hashes,git_commit=git('rev-parse HEAD'),git_dirty=length(git('status --porcelain'))>0,
 seeds=c(20261026L+seq_along(fits),20261030L),randomness='Only independent persistence validation; fitting and reported semigroup predictions deterministic',packages=sapply(c('data.table','deSolve','digest','jsonlite'),function(x)as.character(packageVersion(x))),
 parameters=pa,training_rates=rt,validation_rates=rv,calibration_status='Focused five-type wage dispersion, earnings persistence and flow calibration with contact benchmark and two sensitivities'),
 file.path(out,'run_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
cat('M1 verification and conditional calibration complete.\n')

} # original calibration; policy-only mode reuses its saved primitives

# Isolated employed-search cost experiment. No parameter is re-estimated here.
# Rscript -e 'options(m1.policy_only=TRUE); source("m1.R")'
if((policy_only && !audit_only && !validation_only && !library_only) || isTRUE(getOption('m1.run_policy',FALSE))){
 pilot <- readRDS(file.path(out,'equilibria.rds'))$fits
 calibrated <- readRDS(file.path(out,'focused_equilibria.rds'))
 references <- list('Pilot 50'=pilot[['0.5']]$fit,'Pilot 75'=pilot[['0.75']]$fit,
  'Calibrated 50'=calibrated[['Lower contacts']]$fit,'Calibrated 75'=calibrated[['Benchmark']]$fit)
 multipliers <- c(Baseline=1,Cheaper25=.75,Cheaper50=.5,Costlier25=1.25,NoEmployed=Inf,M0=Inf)
 policy_results<-list();policy_checks<-list();policy_effort<-list();policy_status<-list();policy_eq<-list()
 for(case in names(references)){
  reference<-references[[case]];pp<-reference$p
  pp$thetaU<-pp$eps*pp$kU;pp$thetaE<-pp$eps*pp$kE
  baseline<-solve_eq(pp,3201L);br<-metrics(baseline)$row
  # Equal parameters must reproduce the stored common-epsilon solution.
  equal_error<-max(vapply(seq_along(reference$t),function(j)
   max(abs(approx(baseline$t[[j]]$q,baseline$t[[j]]$w,xout=reference$t[[j]]$q)$y-reference$t[[j]]$w)),0.))
  stopifnot(equal_error<1e-4)
  for(scenario in names(multipliers)){
   cp<-pp;cp$thetaE<-pp$thetaE/multipliers[[scenario]]
   if(scenario=='M0')cp$thetaU<-0
   stopifnot(identical(cp[setdiff(names(cp),c('thetaU','thetaE'))],pp[setdiff(names(pp),c('thetaU','thetaE'))]))
   ans<-tryCatch({
    coarse<-solve_eq(cp,801L);e<-solve_eq(cp,1601L);fine<-solve_eq(cp,3201L)
    v<-verify(fine);q<-fine$t[[1]]$q
    r<-metrics(fine)$row;rc<-metrics(coarse)$row;rm<-metrics(e)$row
    bg<-metrics(baseline)$row
    startvalue<-sum(cp$mu*vapply(seq_along(fine$t),function(j){
     bt<-baseline$t[[j]];t<-fine$t[[j]]
     bt$u*t$U+trap(bt$q,bt$n*approx(t$q,t$V,xout=bt$q)$y)},0.))
    rankmeans<-vapply(fine$t,function(t)trap(q,q*t$n)/(1-t$u),0.)
    cdf<-sapply(fine$t,function(t)cumtrap(q,t$n)/(1-t$u))
    gains<-sapply(fine$t,function(t)t$J)
    gapmin<-min(gains[-length(q),-1,drop=FALSE]-gains[-length(q),-ncol(gains),drop=FALSE])
    dominance<-max(cdf[,-1,drop=FALSE]-cdf[,-ncol(cdf),drop=FALSE])
    griderror<-max(abs(unlist(r[,.(SizeGap,EE,U)])-unlist(rm[,.(SizeGap,EE,U)])))
    v[,`:=`(Case=case,Scenario=scenario,MinWage=min(vapply(fine$t,function(t)min(t$w),0.)),BottomMargin=min(vapply(fine$t,function(t)t$m[1],0.)),
     GainOrdering=gapmin,CDFViolation=dominance,GridError=griderror,EqualParameterError=equal_error)]
    valid<-min(v$Denominator)>0&&min(v$BottomMargin)>0&&min(v$ShootingDerivative)>0&&
      max(v$Mass)<1e-4&&max(v$Flow)<1e-4&&max(v$Bellman)<1e-3&&max(v$ProfitGain)<1e-4&&griderror<1e-4
    policy_checks[[length(policy_checks)+1]]<-v
    if(!valid)stop('Solved candidate failed equilibrium/grid tolerances')
    r[,`:=`(Case=case,Scenario=scenario,CostMultiplier=multipliers[[scenario]],thetaU=cp$thetaU,thetaE=cp$thetaE,
     RankGap=tail(rankmeans,1)-rankmeans[1],WelfareChange=100*(startvalue/br$Welfare-1),
     DeltaSorting=100*(SizeGap-br$SizeGap),DeltaEE=100*(EE-br$EE),
     ResponseRatio=if(abs(EE-br$EE)>1e-8)(SizeGap-br$SizeGap)/(EE-br$EE)else NA_real_)]
    # Direct mechanical response at fixed baseline gains; residual includes equilibrium value changes.
    eff<-rbindlist(lapply(seq_along(fine$t),function(j){t<-fine$t[[j]];bt<-baseline$t[[j]]
     data.table(Type=j,Productivity=cp$a[j],PopulationShare=cp$mu[j],
      ActiveE=trap(q,t$n*cp$thetaE*t$J)/(1-t$u),
      ContactE=trap(q,t$n*t$h)/(1-t$u),ActiveU=cp$thetaU*t$J[1],
      DirectE=trap(bt$q,bt$n*cp$thetaE*bt$J)/(1-bt$u),MeanRank=rankmeans[j])}))
    eff[,`:=`(Case=case,Scenario=scenario)]
    policy_effort[[length(policy_effort)+1]]<-eff
    policy_results[[length(policy_results)+1]]<-r
    policy_eq[[paste(case,scenario)]]<-fine
    if(min(v$MinWage)<=0)'Regular equilibrium, negative wages' else 'Passed numerical checks'
   },error=function(e)conditionMessage(e))
   policy_status[[length(policy_status)+1]]<-data.table(Case=case,Scenario=scenario,Status=ans)
   cat(case,scenario,ans,'\n');flush.console()
  }
 }
 # One-sided local derivatives, with step-halving, on the feasible cheaper-search side.
 policy_derivatives<-rbindlist(lapply(names(references),function(case){
  p<-references[[case]]$p;p$thetaU<-p$eps*p$kU;p$thetaE<-p$eps*p$kE
  b<-metrics(solve_eq(p,3201L))$row
  rbindlist(lapply(c(.001,.0005),function(step){
   tryCatch({cp<-p;cp$thetaE<-p$thetaE*(1+step)
    e<-solve_eq(cp,3201L);z<-metrics(e)$row
    data.table(Case=case,RelativeStep=step,SortingDerivative=(z$SizeGap-b$SizeGap)/(p$thetaE*step),
     MobilityDerivative=(z$EE-b$EE)/(p$thetaE*step),
     ResponseRatio=(z$SizeGap-b$SizeGap)/(z$EE-b$EE),Status='Regular solution')
   },error=function(e)data.table(Case=case,RelativeStep=step,Status=conditionMessage(e)))
  }),fill=TRUE)
 }))
 fwrite(policy_derivatives,file.path(out,'search_cost_derivatives.csv'))
 policy_results<-rbindlist(policy_results);policy_checks<-rbindlist(policy_checks)
 policy_effort<-rbindlist(policy_effort);policy_status<-rbindlist(policy_status)
 fwrite(policy_results,file.path(out,'search_cost_results.csv'))
 fwrite(policy_checks,file.path(out,'search_cost_checks.csv'))
 fwrite(policy_effort,file.path(out,'search_cost_effort.csv'))
 fwrite(policy_status,file.path(out,'search_cost_status.csv'))
 saveRDS(policy_eq,file.path(out,'search_cost_equilibria.rds'))
 pf<-c('m1.R','m1_counterfactual.rmd','renv.lock',file.path(out,c('equilibria.rds','focused_equilibria.rds')))
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),randomness='None: deterministic equilibrium solves',
  hashes=setNames(lapply(pf,function(f)if(file.exists(f))digest::digest(file=f,algo='sha256')else NA_character_),pf),
  software=R.version.string,packages=sapply(c('data.table','deSolve'),function(x)as.character(packageVersion(x))),
  references=lapply(references,function(e)e$p),grids=c(801,1601,3201),
  note='Saved calibration inputs are regenerated by full Rscript m1.R; policy-only mode does not recalibrate.'),
  file.path(out,'search_cost_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
}

# Focused admissibility/identification audit of the 75% calibration.
# Run with options(m1.audit_only=TRUE). Sorting is never in the objective.
if(audit_only){
 audit_started<-Sys.time()
 adir<-file.path(out,if(final_only)'final' else if(compact_only)'compact' else 'audit');dir.create(adir,showWarnings=FALSE)
 req<-c('logw','Q','A','age','education','sex','race','region','calendar','job','week')
 d<-copy(ps[complete.cases(ps[,..req])]);setorder(d,id,week)
 stopifnot(!anyDuplicated(d[,.(id,year)]))
 persons<-d[,.(Q=Q[1],A=A[1]),by=id]
 qcuts<-quantile(persons$Q,seq(0,1,.2));acuts<-quantile(persons$A,c(0,.25,.75,1))
 persons[,Type:=findInterval(Q,qcuts[-c(1,6)])+1L]
 persons[,AFQTgroup:=factor(c('Low','Middle','High')[findInterval(A,acuts[-c(1,4)])+1L],levels=c('Low','Middle','High'))]
 d<-merge(d,persons[,.(id,Type,AFQTgroup)],by='id');setorder(d,id,week)
 d[,obsweight:=1/.N,by=id]
 # Conditional AFQT high-minus-low log-wage contrast on exactly the wage-moment sample.
 X<-model.matrix(~AFQTgroup+age+I(age^2)+education+factor(sex)+factor(race)+factor(region)+factor(calendar),d)
 contrast<-match('AFQTgroupHigh',colnames(X));stopifnot(!is.na(contrast),qr(X)$rank==ncol(X))
 # Linear contrast operator: model and data undergo exactly the same adjustment.
 L<-as.numeric(solve(crossprod(X,d$obsweight*X),diag(ncol(X))[,contrast]))
 slopeweights<-as.numeric(X%*%L)*d$obsweight
 groupcontrast<-vapply(1:5,function(j)sum(slopeweights[d$Type==j]),0.)
 weighted_quant<-function(x,w,pr){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=pr,rule=2)$y}
 weighted_cor<-function(x,y,w){w<-w/sum(w);x<-x-sum(w*x);y<-y-sum(w*y);sum(w*x*y)/sqrt(sum(w*x^2)*sum(w*y^2))}
 wm<-weighted_quant(exp(d$logw),d$obsweight,c(.1,.5,.9));lwmean<-weighted.mean(d$logw,d$obsweight)
 pairs<-copy(d);pairs[,`:=`(priorw=shift(logw),priorweek=shift(week),priorjob=shift(job)),by=id]
 pairs<-pairs[between((week-priorweek)/52,1.5,2.5)&job!=priorjob]
 pairs[,pairweight:=1/.N,by=id]
 ahorizon<-weighted.mean((pairs$week-pairs$priorweek)/52,pairs$pairweight)
 target<-c(P10=wm[1],Median=wm[2],P90=wm[3],SDlog=sqrt(weighted.mean((d$logw-lwmean)^2,d$obsweight)),
  AFQTgap=sum(slopeweights*d$logw),SwitchCorrelation=weighted_cor(pairs$priorw,pairs$logw,pairs$pairweight),
  UE=unname(rt['UE']),EE=unname(rt['EE']))
 # These tolerances are loss scales, not estimated standard errors.
 scales<-c(P10=.05,Median=.05,P90=.05,SDlog=.03,AFQTgap=.05,SwitchCorrelation=.05,UE=.01,EE=.01)
 fwrite(data.table(Moment=names(target),Target=target,LossScale=scales),file.path(adir,'targets.csv'))
 fwrite(data.table(Sample=c('Training size-observed panel','Common wage sample','Different-employer pairs'),
  Observations=c(nrow(ps),nrow(d),nrow(pairs)),Workers=c(uniqueN(ps$id),uniqueN(d$id),uniqueN(pairs$id))),file.path(adir,'sample.csv'))
 fwrite(persons[,.(Workers=.N,Share=.N/nrow(persons),MeanQ=mean(Q),MeanAFQT=mean(A)),by=Type],file.path(adir,'type_mapping.csv'))
 fwrite(persons[,.(Workers=.N),by=.(Type,AFQTgroup)],file.path(adir,'afqt_crosswalk.csv'))
 saveRDS(list(wage=d[,.(id,year,week,job,Type,logw,obsweight)],pairs=pairs[,.(id,week,priorweek,job,priorjob,logw,priorw,pairweight)],
  qcuts=qcuts,acuts=acuts,contrast=groupcontrast,horizon=ahorizon),file.path(adir,'target_inputs.rds'))
 cat('Common wage sample:',nrow(d),'rows',uniqueN(d$id),'workers; switch pairs',nrow(pairs),'\n');print(target);flush.console()
 audit_moments<-function(e,N=100L,persistence=TRUE){
  p<-e$p;q<-(seq_len(N)-.5)/N;terms<-numeric(6);pooled<-list();means<-variances<-numeric(length(p$a));empweights<-p$mu*vapply(e$t,function(t)1-t$u,0.)
  for(j in seq_along(e$t)){
   t<-e$t[[j]];h<-approx(t$q,t$h,xout=q)$y;w<-approx(t$q,t$w,xout=q)$y
   if(min(w)<=0)stop('Nonpositive wages')
   lw<-log(w);n<-approx(t$q,t$n,xout=q)$y;weight<-p$mu[j]*n/N
   pooled[[j]]<-data.table(w=w,weight=weight);means[j]<-sum(n*lw)/sum(n);variances[j]<-sum(n*(lw-means[j])^2)/sum(n)
   if(persistence){
   rate<-max(t$hu,p$delta+max(h))
   gen<-function(f){fu<-f[1,];fe<-f[-1,,drop=FALSE]
    tailf<-apply(fe,2,function(x)rev(cumsum(rev(x)))-x)/N
    qe<-p$delta*(matrix(fu,N,ncol(fe),byrow=TRUE)-fe)+h*(tailf-((N-seq_len(N))/N)*fe)
    rbind(t$hu*(colMeans(fe)-fu),qe)}
   f<-cbind(c(0,rep(1,N)),c(0,lw),c(0,lw^2));res<-dpois(0,rate*ahorizon)*f
   for(k in seq_len(qpois(1-1e-12,rate*ahorizon))){f<-f+gen(f)/rate;res<-res+dpois(k,rate*ahorizon)*f}
   # Remove paths that never leave the initial employer. In the continuum,
   # return to that same employer after leaving has probability zero.
   same<-exp(-(p$delta+h*(1-q))*ahorizon)
   P<-res[-1,1]-same;Y<-res[-1,2]-same*lw;Y2<-res[-1,3]-same*lw^2
   terms<-terms+c(sum(weight*P),sum(weight*lw*P),sum(weight*Y),sum(weight*lw^2*P),sum(weight*Y2),sum(weight*lw*Y))
   }
  }
  z<-rbindlist(pooled);z[,weight:=weight/sum(weight)]
  qu<-weighted_quant(z$w,z$weight,c(.1,.5,.9));ml<-sum(z$weight*log(z$w))
  t<-terms/terms[1];corr<-(t[6]-t[2]*t[3])/sqrt((t[4]-t[2]^2)*(t[5]-t[3]^2))
  rr<-metrics(e)$row
  result<-c(P10=qu[1],Median=qu[2],P90=qu[3],SDlog=sqrt(sum(z$weight*(log(z$w)-ml)^2)),
   AFQTgap=sum(groupcontrast*means),SwitchCorrelation=corr,UE=rr$UE,EE=rr$EE)
  if(compact_only)result<-c(result,TypeGap=means[5]-means[1],WithinSD=sqrt(weighted.mean(variances,empweights)),U=rr$U)
  result
 }
 if(!compact_only){
 loss_vector<-function(m){v<-m-target;idx<-c('P10','Median','P90','UE','EE');v[idx]<-log(m[idx]/target[idx]);v/scales}
 ap<-modifyList(pa,list(p0=1,b=.05,rho=.05,le=pa$le*.75,M=1,mu=persons[, .N,by=Type][order(Type),N/sum(N)]))
 decode_audit<-function(v){p<-ap;p$a<-seq(0,exp(v[1]),length.out=5);p$B<-exp(v[2]);p$eps<-exp(v[3]);p$lu<-p$le+(unname(rt['UE'])-p$le)*plogis(v[4]);p}
 audit_fit<-function(start,buffer,N=101L,Nmom=100L,maxit=700L){
  evaluations<-0L
  obj<-function(v,ret=FALSE){
   evaluations<<-evaluations+1L
   if(any(!is.finite(v))||any(abs(v[1:3])>15)||abs(v[4])>20)return(if(ret)NULL else 1e7+sum(v^2))
   p<-decode_audit(v)
   e<-tryCatch(solve_eq(p,N,check=FALSE),error=function(e)NULL)
   if(is.null(e)||min(vapply(e$t,function(t)t$m[1],0.))<buffer||min(vapply(e$t,function(t)min(t$w),0.))<=0)
    return(if(ret)NULL else 1e6+sum(v^2))
   feasible<-all(vapply(c(.75,.5),function(mult){
    cp<-p;cp$thetaU<-p$eps;cp$thetaE<-p$eps/mult
    ce<-tryCatch(solve_eq(cp,N,check=FALSE),error=function(e)NULL)
    !is.null(ce)&&min(vapply(ce$t,function(t)min(t$w),0.))>0&&min(vapply(ce$t,function(t)min(t$m),0.))>buffer
   },TRUE))
   if(!feasible)return(if(ret)NULL else 1e6+sum(v^2))
   m<-audit_moments(e,Nmom)
   # Profile the common money scale by matching the median at every evaluation.
   m[c('P10','Median','P90')]<-m[c('P10','Median','P90')]*target['Median']/m['Median']
   loss<-sum(loss_vector(m)^2)
   if(ret)return(list(e=e,m=m,loss=loss))
   loss
  }
  if(maxit==0L){a<-obj(start,TRUE);if(is.null(a))return(list(loss=Inf));return(c(a,list(par=start,buffer=buffer)))}
  opt<-optim(start,obj,method='Nelder-Mead',control=list(maxit=maxit,reltol=1e-8))
  a<-obj(opt$par,TRUE)
  if(is.null(a))return(list(loss=Inf,par=opt$par,convergence=opt$convergence,buffer=buffer))
  c(a,list(par=opt$par,convergence=opt$convergence,counts=opt$counts,buffer=buffer))
 }
 old<-readRDS(file.path(out,'focused_equilibria.rds'))[['Benchmark']]$fit
 oldstart<-c(log(c(max(old$p$a)/old$p$p0,old$p$B/old$p$p0,old$p$eps*old$p$p0)),
  qlogis((old$p$lu-ap$le)/(unname(rt['UE'])-ap$le)))
 starts<-list(oldstart,c(log(c(5,2,.03)),0),c(log(c(2,5,.01)),1))
 if(isTRUE(getOption('m1.audit_fit_cached',FALSE)) && file.exists(file.path(adir,'fits.rds'))){
  audit_buffers<-readRDS(file.path(adir,'fits.rds'))
  for(nm in names(audit_buffers)){z<-audit_buffers[[nm]];if(!is.finite(z$loss))next
   check<-audit_fit(z$par,as.numeric(nm),N=if(nm=='0.001')401L else 201L,Nmom=if(nm=='0.001')400L else 200L,maxit=0L)
   stopifnot(is.finite(check$loss),abs(check$loss-z$loss)<1e-6)
  }
 }else{
 cat('Running three deterministic calibration starts in parallel\n');flush.console()
 audit_trials<-parallel::mclapply(seq_along(starts),function(k){
  z<-audit_fit(starts[[k]],buffer=.001,maxit=700L)
  cat('Start',k,'loss',z$loss,'convergence',z$convergence,'\n');flush.console();z
 },mc.cores=3L,mc.set.seed=FALSE)
 saveRDS(audit_trials,file.path(adir,'fit_trials.rds'))
 best<-audit_trials[[which.min(vapply(audit_trials,function(x)x$loss,0.))]]
 stopifnot(is.finite(best$loss))
 cat('Refining selected fit\n');flush.console()
 best<-audit_fit(best$par,.001,N=401L,Nmom=400L,maxit=900L)
 audit_buffers<-list('0.001'=best)
 for(buffer in c(.01,.05)){
  z<-audit_fit(best$par,buffer,N=201L,Nmom=200L,maxit=700L)
  audit_buffers[[as.character(buffer)]]<-z
  cat('Margin buffer',buffer,'loss',z$loss,'\n');flush.console()
 }
 saveRDS(audit_buffers,file.path(adir,'fits.rds'))
 }
 # Scale currency to the common-sample median, then calibrate M once at baseline.
 scale_audit<-function(z,N=1601L){p<-z$e$p;e<-solve_eq(p,N);m<-audit_moments(e,800L);currency<-target['Median']/m['Median']
  p$a<-p$a*currency;p$p0<-p$p0*currency;p$B<-p$B*currency;p$b<-p$b*currency;p$eps<-p$eps/currency
  metrics(solve_eq(p,N),TRUE)$e}
 fwrite(data.table(Moment=names(target),Target=target,Old75=audit_moments(old,1600L)),file.path(adir,'old_fit.csv'))
 audit_eq<-list();audit_results<-list();audit_checks<-list();audit_effort<-list();audit_fitrows<-list();audit_status<-list()
 for(nm in names(audit_buffers)){
  fit<-audit_buffers[[nm]];if(!is.finite(fit$loss))next
  base<-scale_audit(fit,3201L);basevalue<-metrics(base)$row$Welfare
  audit_fitrows[[nm]]<-data.table(Buffer=as.numeric(nm),Moment=names(target),Target=target,Model=audit_moments(base,1600L))
  for(scenario in c('Baseline','Cheaper25','Cheaper50')){
   p<-base$p;p$thetaU<-p$eps*p$kU;p$thetaE<-p$eps*p$kE/(switch(scenario,Baseline=1,Cheaper25=.75,Cheaper50=.5))
   stopifnot(identical(p[setdiff(names(p),c('thetaU','thetaE'))],base$p),identical(p$thetaU,base$p$eps*base$p$kU))
   status<-tryCatch({
    e<-solve_eq(p,3201L);coarse<-solve_eq(p,801L);mid<-solve_eq(p,1601L)
    r<-metrics(e)$row;v<-verify(e);q<-e$t[[1]]$q
    minw<-min(vapply(e$t,function(t)min(t$w),0.));minmargin<-min(vapply(e$t,function(t)min(t$m),0.))
    delta_grid<-max(abs(unlist(r[,.(SizeGap,EE,U)])-unlist(metrics(mid)$row[,.(SizeGap,EE,U)])))
    delta_coarse<-max(abs(unlist(metrics(coarse)$row[,.(SizeGap,EE,U)])-unlist(metrics(mid)$row[,.(SizeGap,EE,U)])))
    value<-sum(p$mu*vapply(seq_along(e$t),function(j){bt<-base$t[[j]];t<-e$t[[j]];bt$u*t$U+trap(q,bt$n*t$V)},0.))
    rank<-vapply(e$t,function(t)trap(q,q*t$n)/(1-t$u),0.)
    gainmat<-sapply(e$t,function(t)head(t$J,-1));mingain<-min(gainmat[,-1]-gainmat[,-ncol(gainmat)])
    v[,`:=`(Buffer=as.numeric(nm),Scenario=scenario,MinWage=minw,MinMargin=minmargin,GridChange=delta_grid,
      CoarseGridChange=delta_coarse,MinGainGap=mingain)]
    audit_checks[[length(audit_checks)+1]]<-v
    stopifnot(minw>0,minmargin>0,min(v$Denominator)>0,min(v$ShootingDerivative)>0,mingain>=0,
      max(v$Mass)<1e-4,max(v$Flow)<1e-4,max(v$Bellman)<1e-3,max(v$ProfitGain)<1e-4,delta_grid<1e-4)
    r[,`:=`(Buffer=as.numeric(nm),Scenario=scenario,RankGap=tail(rank,1)-rank[1],WelfareChange=100*(value/basevalue-1),MinWage=minw,MinMargin=minmargin)]
    audit_results[[length(audit_results)+1]]<-r;audit_eq[[paste(nm,scenario)]]<-e
    eff<-rbindlist(lapply(seq_along(e$t),function(j){t<-e$t[[j]];data.table(Type=j,Productivity=p$a[j],
      ActiveE=trap(q,t$n*p$thetaE*t$J)/(1-t$u),ActiveU=p$thetaU*t$J[1],MeanRank=rank[j])}))
    eff[,`:=`(Buffer=as.numeric(nm),Scenario=scenario)];audit_effort[[length(audit_effort)+1]]<-eff
    'Passed'
   },error=function(e)conditionMessage(e))
   audit_status[[length(audit_status)+1]]<-data.table(Buffer=as.numeric(nm),Scenario=scenario,Status=status)
  }
 }
 audit_results<-rbindlist(audit_results);audit_checks<-rbindlist(audit_checks);audit_effort<-rbindlist(audit_effort)
 audit_fitrows<-rbindlist(audit_fitrows);audit_status<-rbindlist(audit_status)
 # Select the most interior admissible fit within 5% of the best loss, never by sorting.
 eligible<-audit_status[Status=='Passed',.N,by=Buffer][N==3,Buffer]
 losses<-vapply(audit_buffers,function(z)z$loss,0.)
 loss_min<-min(losses[as.character(eligible)])
 selected_buffer<-max(eligible[losses[as.character(eligible)]<=1.05*loss_min])
 stopifnot(is.finite(selected_buffer),nrow(audit_status[Buffer==selected_buffer&Status=='Passed'])==3)
 selected<-audit_eq[[paste(as.character(selected_buffer),'Baseline')]]
 fwrite(data.table(Moment='High-minus-low Q-quintile size gap',Data=weighted.mean(d[Type==5,large],d[Type==5,obsweight])-weighted.mean(d[Type==1,large],d[Type==1,obsweight]),Model=metrics(selected)$row$SizeGap),file.path(adir,'untargeted.csv'))
 audit_moment_grids<-rbindlist(lapply(c(400L,800L,1600L,3200L),function(N)data.table(Grid=N,Moment=names(target),Model=audit_moments(selected,N))))
 fwrite(audit_moment_grids,file.path(adir,'moment_grids.csv'))
 # Independent continuous-rank event simulation validates the changed-employer estimand.
 set.seed(20261029L);paths<-200000L;ep<-selected$p
 types<-sample(seq_along(ep$a),paths,replace=TRUE,prob=ep$mu*vapply(selected$t,function(t)1-t$u,0.))
 q0<-numeric(paths)
 for(j in seq_along(ep$a)){ii<-which(types==j);t<-selected$t[[j]];cdf<-cumtrap(t$q,t$n);cdf<-cdf/tail(cdf,1);q0[ii]<-approx(cdf,t$q,xout=runif(length(ii)),rule=2)$y}
 qs<-q0;elapsed<-numeric(paths);changed<-rep(FALSE,paths)
 for(iteration in 1:200){
  active<-which(elapsed<ahorizon);if(!length(active))break
  for(j in seq_along(ep$a)){
   ii<-active[types[active]==j];if(!length(ii))next;t<-selected$t[[j]]
   employed<-!is.na(qs[ii]);rate<-rep(t$hu,length(ii))
   rate[employed]<-ep$delta+approx(t$q,t$h,xout=qs[ii[employed]])$y*(1-qs[ii[employed]])
   wait<-rexp(length(ii),rate);move<-elapsed[ii]+wait<ahorizon
   elapsed[ii]<-pmin(ahorizon,elapsed[ii]+wait)
   hires<-ii[move&!employed];qs[hires]<-runif(length(hires))
   exits<-which(move&employed);if(length(exits)){
    workers<-ii[exits];destroy<-runif(length(exits))<ep$delta/rate[exits]
    qs[workers[destroy]]<-NA_real_;adv<-workers[!destroy]
    qs[adv]<-qs[adv]+(1-qs[adv])*runif(length(adv));changed[workers]<-TRUE
   }
  }
 }
 stopifnot(all(elapsed>=ahorizon))
 initialw<-finalw<-rep(NA_real_,paths)
 for(j in seq_along(ep$a)){ii<-which(types==j);t<-selected$t[[j]]
  initialw[ii]<-log(approx(t$q,t$w,xout=q0[ii])$y)
  jj<-ii[!is.na(qs[ii])];finalw[jj]<-log(approx(t$q,t$w,xout=qs[jj])$y)
 }
 keep<-changed&!is.na(finalw);mc<-cor(initialw[keep],finalw[keep]);se<-(1-mc^2)/sqrt(sum(keep)-3)
 predicted<-audit_moments(selected,3200L)['SwitchCorrelation']
 fwrite(data.table(Paths=paths,ChangedEmployed=sum(keep),Seed=20261029L,Model=predicted,Simulation=mc,ApproxSE=se,Z=(mc-predicted)/se),file.path(adir,'persistence_validation.csv'))
 stopifnot(abs(mc-predicted)<5*se)
 # Sensitivity in normalized primitives. b/p0 remains fixed in calibration;
 # its derivative is shown to expose confounding, not to claim identification.
 named<-c(WorkerRange=max(selected$p$a),FirmRange=unname(selected$p$B),Search=unname(selected$p$eps),UnsolicitedU=unname(selected$p$lu),Payoff=unname(selected$p$b))
 base_m<-audit_moments(selected,1600L)
 base_m[c('P10','Median','P90')]<-base_m[c('P10','Median','P90')]*target['Median']/base_m['Median']
 jac<-matrix(NA_real_,length(target),length(named),dimnames=list(names(target),names(named)))
 steps_used<-numeric(length(named))
 for(j in seq_along(named)){
  mm<-rep(NA_real_,length(target));step<-.01
  for(attempt in 1:8){
   p<-selected$p;p$thetaU<-NULL;p$thetaE<-NULL
   if(j==1)p$a<-p$a*(1+step)
   if(j==2)p$B<-p$B*(1+step)
   if(j==3)p$eps<-p$eps*(1+step)
   if(j==4)p$lu<-p$lu*(1+step)
   if(j==5)p$b<-p$b*(1+step)
   mm<-tryCatch(audit_moments(solve_eq(p,1601L),1600L),error=function(e)rep(NA_real_,length(target)))
   if(all(is.finite(mm)))break
   step<-step/2
  }
  # Match the median again: identification concerns the profiled calibration.
  mm[c('P10','Median','P90')]<-mm[c('P10','Median','P90')]*target['Median']/mm['Median']
  jac[,j]<-(loss_vector(mm)-loss_vector(base_m))/log1p(step)
  steps_used[j]<-step
 }
 fwrite(data.table(Parameter=names(named),RelativeStep=steps_used),file.path(adir,'sensitivity_steps.csv'))
 sensitivity<-as.data.table(jac,keep.rownames='Moment');fwrite(sensitivity,file.path(adir,'sensitivity.csv'))
 normjac<-sweep(jac,2,sqrt(colSums(jac^2)),'/')
 fwrite(as.data.table(crossprod(normjac),keep.rownames='Parameter'),file.path(adir,'sensitivity_cosines.csv'))
 singular<-svd(jac[,1:4])$d
 fwrite(data.table(Index=seq_along(singular),SingularValue=singular,Condition=max(singular)/min(singular)),file.path(adir,'identification.csv'))
 fwrite(audit_results,file.path(adir,'counterfactuals.csv'));fwrite(audit_checks,file.path(adir,'checks.csv'))
 fwrite(audit_effort,file.path(adir,'effort.csv'));fwrite(audit_fitrows,file.path(adir,'fit.csv'));fwrite(audit_status,file.path(adir,'status.csv'))
 fwrite(rbindlist(lapply(names(audit_buffers),function(nm){z<-audit_buffers[[nm]];if(!is.finite(z$loss))return(NULL);e<-audit_eq[[paste(nm,'Baseline')]]
  data.table(Buffer=as.numeric(nm),Loss=z$loss,Convergence=z$convergence,WorkerRange=max(e$p$a),FirmMin=e$p$p0,FirmRange=e$p$B,
   FirmSD=e$p$B/sqrt(12),b=e$p$b,epsilon=e$p$eps,UnsolicitedU=e$p$lu,UnsolicitedE=e$p$le,M=e$p$M)})),file.path(adir,'parameters.csv'))
 saveRDS(audit_eq,file.path(adir,'equilibria.rds'))
 files<-c(inputs,file.path(out,'focused_equilibria.rds'),'m1.R','m1_audit.rmd','renv.lock')
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),runtime=as.numeric(difftime(Sys.time(),audit_started,units='secs')),
  hashes=setNames(lapply(files,function(f)if(file.exists(f))digest::digest(file=f,algo='sha256')else NA_character_),files),
  randomness='Deterministic calibration; independent event simulation only',simulation_seed=20261029L,R=R.version.string,packages=sapply(c('data.table','deSolve','digest'),function(x)as.character(packageVersion(x))),
  calibration_checkpoint_sha256=digest::digest(file=file.path(adir,'fits.rds'),algo='sha256'),
  target=target,loss_scales=scales,pair_horizon=ahorizon,selected_buffer=selected_buffer,selected_parameters=selected$p,
  mapping='Structural productivity ranks are early-earnings Q quintiles; AFQT labels enter only through empirical crosswalk and common control adjustment.',
  limitations=c('Fixed b/p0=0.05 and rho=0.05','Uniform employer productivity, equally spaced worker output','Size-observed panel selection','No measurement error or transient wage shocks','Moment loss scales are not sampling standard errors')),
  file.path(adir,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
 cat('Calibration audit finished\n')
 }else{
 # Structural-type wages use exactly the previous demographic controls.
 XT<-model.matrix(~factor(Type)+age+I(age^2)+education+factor(sex)+factor(race)+factor(region)+factor(calendar),d)
 lt<-lm.wfit(XT,d$logw,d$obsweight);names(lt$coefficients)<-colnames(XT)
 bread<-solve(crossprod(XT,d$obsweight*XT));scores<-rowsum(XT*(d$obsweight*lt$residuals),d$id)
 G<-nrow(scores);V<-bread%*%crossprod(scores)%*%bread*G/(G-1)*(nrow(d)-1)/(nrow(d)-ncol(XT))
 beta<-lt$coefficients;meanX<-colSums(XT*d$obsweight)/sum(d$obsweight)
 contrasts<-rbindlist(lapply(1:5,function(g){z<-meanX;z[grepl('^factor\\(Type\\)',names(z))]<-0
  if(g>1)z[paste0('factor(Type)',g)]<-1
  gap<-if(g==1)0 else beta[paste0('factor(Type)',g)]
  se<-if(g==1)0 else sqrt(V[match(paste0('factor(Type)',g),colnames(XT)),match(paste0('factor(Type)',g),colnames(XT))])
  data.table(Type=g,Workers=persons[Type==g,.N],AdjustedLogWage=sum(z*beta),GapVsLow=gap,ClusterSE=se,Lower=gap-1.96*se,Upper=gap+1.96*se)}))
 fwrite(contrasts,file.path(adir,'type_wages.csv'))
 within<-d[,.(SD=sqrt(weighted.mean(lt$residuals[.I]^2,obsweight))),by=Type]
 fwrite(within,file.path(adir,'within_type.csv'))
 residual_sd<-sqrt(weighted.mean(lt$residuals^2,d$obsweight))
 # Hold observed controls fixed for a like-for-like stationary wage validation.
 type_component<-rep(0,nrow(d))
 for(g in 2:5)type_component[d$Type==g]<-beta[paste0('factor(Type)',g)]
 standardized<-lt$residuals+type_component
 standardized<-standardized+log(target['Median'])-weighted_quant(standardized,d$obsweight,.5)
 stdq<-weighted_quant(exp(standardized),d$obsweight,c(.1,.5,.9))
 stdmean<-weighted.mean(standardized,d$obsweight)
 fwrite(data.table(Moment=c('P10','Median','P90','SDlog'),StandardizedData=c(stdq,sqrt(weighted.mean((standardized-stdmean)^2,d$obsweight)))),file.path(adir,'standardized_wages.csv'))

 residual_data<-data.table(id=d$id,r=lt$residuals,w=d$obsweight)
 residual_data[,person_mean:=mean(r),by=id]
 components<-c(BetweenWorkers=weighted.mean(residual_data$person_mean^2,residual_data$w),WithinWorker=weighted.mean((residual_data$r-residual_data$person_mean)^2,residual_data$w))
 stopifnot(abs(sum(components)-residual_sd^2)<1e-10)
 fwrite(data.table(Component=names(components),Variance=components,Share=components/sum(components)),file.path(adir,'within_decomposition.csv'))
 training_sp<-sp[split=='Training'];ustock<-training_sp[state=='U',sum(weeks)]/training_sp[,sum(weeks)]
 target<-c(target,TypeGap=unname(beta['factor(Type)5']),WithinSD=residual_sd,U=ustock)
 fitted_names<-c('UE','EE','TypeGap','WithinSD')
 compact_scales<-c(UE=.01,EE=.01,TypeGap=.02,WithinSD=.02)
 if(final_only){fitted_names<-c('UE','EE','TypeGap','SDlog');compact_scales<-c(UE=.002,EE=.002,TypeGap=.01,SDlog=.05)}
 fwrite(data.table(Moment=names(target),Target=target,Role=ifelse(names(target)%in%fitted_names,'Target',ifelse(names(target)=='Median','Money scale','Validation'))),file.path(adir,'targets.csv'))
 cat('Adjusted structural-type wage results\n');print(contrasts);cat('Within-type residual SD',residual_sd,'\n');flush.console()
 make_parameters<-function(v,fr,payratio){
  p<-modifyList(pa,list(p0=1,rho=.05,le=pa$le*fr,M=1,mu=persons[,.N,by=Type][order(Type),N/sum(N)]))
  p$a<-seq(0,exp(v[1]),length.out=5);p$B<-exp(v[2]);p$eps<-exp(v[3]);p$lu<-unname(p$le+(rt['UE']-p$le)*plogis(v[4]))
  # Literature-inspired ratio to a stated reference output, not UI cash replacement.
  p$b<-if(is.na(payratio)).05*p$p0 else payratio*(p$p0+sum(p$mu*p$a)+p$B/2)
  p
 }
 compact_loss<-function(m){v<-m[fitted_names]-target[fitted_names];v[c('UE','EE')]<-log(m[c('UE','EE')]/target[c('UE','EE')]);v/compact_scales}
 compact_fit<-function(start,fr,payratio,N=121L,Nmom=150L,maxit=900L){
  obj<-function(v,ret=FALSE){
   if(any(!is.finite(v))||any(abs(v)>15))return(if(ret)NULL else 1e7+sum(v^2))
   p<-make_parameters(v,fr,payratio)
   e<-tryCatch(solve_eq(p,N,check=FALSE),error=function(e)NULL)
   if(is.null(e)||min(vapply(e$t,function(t)min(t$w),0.))<=0||min(vapply(e$t,function(t)min(t$m),0.))<.001)
    return(if(ret)NULL else 1e6+sum(v^2))
   if(final_only){
    admissible<-all(vapply(c(.75,.5),function(mult){cp<-p;cp$thetaU<-p$eps;cp$thetaE<-p$eps/mult
     ce<-tryCatch(solve_eq(cp,N,check=FALSE),error=function(e)NULL)
     !is.null(ce)&&min(vapply(ce$t,function(t)min(t$w),0.))>0&&min(vapply(ce$t,function(t)min(t$m),0.))>=.001
    },TRUE))
    if(!admissible)return(if(ret)NULL else 1e6+sum(v^2))
   }
   m<-audit_moments(e,Nmom,persistence=!final_only);loss<-sum(compact_loss(m)^2)
   if(ret)return(list(e=e,m=m,loss=loss))
   loss
  }
  if(maxit==0){a<-obj(start,TRUE);if(is.null(a))return(list(loss=Inf));return(c(a,list(par=start)))}
  opt<-optim(start,obj,method='Nelder-Mead',control=list(maxit=maxit,reltol=1e-9))
  a<-obj(opt$par,TRUE);if(is.null(a))return(list(loss=Inf,par=opt$par))
  c(a,list(par=opt$par,convergence=opt$convergence,counts=opt$counts))
 }
 scenarios<-data.table(Case=c('Benchmark','Contact50','Payoff71','LegacyPayoff'),Floor=c(.75,.5,.75,.75),PayoffRatio=c(.4,.4,.71,NA_real_))
 if(final_only)scenarios<-data.table(Case='Benchmark',Floor=.75,PayoffRatio=NA_real_)
 compact_fits<-list()
 if(isTRUE(getOption('m1.compact_fit_cached',FALSE))&&file.exists(file.path(adir,'fits.rds'))){
  compact_fits<-readRDS(file.path(adir,'fits.rds'))
  for(i in seq_len(nrow(scenarios))){s<-scenarios[i];z<-compact_fits[[s$Case]]
   if(is.null(z)||!is.finite(z$loss)){
    starts_new<-list(c(log(c(.01,.01,.01)),0),c(log(c(2,1,.02)),0),c(log(c(5,2,.03)),1))
    zz<-parallel::mclapply(starts_new,function(start)compact_fit(start,s$Floor,s$PayoffRatio),mc.cores=3L,mc.set.seed=FALSE)
    zz<-zz[[which.min(vapply(zz,function(x)x$loss,0.))]]
    if(!is.finite(zz$loss))stop('No admissible calibration found for ',s$Case)
    z<-compact_fit(zz$par,s$Floor,s$PayoffRatio,N=401L,Nmom=600L,maxit=1000L)
    compact_fits[[s$Case]]<-z;saveRDS(compact_fits,file.path(adir,'fits.rds'))
   }
   ch<-compact_fit(z$par,s$Floor,s$PayoffRatio,N=401L,Nmom=600L,maxit=0)
   stopifnot(is.finite(ch$loss),abs(ch$loss-z$loss)<1e-6)
  }
 }else{
  # Each initial point lies comfortably inside the relevant output/payoff region.
  jobs<-CJ(Case=scenarios$Case,Start=1:3)
  initial<-list(c(log(c(.25,.25,.04)),0),c(log(c(.6,.1,.1)),1),c(log(c(.1,.6,.01)),1))
  trials<-parallel::mclapply(seq_len(nrow(jobs)),function(i){j<-jobs[i];s<-scenarios[Case==j$Case]
   initial_case<-if(final_only || j$Case=='LegacyPayoff')list(c(log(c(.01,.01,.01)),0),c(log(c(2,1,.02)),0),c(log(c(5,2,.03)),1))else initial
   z<-compact_fit(initial_case[[j$Start]],s$Floor,s$PayoffRatio);cat(j$Case,'start',j$Start,'loss',z$loss,'\n');flush.console();z
  },mc.cores=3,mc.preschedule=FALSE,mc.set.seed=FALSE)
  saveRDS(list(jobs=jobs,trials=trials),file.path(adir,'trials.rds'))
  for(i in seq_len(nrow(scenarios))){s<-scenarios[i];idx<-which(jobs$Case==s$Case);j<-idx[which.min(vapply(trials[idx],function(z)z$loss,0.))]
   cat('Refining',s$Case,'\n');flush.console()
   z<-compact_fit(trials[[j]]$par,s$Floor,s$PayoffRatio,N=401L,Nmom=600L,maxit=1000L)
   compact_fits[[s$Case]]<-z
   saveRDS(compact_fits,file.path(adir,'fits.rds'))
  }
 }
 compact_rows<-list();compact_parameters<-list();compact_checks<-list();compact_eq<-list();compact_policy<-list();compact_status<-list();compact_mapping<-list()
 for(i in seq_len(nrow(scenarios))){s<-scenarios[i];z<-compact_fits[[s$Case]];p<-z$e$p
  base<-solve_eq(p,3201L);m<-audit_moments(base,2400L);money<-target['Median']/m['Median']
  p$a<-p$a*money;p$p0<-p$p0*money;p$B<-p$B*money;p$b<-p$b*money;p$eps<-p$eps/money
  base<-metrics(solve_eq(p,3201L),TRUE)$e;bm<-audit_moments(base,2400L);br<-metrics(base)$row
  v<-verify(base);v[,`:=`(Case=s$Case,Scenario='Baseline',MinWage=min(vapply(base$t,function(t)min(t$w),0.)),MinMargin=min(vapply(base$t,function(t)min(t$m),0.)))]
  stopifnot(min(v$MinWage)>0,min(v$MinMargin)>0,min(v$Denominator)>0,max(v$Mass)<1e-4,max(v$Bellman)<1e-3,max(v$ProfitGain)<1e-4)
  compact_checks[[length(compact_checks)+1]]<-v
  p<-base$p
  compact_rows[[s$Case]]<-data.table(Case=s$Case,Moment=names(target),Data=target,Model=bm[names(target)])
  compact_parameters[[s$Case]]<-data.table(Case=s$Case,Floor=s$Floor,PayoffRatio=s$PayoffRatio,Loss=z$loss,Convergence=z$convergence,
   WorkerRange=max(p$a),FirmMin=p$p0,FirmRange=p$B,b=p$b,theta=p$eps,UnsolicitedU=p$lu,UnsolicitedE=p$le,M=p$M)
  compact_eq[[paste(s$Case,'Baseline')]]<-base
  compact_mapping[[s$Case]]<-rbindlist(lapply(seq_along(base$t),function(j){t<-base$t[[j]];meanlog<-trap(t$q,t$n*log(t$w))/(1-t$u)
   data.table(Case=s$Case,Type=j,MeanLogWage=meanlog,WithinSD=sqrt(trap(t$q,t$n*(log(t$w)-meanlog)^2)/(1-t$u)))}))
  # Stage E gate fixed before fitting: require all four fitted moments within one stated tolerance.
  credible<-max(abs(compact_loss(bm)))<=1
  compact_status[[length(compact_status)+1]]<-data.table(Case=s$Case,CredibleTargetFit=credible,MaxScaledError=max(abs(compact_loss(bm))),Policy=if(s$Case=='LegacyPayoff')'Diagnostic only: legacy payoff' else if(final_only)'Equilibrium checks required; imperfect fit allowed' else if(credible)'Eligible' else 'Not run: target fit fails')
  if((!credible && !final_only) || s$Case=='LegacyPayoff')next
  for(nm in c('Baseline','Cheaper25','Cheaper50')){
   pp<-p;pp$thetaU<-p$eps;pp$thetaE<-p$eps/switch(nm,Baseline=1,Cheaper25=.75,Cheaper50=.5)
   ans<-tryCatch({e<-solve_eq(pp,3201L);mid<-solve_eq(pp,1601L);coarse<-solve_eq(pp,801L)
    rr<-metrics(e)$row;vv<-verify(e)
    minw<-min(vapply(e$t,function(t)min(t$w),0.));minm<-min(vapply(e$t,function(t)min(t$m),0.))
    grid<-max(abs(unlist(rr[,.(SizeGap,EE,U)])-unlist(metrics(mid)$row[,.(SizeGap,EE,U)])))
    stopifnot(minw>0,minm>0,min(vv$Denominator)>0,max(vv$Mass)<1e-4,max(vv$Bellman)<1e-3,max(vv$ProfitGain)<1e-4,grid<1e-4)
    if(final_only)stopifnot(min(vv$ShootingDerivative)>0,min(vv$MinSizeSlope)>0,max(vv$Flow)<1e-4,max(vv$Boundary)<1e-5,all(apply(sapply(e$t,function(t)t$h),1,function(h)all(diff(h)>=-1e-9))))
    rank<-vapply(e$t,function(t)trap(t$q,t$q*t$n)/(1-t$u),0.)
    value<-sum(pp$mu*vapply(seq_along(e$t),function(j){t<-e$t[[j]];bt<-base$t[[j]];bt$u*t$U+trap(t$q,bt$n*t$V)},0.))
    if(final_only)rr[,MedianWage:=unname(audit_moments(e,2400L,persistence=FALSE)['Median'])]
    active<-sum(pp$mu*vapply(e$t,function(t)trap(t$q,t$n*pp$thetaE*t$J),0.))/sum(pp$mu*vapply(e$t,function(t)1-t$u,0.))
    rr[,`:=`(ActiveContactE=active,Case=s$Case,Scenario=nm,RankGap=tail(rank,1)-rank[1],WelfareChange=100*(value/br$Welfare-1))]
    compact_policy[[length(compact_policy)+1]]<-rr
    vv[,`:=`(Case=s$Case,Scenario=nm,MinWage=minw,MinMargin=minm,GridChange=grid,CoarseGridChange=max(abs(unlist(rr[,.(SizeGap,EE,U)])-unlist(metrics(coarse)$row[,.(SizeGap,EE,U)]))))];compact_checks[[length(compact_checks)+1]]<-vv
    compact_eq[[paste(s$Case,nm)]]<-e;'Passed'
   },error=function(e)conditionMessage(e))
   if(final_only && ans!='Passed')stop('Final counterfactual verification failed: ',nm,': ',ans)
   cat(s$Case,nm,ans,'\n')
  }
 }
 results<-rbindlist(compact_rows);parameters<-rbindlist(compact_parameters);status<-rbindlist(compact_status)
 fwrite(results,file.path(adir,'fit.csv'));fwrite(parameters,file.path(adir,'parameters.csv'));fwrite(status,file.path(adir,'status.csv'))
 fwrite(rbindlist(compact_mapping),file.path(adir,'model_types.csv'));fwrite(rbindlist(compact_checks,fill=TRUE),file.path(adir,'checks.csv'))
 if(length(compact_policy))fwrite(rbindlist(compact_policy),file.path(adir,'counterfactuals.csv')) else if(file.exists(file.path(adir,'counterfactuals.csv')))unlink(file.path(adir,'counterfactuals.csv'))
 saveRDS(compact_eq,file.path(adir,'equilibria.rds'))
 validation<-rbindlist(lapply(names(compact_fits),function(nm){e<-compact_eq[[paste(nm,'Baseline')]]
  data.table(Case=nm,DataSizeGap=weighted.mean(d[Type==5,large],d[Type==5,obsweight])-weighted.mean(d[Type==1,large],d[Type==1,obsweight]),
   ModelSizeGap=metrics(e)$row$SizeGap,FlowImpliedU=e$p$delta/(e$p$delta+metrics(e)$row$UE))}))
 fwrite(validation,file.path(adir,'sorting.csv'))
 # Grid convergence for the compact fit moments and validation moments.
 grids<-rbindlist(lapply(c(600L,1200L,2400L),function(N){m<-audit_moments(compact_eq[['Benchmark Baseline']],N)
  data.table(Grid=N,Moment=names(m),Value=m)}));fwrite(grids,file.path(adir,'grids.csv'))
 files<-c(inputs,'m1.R',if(final_only)'m1_final.rmd' else 'm1_compact.rmd','renv.lock')
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),hashes=setNames(lapply(files,function(f)if(file.exists(f))digest::digest(file=f,algo='sha256')else NA_character_),files),
  R=R.version.string,runtime_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),git_status=system2('git',c('status','--porcelain'),stdout=TRUE),packages=sapply(c('data.table','deSolve'),function(x)as.character(packageVersion(x))),randomness='None',
  targets=target,fitted_moments=fitted_names,scales=compact_scales,horizon=ahorizon,scenarios=scenarios,
  payoff_definition=if(final_only)'b = 0.05*p0; common baseline theta; policy feasibility imposed; raw overall log-wage SD target' else 'b = ratio * (p0 + population mean a + B/2), fixed after baseline calibration; literature-inspired transport, not NLSY79 identification',
  references=c('https://home.uchicago.edu/~shimer/wp/published/uv.pdf','https://web.stanford.edu/~rehall/Hall-Milgrom_AER_Sept_2008.pdf')),
  file.path(adir,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
 cat('Compact calibration finished\n')

 }
}

# Untargeted regression comparisons: frozen final calibration; no optimization.
if(validation_only){
 vd<-file.path(out,'final','untargeted');dir.create(vd,showWarnings=FALSE)
 frozen<-file.path(out,'final',c('equilibria.rds','target_inputs.rds','parameters.csv'))
 frozen_hash<-setNames(vapply(frozen,function(f)digest::digest(file=f,algo='sha256'),''),frozen)
 e<-readRDS(frozen[1])[['Benchmark Baseline']]
 saved<-readRDS(frozen[2])$wage
 d<-merge(saved[,.(id,year,Type)],panel,by=c('id','year'))
 stopifnot(nrow(d)==nrow(saved),!anyDuplicated(d[,.(id,year)]),all(d$size>0),all(is.finite(d$logw)),all(is.finite(d$logs)),all(d$large==(d$size>=100)),max(abs(d$logs-log(d$size)))<1e-10)
 d[,wt:=1/.N,by=id];d[,TypeFactor:=factor(Type,levels=1:5)]
 people<-unique(d[,.(id,Type)])
 # Linear WLS estimates with the same CR1 worker-clustered sandwich throughout.
 regress<-function(data,formula,term,inference=TRUE){
  mf<-model.frame(formula,data);X<-model.matrix(formula,mf);y<-model.response(mf);w<-data$wt
  stopifnot(qr(X)$rank==ncol(X),all(is.finite(y)),all(is.finite(w)),all(w>0))
  bread<-solve(crossprod(X,w*X));beta<-as.vector(bread%*%crossprod(X,w*y));k<-match(term,colnames(X));stopifnot(!is.na(k))
  result<-list(Estimate=beta[k])
  if(inference){
   score<-rowsum(X*(w*(y-as.vector(X%*%beta))),data$id);G<-nrow(score);N<-nrow(X);K<-ncol(X)
   V<-bread%*%crossprod(score)%*%bread*G/(G-1)*(N-1)/(N-K);se<-sqrt(V[k,k]);crit<-qt(.975,G-1)
   result<-c(result,list(SE=se,Lower=beta[k]-crit*se,Upper=beta[k]+crit*se,Observations=N,Workers=G))
  };result
 }
 # Model quadrature: conditional on employment within each type. Reweight type
 # shares to the empirical regression sample, rather than mixing weight schemes.
 model_distribution<-function(N,shares){
  qq<-seq(0,1,length.out=N);ee<-solve_eq(e$p,N)
  size<-e$p$M*Reduce('+',Map(function(t,mu)mu*t$n,ee$t,e$p$mu))
  cut<-if(min(size)>=100)0 else if(max(size)<100)1 else approx(size,qq,xout=100)$y
  rbindlist(lapply(1:5,function(g){t<-ee$t[[g]]
   # Integrate separately on each side of the discontinuous 100-worker indicator.
   rbindlist(lapply(list(c(0,cut),c(cut,1)),function(limits){
    if(diff(limits)<=0)return(NULL)
    q<-sort(unique(c(limits,qq[qq>limits[1]&qq<limits[2]])));dx<-diff(q)
    qw<-c(dx[1]/2,if(length(q)>2)(head(dx,-1)+tail(dx,-1))/2 else numeric(),tail(dx,1)/2)
    ns<-approx(qq,t$n,xout=q)$y;sz<-approx(qq,size,xout=q)$y
    data.table(Type=g,large=as.integer(mean(limits)>=cut),logs=log(sz),logw=log(approx(qq,t$w,xout=q)$y),
     hazard=approx(qq,t$h,xout=q)$y*(1-q),wt=qw*ns)
   }))
  }))[,wt:=wt/sum(wt)*shares[Type[1]],by=Type][,TypeFactor:=factor(Type,levels=1:5)]
 }
 shares<-d[,.(share=sum(wt)/sum(d$wt)),by=Type][order(Type),share]
 md<-model_distribution(3201L,shares);mc<-model_distribution(1601L,shares)
 spec<-list(
  list(1L,'Linear sorting slope',large~Type,'Type'),
  list(2L,'Log workplace-size slope',logs~Type,'Type'),
  list(9L,'Wage-size slope within types',logw~logs+TypeFactor,'logs'),
  list(8L,'Large-workplace wage premium',logw~large,'large'))
 result<-rbindlist(lapply(spec,function(s){a<-regress(d,s[[3]],s[[4]]);b<-regress(md,s[[3]],s[[4]],FALSE)$Estimate;coarse<-regress(mc,s[[3]],s[[4]],FALSE)$Estimate
  data.table(Number=s[[1]],Moment=s[[2]],Data=a$Estimate,SE=a$SE,Lower=a$Lower,Upper=a$Upper,Model=b,Difference=b-a$Estimate,
   Observations=a$Observations,Workers=a$Workers,GridChange=abs(b-coarse))}))
 # Annual event-rate regression is equivalent to a linear weekly EE indicator
 # regression with exposure weights, expressed in events per employed year.
 exposure<-merge(sp[split=='Training' & state=='E',.(Years=sum(weeks)/52,Events=sum(event=='EE')),by=id],people,by='id')
 stopifnot(all(exposure$Years>0),!anyDuplicated(exposure$id))
 exposure[,`:=`(rate=Events/Years,wt=Years)]
 ea<-regress(exposure,rate~Type,'Type')
 eshares<-exposure[,.(share=sum(Years)/sum(exposure$Years)),by=Type][order(Type),share]
 em<-model_distribution(3201L,eshares);ec<-model_distribution(1601L,eshares)
 # E[EE/dt|g,q]=h_g(q)(1-q); heteroskedastic event noise has mean zero.
 eb<-regress(em,hazard~Type,'Type',FALSE)$Estimate
 result<-rbind(result,data.table(Number=11L,Moment='EE mobility gradient',Data=ea$Estimate,SE=ea$SE,Lower=ea$Lower,Upper=ea$Upper,Model=eb,Difference=eb-ea$Estimate,
  Observations=ea$Observations,Workers=ea$Workers,GridChange=abs(eb-regress(ec,hazard~Type,'Type',FALSE)$Estimate)))
 result[,ModelInsideCI:=Model>=Lower & Model<=Upper]
 stopifnot(all(is.finite(result$Model)),max(result$GridChange)<1e-5)
 fwrite(result,file.path(vd,'comparisons.csv'))
 profile<-merge(d[,.(Workers=uniqueN(id),Large=weighted.mean(large,wt),LogSize=weighted.mean(logs,wt)),by=Type],
 md[,.(ModelLarge=weighted.mean(large,wt),ModelLogSize=weighted.mean(logs,wt)),by=Type],by='Type')
 fwrite(profile,file.path(vd,'type_profile.csv'))
 mobility<-merge(exposure[,.(Workers=.N,Years=sum(Years),Events=sum(Events),DataRate=sum(Events)/sum(Years)),by=Type],em[,.(ModelRate=weighted.mean(hazard,wt)),by=Type],by='Type')
 fwrite(mobility,file.path(vd,'mobility_by_type.csv'))
 fwrite(data.table(Sample=c('Wage/size common sample','EE exposure sample'),Observations=c(nrow(d),nrow(exposure)),Workers=c(uniqueN(d$id),nrow(exposure)),
  EmployedYears=c(NA,sum(exposure$Years)),EEEvents=c(NA,sum(exposure$Events))),file.path(vd,'sample.csv'))
 # Independent implementation check for empirical clustered estimates.
 if(requireNamespace('fixest',quietly=TRUE)){
  for(s in spec){f<-fixest::feols(s[[3]],data=d,weights=~wt,vcov=~id,notes=FALSE)
   a<-result[Number==s[[1]]];stopifnot(abs(coef(f)[s[[4]]]-a$Data)<1e-8,abs(sqrt(diag(vcov(f)))[s[[4]]]-a$SE)<1e-8)}
  f<-fixest::feols(rate~Type,data=exposure,weights=~wt,vcov=~id,notes=FALSE)
  stopifnot(abs(coef(f)['Type']-ea$Estimate)<1e-8,abs(sqrt(diag(vcov(f)))['Type']-ea$SE)<1e-8)
 }
 stopifnot(identical(frozen_hash,setNames(vapply(frozen,function(f)digest::digest(file=f,algo='sha256'),''),frozen)))
 files<-c(inputs,frozen,'m1.R','m1_final.rmd','renv.lock')
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),hashes=setNames(lapply(files,function(f)digest::digest(file=f,algo='sha256')),files),
  recalibration=FALSE,randomness='None',R=R.version.string,packages=sapply(c('data.table','deSolve','fixest'),function(x)as.character(packageVersion(x))),
  definitions=list(Q='Fixed earnings quintile rank 1-5',panel_weights='Equal total weight per worker; model type shares standardized to sample',mobility='Direct EE events per employed year, exposure-weighted; same model type exposure shares',intervals='CR1 worker clusters, t(G-1), conditional on fixed type labels and model parameters')),
  file.path(vd,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
 print(result);cat('Untargeted comparisons complete; frozen calibration unchanged\n')
}

# Focused two-type exercise: equal technologies, three jointly fitted moments.
# Rscript -e 'options(m1.minimal_only=TRUE); source("m1.R")'
if(minimal_only){
 library(fixest)
 md <- file.path(out,if(complementarity_only)'complementarity' else 'minimal')
 dir.create(md,recursive=TRUE,showWarnings=FALSE)
 minput <- 'data/derived/worker_effect_analysis.rds'
 wd <- readRDS(minput); pre <- copy(wd$pre)
 fm <- feols(lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|id+calendar,
             data=pre,notes=FALSE,warn=FALSE)
 al <- fixef(fm)$id
 persons <- pre[,.(Reports=.N,Employers=uniqueN(job)),by=id]
 persons[,raw:=unname(al[as.character(id)])];persons[,raw:=raw-mean(raw)]
 sig2 <- sum(resid(fm)^2)/(nrow(pre)-fm$nparams)
 tau2 <- max(0,mean(persons$raw^2)-mean(sig2/persons$Reports))
 persons[,score:=tau2/(tau2+sig2/Reports)*raw]
 persons[,score:=(score-mean(score))/sqrt(mean((score-mean(score))^2))]
 cutoff <- median(persons$score);persons[,High:=as.integer(score>cutoff)]
 d <- merge(copy(wd$post),persons[,.(id,score,High)],by='id')
 # Same frozen annual CPI-U observations as model.rmd. The first-stage year
 # effects already absorb deflation; level wage moments must be real dollars.
 cpi_min <- data.table(calendar=1994:2000,cpi=c(148.2,152.4,156.9,160.5,163,166.6,172.2))
 d[,lw:=lw+log(251.107/cpi_min$cpi[match(calendar,cpi_min$calendar)])]
 d[,wt:=1/.N,by=id];setorder(d,id,calendar,month)
 emp_share <- d[,sum(wt*High)/sum(wt)]
 mu <- c(mean(persons$High==0),mean(persons$High==1))
 size_target <- weighted.mean(d$large,d$wt)
 wquant <- function(x,w,prob){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=prob,rule=2)$y}
 weighted_cor <- function(x,y,w){w<-w/sum(w);x<-x-sum(x*w);y<-y-sum(y*w);sum(w*x*y)/sqrt(sum(w*x*x)*sum(w*y*y))}
 gap <- function(y,high,w)weighted.mean(y[high==1],w[high==1])-weighted.mean(y[high==0],w[high==0])
 mt <- c(UE=unname(rt['UE']),EE=unname(rt['EE']),Gap=gap(d$lw,d$High,d$wt))
 money_target <- wquant(exp(d$lw),d$wt,.5)
 fwrite(persons[,.(id,High,score,Reports,Employers)],file.path(md,'worker_types.csv'))
 fwrite(data.table(Sample=c('Preperiod wage histories','Later wage-size panel','Original training flow spells'),
  Observations=c(nrow(pre),nrow(d),nrow(sp[split=='Training'])),
  Workers=c(nrow(persons),uniqueN(d$id),uniqueN(sp[split=='Training',id]))),file.path(md,'sample.csv'))
 fwrite(d[,.(Workers=uniqueN(id),Observations=.N,MeanLogWage=weighted.mean(lw,wt),
  LargeShare=weighted.mean(large,wt),MeanLogSize=weighted.mean(logs,wt)),by=High],file.path(md,'data_groups.csv'))
 min_stats <- function(e,standardize=TRUE){
  p<-e$p;q<-e$t[[1]]$q;dq<-c(.5,rep(1,length(q)-2),.5)*diff(q)[1]
  sz<-p$M*Reduce('+',Map(function(t,mu)mu*t$n,e$t,p$mu))
  z<-rbindlist(lapply(1:2,function(j){t<-e$t[[j]];data.table(High=j-1L,lw=log(t$w),
   logs=log(sz),large=as.integer(sz>=100),q=q,effort=p$eps*t$J,
   wt=dq*t$n/sum(dq*t$n)*(if(standardize)c(1-emp_share,emp_share)[j]else p$mu[j]*(1-t$u)))}))
  z[,wt:=wt/sum(wt)]
  # Integrate the indicator via the rank cutoff, avoiding discrete threshold noise.
  cut<-if(min(sz)>=100)0 else if(max(sz)<100)1 else approx(sz,q,100)$y
  lg<-vapply(e$t,function(t)(1-cut)*exp(approx(q,cumtrap(q,t$h/t$d),cut)$y),0.)
  rr<-metrics(e)$row
  v<-c(UE=rr$UE,EE=rr$EE,Gap=gap(z$lw,z$High,z$wt),
   Median=wquant(exp(z$lw),z$wt,.5),SDlog=sqrt(weighted.mean((z$lw-weighted.mean(z$lw,z$wt))^2,z$wt)),
   P10=wquant(exp(z$lw),z$wt,.1),P90=wquant(exp(z$lw),z$wt,.9),
   LargeGap=lg[2]-lg[1],LogSizeGap=gap(z$logs,z$High,z$wt),
   WageSize=unname(coef(lm(lw~logs+factor(High),data=z,weights=wt))['logs']),
   WagePremium=gap(z$lw,z$large,z$wt),MeanWage=weighted.mean(exp(z$lw),z$wt),
   LogSizeSD=sqrt(weighted.mean((z$logs-weighted.mean(z$logs,z$wt))^2,z$wt)),
   ActiveLow=weighted.mean(z[High==0,effort],z[High==0,wt]),
   ActiveHigh=weighted.mean(z[High==1,effort],z[High==1,wt]),
   U=rr$U,EEGap=rr$EEGap)
  list(m=v,z=z)
 }
 make_min <- function(v,B=1,b=.4,complementarity=0){
  list(lu=exp(v[1]),le=exp(v[1]),eps=exp(v[2]),a=c(0,exp(v[3])),
   mu=mu,p0=1,B=B,b=b,delta=unname(rt['EU']),rho=.05,kU=1,kE=1,M=100,
   complementarity=complementarity)
 }
 fit_min <- function(start,B=1,b=.4,N=121L,maxit=650L,complementarity=0){
  obj<-function(v,ret=FALSE){
   if(any(!is.finite(v))||any(v< -14)||any(v>10))return(if(ret)NULL else 1e5+sum(v^2))
   e<-tryCatch(solve_eq(make_min(v,B,b,complementarity),N,check=FALSE),error=function(e)NULL)
   if(is.null(e)||any(vapply(e$t,function(t)min(t$w)<=0,TRUE)))return(if(ret)NULL else 1e5+sum(v^2))
   rr<-metrics(e)$row
   gm<-vapply(e$t,function(t)trap(t$q,t$n*log(t$w))/trap(t$q,t$n),0.)
   mm<-c(UE=rr$UE,EE=rr$EE,Gap=gm[2]-gm[1])
   loss<-sum(log(mm/mt)^2)
   if(ret)return(list(e=e,m=mm,loss=loss,par=v))
   loss
  }
  opt<-optim(start,obj,method='Nelder-Mead',control=list(maxit=maxit,reltol=1e-10))
  z<-obj(opt$par,TRUE);if(is.null(z))return(list(loss=Inf))
  c(z,list(convergence=opt$convergence,evaluations=opt$counts))
 }
 settings<-data.table(Case=c('Benchmark','FirmRangeHalf','FirmRangeDouble','PayoffLow'),
                      B=c(1,.5,2,1),b=c(.4,.4,.4,.2),complementarity=0)
 if(complementarity_only)settings<-data.table(Case=c('Benchmark','Multiplicative','Kappa3','Kappa10','Kappa30','Kappa100'),
  B=1,b=.4,complementarity=c(0,1,3,10,30,100))
 fitted<-list();starts<-list(log(c(.03,.3,1)),log(c(.1,.2,2)),log(c(.005,1,.5)))
 use_min_cache<-isTRUE(getOption('m1.minimal_cached',FALSE))
 if(use_min_cache)fitted<-readRDS(file.path(md,'fits.rds'))
 for(i in if(use_min_cache)integer() else seq_len(nrow(settings))){
  ss<-settings[i];trials<-list()
  these<-if(i==1)starts else list(fitted$Benchmark$par)
  if(complementarity_only){
   these<-if(i==1)list(readRDS('output/m1/minimal/fits.rds')$Benchmark$par) else list(fitted[[i-1]]$par)
   if(ss$complementarity%in%c(1,100)){
    alternate<-readRDS('output/m1/minimal/fits.rds')$Benchmark$par
    alternate[3]<-alternate[3]-log1p(ss$complementarity)
    these<-c(these,list(alternate))
   }
  }
  for(j in seq_along(these)){
   trials[[j]]<-fit_min(these[[j]],ss$B,ss$b,complementarity=ss$complementarity)
   cat('Minimal',ss$Case,'start',j,'loss',trials[[j]]$loss,'\n');flush.console()
  }
  best<-trials[[which.min(vapply(trials,function(z)z$loss,0.))]]
  if(!is.finite(best$loss))stop('No regular candidate: ',ss$Case)
  z<-fit_min(best$par,ss$B,ss$b,N=801L,maxit=350L,complementarity=ss$complementarity)
  fitted[[ss$Case]]<-z;saveRDS(fitted,file.path(md,'fits.rds'))
  cat('Minimal refined',ss$Case,'loss',z$loss,'parameters',exp(z$par),'\n');print(z$m);flush.console()
 }
 saveRDS(list(targets=mt,settings=settings,money=money_target,large=size_target,emp_share=emp_share,
              mu=mu,cutoff=cutoff),file.path(md,'target_inputs.rds'))
}

if(minimal_only){
 # Freeze the attempted validation set before reading its model predictions.
 # These comparisons do not enter fit_min or choose among sensitivity cases.
 emp_model <- function(form,term,dd=d){
  ff<-feols(form,data=dd,weights=~wt,vcov=~id,notes=FALSE,warn=FALSE)
  ci<-confint(ff,parm=term,level=.95)
  c(Data=unname(coef(ff)[term]),SE=unname(sqrt(diag(vcov(ff)))[term]),
    Lower=as.numeric(ci[1,1]),Upper=as.numeric(ci[1,2]),Observations=nobs(ff),Workers=uniqueN(dd$id))
 }
 data_rows<-rbindlist(lapply(list(
  list('LargeGap','Large-workplace high-low gap',large~High,'High'),
  list('LogSizeGap','Log-size high-low gap',logs~High,'High'),
  list('WageSize','Within-type wage-size slope',lw~logs+factor(High),'logs'),
  list('WagePremium','Large-workplace wage premium',lw~large,'large')),
  function(s)cbind(data.table(Key=s[[1]],Moment=s[[2]]),as.data.table(as.list(emp_model(s[[3]],s[[4]]))))))
 exposure<-merge(sp[split=='Training'&state=='E',.(Events=sum(event=='EE'),Years=sum(weeks)/52),by=id],
                 persons[,.(id,High)],by='id')
 exposure[,`:=`(rate=Events/Years,wt=Years)]
 data_rows<-rbind(data_rows,cbind(data.table(Key='EEGap',Moment='EE high-low annual rate gap'),
  as.data.table(as.list(emp_model(rate~High,'High',exposure)))))
 # Different-employer two-year pairs: same conditioning on both sides.
 pairs<-copy(d)
 pairs[,`:=`(priorw=shift(lw),priorjob=shift(job),priorcal=shift(calendar+month/12)),by=id]
 pairs[,horizon:=calendar+month/12-priorcal]
 pairs<-pairs[between(horizon,1.5,2.5)&job!=priorjob];pairs[,wt:=1/.N,by=id]
 horizon<-weighted.mean(pairs$horizon,pairs$wt)
 pred_pairs<-function(e,N=400L){
  q<-(seq_len(N)-.5)/N;parts<-list()
  for(j in 1:2){t<-e$t[[j]];h<-approx(t$q,t$h,q)$y;lw<-log(approx(t$q,t$w,q)$y)
   n<-approx(t$q,t$n,q)$y;n<-n/sum(n)
   # Matrix-free uniformization of the U + N employer-rank generator.
   rate<-max(t$hu,e$p$delta+max(h));gen<-function(f){
    fu<-f[1,];fe<-f[-1,,drop=FALSE]
    tailf<-apply(fe,2,function(x)rev(cumsum(rev(x)))-x)/N
    rbind(t$hu*(colMeans(fe)-fu),e$p$delta*(matrix(fu,N,ncol(fe),byrow=TRUE)-fe)+
     h*(tailf-((N-seq_len(N))/N)*fe))
   }
   f<-cbind(c(0,rep(1,N)),c(0,lw),c(0,lw^2));res<-dpois(0,rate*horizon)*f
   for(k in seq_len(qpois(1-1e-13,rate*horizon))){f<-f+gen(f)/rate;res<-res+dpois(k,rate*horizon)*f}
   same<-exp(-(e$p$delta+h*(1-q))*horizon)
   P<-res[-1,1]-same;Y<-res[-1,2]-same*lw;Y2<-res[-1,3]-same*lw^2
   # Standardize to observed type shares among eligible pairs, not entry shares.
   w<-n/sum(n*P)*sum(pairs[High==j-1,wt])/sum(pairs$wt)
   parts[[j]]<-c(sum(w*P),sum(w*lw*P),sum(w*Y),sum(w*lw^2*P),sum(w*Y2),sum(w*lw*Y))
  }
  v<-Reduce('+',parts);v<-v/v[1]
  c(SwitchCorrelation=(v[6]-v[2]*v[3])/sqrt((v[4]-v[2]^2)*(v[5]-v[3]^2)),
    SwitchGrowth=v[3]-v[2])
 }
 # Worker bootstrap for nonlinear descriptive statistics; type labels fixed.
 stat_data<-function(dd,pp){
  lwbar<-weighted.mean(dd$lw,dd$wt);lsbar<-weighted.mean(dd$logs,dd$wt)
  c(SDlog=sqrt(weighted.mean((dd$lw-lwbar)^2,dd$wt)),
    P10=wquant(exp(dd$lw),dd$wt,.1),P90=wquant(exp(dd$lw),dd$wt,.9),
    LogSizeSD=sqrt(weighted.mean((dd$logs-lsbar)^2,dd$wt)),
    SwitchCorrelation=weighted_cor(pp$priorw,pp$lw,pp$wt),
    SwitchGrowth=weighted.mean(pp$lw-pp$priorw,pp$wt))
 }
 bseed<-20261101L;set.seed(bseed);ids<-unique(d$id);Bboot<-399L
 point<-stat_data(d,pairs);boots<-matrix(NA_real_,Bboot,length(point),dimnames=list(NULL,names(point)))
 for(bb in seq_len(Bboot)){
  mult<-data.table(id=sample(ids,length(ids),replace=TRUE))[,.(mult=.N),by=id]
  dd<-merge(d,mult,by='id');dd[,wt:=wt*mult]
  pp<-merge(pairs,mult,by='id');pp[,wt:=wt*mult]
  boots[bb,]<-stat_data(dd,pp)
 }
 ci<-apply(boots,2,quantile,c(.025,.975));nl<-data.table(Key=names(point),Moment=c('Log-wage SD',
  'Hourly wage P10 (2018 dollars)','Hourly wage P90 (2018 dollars)','Log-size SD',
  'Two-year different-employer wage correlation','Two-year different-employer wage growth'),
  Data=as.numeric(point),SE=apply(boots,2,sd),Lower=ci[1,],Upper=ci[2,],
  Observations=c(rep(nrow(d),4),rep(nrow(pairs),2)),Workers=c(rep(uniqueN(d$id),4),rep(uniqueN(pairs$id),2)))
 data_rows<-rbind(data_rows,nl)
 # Truly held-out workers for flows; normal approximation to event counts.
 heldout<-rbindlist(lapply(c('UE','EE'),function(ev){origin<-if(ev=='UE')'U' else 'E'
  ss<-sp[split=='Validation'&state==origin];evs<-sum(ss$event==ev);yrs<-sum(ss$weeks)/52
  dt<-ss[,.(events=sum(event==ev),years=sum(weeks)/52),by=id];rr<-evs/yrs
  se<-sqrt(nrow(dt)/(nrow(dt)-1)*sum((dt$events-rr*dt$years)^2))/yrs
  data.table(Key=paste0('Validation',ev),Moment=paste('Held-out',ev,'annual rate'),Data=rr,SE=se,
   Lower=rr-qt(.975,nrow(dt)-1)*se,Upper=rr+qt(.975,nrow(dt)-1)*se,
   Observations=nrow(ss),Workers=nrow(dt))
 }))
 data_rows<-rbind(data_rows,heldout)
 eqs<-list();fits_out<-parameters<-validation<-checks<-mechanism<-list();cfout<-list();profiles<-list()
 for(nm in names(fitted)){
  raw<-fitted[[nm]];p<-raw$e$p;e<-solve_eq(p,3201L)
  money<-money_target/min_stats(e)$m['Median']
  p$a<-p$a*money;p$p0<-p$p0*money;p$B<-p$B*money;p$b<-p$b*money;p$eps<-p$eps/money
  e<-solve_eq(p,3201L);q<-e$t[[1]]$q
  cut<-uniroot(function(x)sum(c(1-emp_share,emp_share)*vapply(e$t,function(t)
    (1-x)*exp(approx(q,cumtrap(q,t$h/t$d),x)$y),0.))-size_target,c(0,1),tol=1e-11)$root
  unscaled_size<-Reduce('+',Map(function(t,mu)mu*t$n,e$t,p$mu))
  e$p$M<-100/approx(q,unscaled_size,cut)$y;p<-e$p;eqs[[nm]]<-e
  ms<-min_stats(e)$m;ms<-c(ms,pred_pairs(e,800L),ValidationUE=ms['UE'],ValidationEE=ms['EE'])
  names(ms)[names(ms)=='ValidationUE.UE']<-'ValidationUE';names(ms)[names(ms)=='ValidationEE.EE']<-'ValidationEE'
  rr<-copy(data_rows);rr[,`:=`(Case=nm,Model=as.numeric(ms[Key]))]
  rr[,`:=`(Difference=Model-Data,InsideCI=Model>=Lower&Model<=Upper)]
  validation[[nm]]<-rr
  fits_out[[nm]]<-data.table(Case=nm,Target=c(names(mt),'Median','LargeShare','EU'),
    Data=c(mt,money_target,size_target,rt['EU']),
    Model=c(ms[names(mt)],ms['Median'],sum(c(1-emp_share,emp_share)*c(metrics(e)$row$LargeLow,metrics(e)$row$LargeHigh)),p$delta))
  parameters[[nm]]<-data.table(Case=nm,lambda=p$le,theta=p$eps,A=p$a[2],FirmMin=p$p0,FirmRange=p$B,
    Complementarity=if(is.null(p$complementarity))0 else p$complementarity,
    b=p$b,rho=p$rho,delta=p$delta,M=p$M,WorkerHighShare=p$mu[2],MoneyScale=money,
    Loss=raw$loss,Convergence=raw$convergence)
  # Inspect the whole continuation, rather than invoking a local theorem at a distant point.
  for(fr in seq(0,1,length.out=11)){
   cp<-p;cp$eps<-p$eps*fr;ce<-solve_eq(cp,1601L)
   vv<-verify(ce);vv[,`:=`(Case=nm,Fraction=fr,MinValueSlopeGap=min(ce$t[[2]]$vp-ce$t[[1]]$vp),
    MinInteriorContactGap=min((ce$t[[2]]$h-ce$t[[1]]$h)[-length(ce$t[[1]]$q)]),
    MinGainGap=min((ce$t[[2]]$J-ce$t[[1]]$J)[-length(ce$t[[1]]$q)]),
    MinRankSurvivalGap=min(((1-ce$t[[1]]$q)*(exp(cumtrap(ce$t[[2]]$q,ce$t[[2]]$h/ce$t[[2]]$d))-
     exp(cumtrap(ce$t[[1]]$q,ce$t[[1]]$h/ce$t[[1]]$d))))[-c(1,length(ce$t[[1]]$q))]),
    MinWage=min(vapply(ce$t,function(t)min(t$w),0.)))]
   checks[[length(checks)+1]]<-vv
  }
  fine<-verify(e);fine[,`:=`(Case=nm,Fraction=1,Grid=3201L,
    MinValueSlopeGap=min(e$t[[2]]$vp-e$t[[1]]$vp),
    MinInteriorContactGap=min((e$t[[2]]$h-e$t[[1]]$h)[-length(e$t[[1]]$q)]),
    MinGainGap=min((e$t[[2]]$J-e$t[[1]]$J)[-length(e$t[[1]]$q)]),
    MinRankSurvivalGap=min(((1-e$t[[1]]$q)*(exp(cumtrap(e$t[[2]]$q,e$t[[2]]$h/e$t[[2]]$d))-
     exp(cumtrap(e$t[[1]]$q,e$t[[1]]$h/e$t[[1]]$d))))[-c(1,length(e$t[[1]]$q))]),
    MinWage=min(vapply(e$t,function(t)min(t$w),0.)))]
  checks[[length(checks)+1]]<-fine
  coarse<-solve_eq(p,1601L);change<-max(abs(min_stats(coarse)$m-min_stats(e)$m),na.rm=TRUE)
  pzero<-p;pzero$eps<-0;ezero<-solve_eq(pzero,1601L)
  m0error<-max(vapply(1:2,function(j)max(abs(ezero$t[[j]]$w-
    analytic(type_parameters(pzero,pzero$a[j]),pzero$a[j],ezero$t[[j]]$q)$w)),0.))
  stopifnot(m0error<1e-5)
  mechanism[[nm]]<-data.table(Case=nm,ActiveLow=ms['ActiveLow'],ActiveHigh=ms['ActiveHigh'],
    LargeGap=ms['LargeGap'],LogSizeGap=ms['LogSizeGap'],MaxMomentGridChange=change,
    PairCorrelationGridChange=abs(pred_pairs(e,400L)['SwitchCorrelation']-ms['SwitchCorrelation']),
    M0WageError=m0error)
  # No search and lower costs hold productivity, payoff, contacts and firm mass fixed.
  for(scenario in c('Baseline','NoActiveSearch','CheaperSearch25')){
   cp<-p;if(scenario=='NoActiveSearch')cp$eps<-0
   if(scenario=='CheaperSearch25')cp$eps<-cp$eps/.75
   ce<-tryCatch(solve_eq(cp,3201L),error=function(e)NULL)
   if(is.null(ce)){cfout[[length(cfout)+1]]<-data.table(Case=nm,Scenario=scenario,Status='No regular solution');next}
   cv<-verify(ce);cm<-min_stats(ce,standardize=FALSE)$m
   baseV<-sum(p$mu*vapply(e$t,function(t)t$u*t$U+trap(t$q,t$n*t$V),0.))
   newV<-sum(p$mu*vapply(1:2,function(j)e$t[[j]]$u*ce$t[[j]]$U+
    trap(e$t[[j]]$q,e$t[[j]]$n*ce$t[[j]]$V),0.))
   cfout[[length(cfout)+1]]<-data.table(Case=nm,Scenario=scenario,Status='Regular',
    UE=cm['UE'],EE=cm['EE'],U=cm['U'],ActiveLow=cm['ActiveLow'],ActiveHigh=cm['ActiveHigh'],
    LargeGap=cm['LargeGap'],MeanWage=cm['MeanWage'],MedianWage=cm['Median'],
    WorkerValueChange=100*(newV/baseV-1),MinDenominator=min(cv$Denominator),
    MaxBellman=max(cv$Bellman),MaxProfitGain=max(cv$ProfitGain))
  }
  profiles[[nm]]<-rbindlist(lapply(1:2,function(j){t<-e$t[[j]];ix<-seq(1,3201,by=16)
    data.table(Case=nm,Type=c('Low','High')[j],Rank=t$q[ix],Wage=t$w[ix],
     ActiveSearch=p$eps*t$J[ix],Density=t$n[ix]/(1-t$u),
     Size=p$M*(p$mu[1]*e$t[[1]]$n[ix]+p$mu[2]*e$t[[2]]$n[ix]))}))
 }
 checks<-rbindlist(checks,fill=TRUE);checks[is.na(Grid),Grid:=1601L]
 stopifnot(min(checks$Denominator)>0,min(checks$ShootingDerivative)>0,min(checks$MinWage)>0,
  min(checks$MinInteriorContactGap)> -1e-12,min(checks$MinGainGap)> -1e-10,
  min(checks$MinRankSurvivalGap)> -1e-10,
  max(checks$Mass)<1e-3,max(checks$Bellman)<.01,max(checks$ProfitGain)<1e-4)
 # Value-slope ordering is sufficient, not necessary, for integrated gain
 # ordering. Retain its failures in complementary cases; directly verify gains,
 # efforts and stochastic dominance rather than silently claiming the local
 # value-slope argument covers arbitrary calibrated complementarity.
 if(!complementarity_only)stopifnot(min(checks$MinValueSlopeGap)>0)
 # Local target Jacobian: reports sensitivity, not a claim of global identification.
 z<-fitted$Benchmark;h<-1e-4;J<-sapply(1:3,function(j){v1<-v0<-z$par;v1[j]<-v1[j]+h;v0[j]<-v0[j]-h
  getm<-function(v){e<-solve_eq(make_min(v),801L,FALSE);r<-metrics(e)$row
   gm<-vapply(e$t,function(t)trap(t$q,t$n*log(t$w))/trap(t$q,t$n),0.)
   log(c(UE=r$UE,EE=r$EE,Gap=diff(gm)))};(getm(v1)-getm(v0))/(2*h)})
 colnames(J)<-c('Log lambda','Log theta','Log worker gap')
 fwrite(data.table(Moment=rownames(J),J),file.path(md,'jacobian.csv'))
 for(obj in c('fits_out','parameters','validation','mechanism','cfout','profiles')){
  ff<-switch(obj,fits_out='fit',cfout='counterfactuals',obj)
  fwrite(rbindlist(get(obj),fill=TRUE),file.path(md,paste0(ff,'.csv')))
 }
 fwrite(checks,file.path(md,'checks.csv'));saveRDS(eqs,file.path(md,'equilibria.rds'))
 fwrite(data.table(Horizon=horizon,Pairs=nrow(pairs),Workers=uniqueN(pairs$id),
   BootstrapDraws=Bboot,JacobianCondition=kappa(J,exact=TRUE)),file.path(md,'diagnostics.csv'))
 frozen_files<-c('output/m1/final/equilibria.rds','output/m1/final/parameters.csv')
 allfiles<-c(inputs,minput,'m1.R','m1_minimal.rmd','renv.lock',frozen_files)
 allfiles<-allfiles[file.exists(allfiles)]
 git<-function(args)tryCatch(suppressWarnings(system2('git',args,stdout=TRUE,stderr=FALSE)),error=function(e)NA_character_)
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),
  hashes=setNames(lapply(allfiles,function(f)digest::digest(file=f,algo='sha256')),allfiles),
  R=R.version.string,OS=Sys.info()[c('sysname','release','machine')],
  packages=sapply(c('data.table','deSolve','fixest','digest','jsonlite'),function(x)as.character(packageVersion(x))),
  git_commit=git(c('rev-parse','HEAD')),git_dirty=length(git(c('status','--porcelain')))>0,
  seed=bseed,bootstrap=Bboot,intervals='Conditional on first-stage types; worker CR1 or worker percentile bootstrap; not calibration uncertainty',
  fitting='Three positive targets, squared log ratios; fixed cases chosen before validation; no validation selection',
  CPI=list(series='CUUR0000SA0',vintage='January 2024 historical table',frequency='annual average',adjustment='NSA',
    reference='1982-84=100',real_units='2018 dollars',base=251.107,values=cpi_min),
  identification='Common passive rate and common search-cost technology across types and employment states; three conditional fitted parameters',
  upstream_rebuild='rmarkdown::render("portability_sorting.rmd"); rmarkdown::render("model.rmd")'),
  file.path(md,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
 print(rbindlist(parameters));print(rbindlist(validation)[Case=='Benchmark']);cat('Minimal exercise complete\n')
}

# Redesigned equal-technology calibration. Earlier numerical outputs are preserved.
# Rscript -e 'options(m1.redesign_only=TRUE);source("m1.R")'
if(redesign_only){
 library(fixest)
 type_quantile<-getOption('m1.type_quantile',.5)
 type_scheme<-match.arg(getOption('m1.type_scheme','split'),c('split','tails','quintiles'))
 stopifnot(length(type_quantile)==1L,is.finite(type_quantile),type_quantile>0,type_quantile<1)
 od<-file.path(out,if(literature_floor)'literature_floor' else if(literature_only)'literature' else 'redesign')
 if(type_scheme!='split')od<-file.path(od,type_scheme) else if(type_quantile!=.5)od<-file.path(od,sprintf('cutoff_%02d',round(100*type_quantile)))
 if(!is.null(getOption('m1.run_label')))od<-file.path(od,getOption('m1.run_label'))
 dir.create(od,recursive=TRUE,showWarnings=FALSE)
 wd<-readRDS('data/derived/worker_effect_analysis.rds');pre<-copy(wd$pre)
 fm<-feols(lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|id+calendar,data=pre,notes=FALSE)
 al<-fixef(fm)$id;persons<-pre[,.(Reports=.N),by=id]
 persons[,raw:=unname(al[as.character(id)])];persons[,raw:=raw-mean(raw)]
 sig2<-sum(resid(fm)^2)/(nrow(pre)-fm$nparams)
 tau2<-max(0,mean(persons$raw^2)-mean(sig2/persons$Reports))
 persons[,score:=tau2/(tau2+sig2/Reports)*raw]
 type_cutoff<-unname(quantile(persons$score,type_quantile,type=7))
 persons[,High:=as.integer(score>type_cutoff)]
 if(type_scheme=='tails'){
  bounds<-quantile(persons$score,c(.25,.75),type=7)
  persons<-persons[score<=bounds[1]|score>bounds[2]]
  persons[,High:=as.integer(score>bounds[2])]
 }
 if(type_scheme=='quintiles')persons[,High:=findInterval(score,quantile(score,c(.2,.4,.6,.8),type=7),left.open=TRUE)]
 type_support<-persons[,.(Score=mean(score)),by=High][order(High)]
 support<-(type_support$Score-min(type_support$Score))/diff(range(type_support$Score))
 K<-length(support)
 stopifnot(K==if(type_scheme=='quintiles')5L else 2L)
 type_support[,RelativeProductivity:=support]
 fwrite(type_support,file.path(od,'type_support.csv'))
 d<-merge(copy(wd$post),persons[,.(id,High)],by='id')
 # Private-sector job and interview-month overlap with verified weekly spells.
 epoch<-as.Date('1977-12-31')
 d[,obs:=.I];d[,firstdate:=as.Date(sprintf('%04d-%02d-01',calendar,month))]
 d[,lastdate:=as.Date(format(firstdate+32,'%Y-%m-01'))-1]
 d[,`:=`(lo=floor(as.numeric(firstdate-epoch)/7),hi=ceiling(as.numeric(lastdate-epoch)/7))]
 links<-merge(d[,.(id,job,obs,lo,hi)],sp[state=='E',.(id,job,startweek,endweek)],by=c('id','job'),allow.cartesian=TRUE)
 keep<-unique(links[startweek<=hi & endweek>=lo,obs]);d<-d[obs%in%keep]
 d[,wt:=1/.N,by=id];setorder(d,id,calendar,month)
 cpi<-c(148.2,152.4,156.9,160.5,163,166.6,172.2)
 d[,real_lw:=lw+log(251.107/cpi[calendar-1993])]
 # Remove observed time/experience/job-category differences, retaining worker effects.
 adjust<-function(dd){
  ff<-feols(real_lw~experience+experience2+factor(occ)+factor(ind)+factor(region)|calendar,
    data=dd,weights=~wt,notes=FALSE,warn=FALSE)
  resid(ff)+weighted.mean(dd$real_lw,dd$wt)
 }
 d[,lw:=adjust(d)]
 sf<-copy(sp[id%in%d$id]);last<-floor(as.numeric(as.Date('2000-12-31')-epoch)/7)
 sf<-sf[startweek<=last];sf[endweek>last,`:=`(endweek=last,event='Censored')]
 sf[,weeks:=endweek-startweek+1];rt2<-rates(sf)
 mu<-persons[id%in%d$id,.N,by=High][order(High)]$N;mu<-mu/sum(mu)
 fwrite(persons[id%in%d$id,.(Workers=.N),by=High],file.path(od,'type_counts.csv'))
 es<-d[,.(Weight=sum(wt)),by=High][order(High)]$Weight;es<-es/sum(es)
 wq<-function(x,w,p){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=p,rule=2)$y}
 covw<-function(x,y,w)weighted.mean((x-weighted.mean(x,w))*(y-weighted.mean(y,w)),w)
 gap2<-function(x,g,w)weighted.mean(x[g==max(g)],w[g==max(g)])-weighted.mean(x[g==min(g)],w[g==min(g)])
 pairs<-copy(d);pairs[,`:=`(priorw=shift(lw),priorjob=shift(job),priorcal=shift(calendar+month/12)),by=id]
 pairs[,horizon:=calendar+month/12-priorcal]
 pairs<-pairs[between(horizon,1.5,2.5)&job!=priorjob];pairs[,wt:=1/.N,by=id]
 # Exposure-weighted group rates, using the same worker universe and years.
 ff<-merge(sf[,.(id,state,event,weeks)],persons[,.(id,High)],by='id')
 er<-ff[state=='E',.(rate=sum(event=='EE')/(sum(weeks)/52)),by=High]
 datastats<-function(dd,pp){
  sdw<-function(x,w)sqrt(covw(x,x,w))
  c(UE=rt2['UE'],EE=rt2['EE'],Covariance=covw(pp$priorw,pp$lw,pp$wt),
    LogSizeSD=sdw(dd$logs,dd$wt),LowerRatio=wq(exp(dd$lw),dd$wt,.1)/wq(exp(dd$lw),dd$wt,.5),
    Median=wq(exp(dd$lw),dd$wt,.5),LargeShare=weighted.mean(dd$large,dd$wt),EU=rt2['EU'],
    LargeGap=gap2(dd$large,dd$High,dd$wt),LogSizeGap=gap2(dd$logs,dd$High,dd$wt),
    WageSize=coef(lm(lw~logs+factor(High),dd,weights=wt))['logs'],
    WagePremium=gap2(dd$lw,dd$large,dd$wt),WageSD=sdw(dd$lw,dd$wt),
    UpperRatio=wq(exp(dd$lw),dd$wt,.9)/wq(exp(dd$lw),dd$wt,.5),
    SwitchCorrelation=covw(pp$priorw,pp$lw,pp$wt)/(sdw(pp$priorw,pp$wt)*sdw(pp$lw,pp$wt)),
    SwitchGrowth=weighted.mean(pp$lw-pp$priorw,pp$wt),TypeWageGap=gap2(dd$lw,dd$High,dd$wt),
    EEGap=er[High==K-1,rate]-er[High==0,rate])
 }
 clean_names<-function(x){names(x)<-sub('\\..*$','',names(x));x}
 target<-clean_names(datastats(d,pairs));keys<-if(literature_floor)c('EE','Covariance') else if(literature_only)c('UE','EE','Covariance') else c('UE','EE','Covariance','LogSizeSD','LowerRatio')
 # Conditional on the observed type mix and full distribution of pair horizons.
 pairmom<-function(e,N=100L){
  q<-(seq_len(N)-.5)/N;parts<-list()
  for(j in seq_len(K)){t<-e$t[[j]];h<-approx(t$q,t$h,q)$y;lw<-log(approx(t$q,t$w,q)$y)
   n<-approx(t$q,t$n,q)$y;n<-n/sum(n);pt<-pairs[High==j-1]
   hw<-pt$wt/sum(pt$wt);T<-pt$horizon;rate<-max(t$hu,e$p$delta+max(h))
   gen<-function(f){fu<-f[1,];fe<-f[-1,,drop=FALSE]
    tailf<-apply(fe,2,function(x)rev(cumsum(rev(x)))-x)/N
    rbind(t$hu*(colMeans(fe)-fu),e$p$delta*(matrix(fu,N,ncol(fe),byrow=TRUE)-fe)+h*(tailf-(1-seq_len(N)/N)*fe))}
   f<-cbind(c(0,rep(1,N)),c(0,lw),c(0,lw^2));res<-sum(hw*dpois(0,rate*T))*f
   for(k in seq_len(qpois(1-1e-12,rate*max(T)))){f<-f+gen(f)/rate;res<-res+sum(hw*dpois(k,rate*T))*f}
   same<-vapply(e$p$delta+h*(1-q),function(x)sum(hw*exp(-x*T)),0.)
   P<-res[-1,1]-same;Y<-res[-1,2]-same*lw;Y2<-res[-1,3]-same*lw^2
   w<-n/sum(n*P)*sum(pt$wt)/sum(pairs$wt)
   parts[[j]]<-c(sum(w*P),sum(w*lw*P),sum(w*Y),sum(w*lw^2*P),sum(w*Y2),sum(w*lw*Y))
  };v<-Reduce('+',parts);v<-v/v[1];co<-v[6]-v[2]*v[3]
  c(Covariance=co,SwitchCorrelation=co/sqrt((v[4]-v[2]^2)*(v[5]-v[3]^2)),SwitchGrowth=v[3]-v[2])
 }
 modelmom<-function(e,Npair=100L){
  p<-e$p;q<-e$t[[1]]$q;dq<-c(.5,rep(1,length(q)-2),.5)*diff(q)[1]
  sz<-p$M*Reduce('+',Map(function(t,m)m*t$n,e$t,p$mu))
  z<-if(literature_only)NULL else rbindlist(lapply(seq_len(K),function(j){t<-e$t[[j]];data.table(High=j-1,lw=log(t$w),logs=log(sz),
   wt=dq*t$n/sum(dq*t$n)*es[j])}))
  if(literature_only){
   qm<-(head(q,-1)+tail(q,-1))/2
   z<-rbindlist(lapply(seq_len(K),function(j){t<-e$t[[j]];nn<-approx(q,t$n,qm)$y
    data.table(High=j-1,lw=log(approx(q,t$w,qm)$y),logs=log(approx(q,sz,qm)$y),wt=nn/sum(nn)*es[j])}))
  }
  surv<-function(x)vapply(e$t,function(t)(1-x)*exp(approx(q,cumtrap(q,t$h/t$d),x)$y),0.)
  cut<-uniroot(function(x)sum(es*surv(x))-target['LargeShare'],c(0,1),tol=1e-11)$root
  lg<-surv(cut);M<-100/approx(q,sz/p$M,cut)$y
  z[,logs:=logs+log(M/p$M)];z[,large:=as.integer(logs>=log(100))]
  med<-wq(exp(z$lw),z$wt,.5);r<-metrics(e)$row
  mm<-c(UE=r$UE,EE=r$EE,LogSizeSD=sqrt(covw(z$logs,z$logs,z$wt)),
    LowerRatio=wq(exp(z$lw),z$wt,.1)/med,Median=med,LargeShare=sum(es*lg),EU=p$delta,
    LargeGap=tail(lg,1)-lg[1],LogSizeGap=gap2(z$logs,z$High,z$wt),
    WageSize=coef(lm(lw~logs+factor(High),z,weights=wt))['logs'],
    WagePremium=gap2(z$lw,z$large,z$wt),WageSD=sqrt(covw(z$lw,z$lw,z$wt)),
    UpperRatio=wq(exp(z$lw),z$wt,.9)/med,TypeWageGap=gap2(z$lw,z$High,z$wt),EEGap=r$EEGap,
    pairmom(e,Npair))
  list(m=clean_names(mm),M=M)
 }
 makep<-function(v)list(lu=exp(v[1]),le=exp(v[1]),eps=exp(v[2]),a=support*exp(v[3]),
  p0=1,B=exp(v[4]),b=plogis(v[5]),rho=.048,delta=unname(rt2['EU']),mu=mu,kU=1,kE=1,M=1)
 if(literature_only)makep<-function(v)list(lu=exp(v[1]),le=exp(v[1]),eps=exp(v[2]),a=support*exp(v[3]),
  p0=1,B=9,b=0,rho=-log(.95),delta=unname(rt2['EU']),mu=mu,kU=1,kE=1,M=1,firm_family='MPV2016')
 if(literature_floor)makep<-function(v)list(lu=.01,le=.01,eps=exp(v[1]),a=support*exp(v[2]),
  p0=1,B=9,b=0,rho=-log(.95),delta=unname(rt2['EU']),mu=mu,kU=1,kE=1,M=1,firm_family='MPV2016')
 # Equal relative-error weights fixed before optimization; covariance is positive.
 stopifnot(all(target[keys]>0))
 objective<-function(v,N=161L,NP=80L,ret=FALSE){
  if(any(!is.finite(v))||any(abs(v)>20))return(if(ret)NULL else 1e6+sum(v^2))
  ans<-tryCatch({e<-solve_eq(makep(v),N,FALSE);mm<-modelmom(e,NP)
    if(any(mm$m[keys]<=0)||any(!is.finite(mm$m[keys])))stop('Invalid moments')
    list(e=e,m=mm$m,M=mm$M,loss=sum(log(mm$m[keys]/target[keys])^2),par=v)},error=function(e)NULL)
  if(ret)return(ans);if(is.null(ans))1e6 else ans$loss
 }
 fwrite(data.table(Key=names(target),Data=as.numeric(target)),file.path(od,'data_moments.csv'))
 fwrite(data.table(Sample=c('Wage-size observations','Different-employer pairs','Flow spells'),
  Observations=c(nrow(d),nrow(pairs),nrow(sf)),Workers=c(uniqueN(d$id),uniqueN(pairs$id),uniqueN(sf$id))),file.path(od,'sample.csv'))
 saveRDS(list(d=d,pairs=pairs,sf=sf,target=target,mu=mu),file.path(od,'inputs.rds'))
 starts<-list(c(log(c(.01,.3,.8,1)),qlogis(.4)),c(log(c(.03,.1,2,4)),qlogis(.2)),c(log(c(.1,1,1,10)),qlogis(.6)))
 if(literature_only)starts<-list(log(c(.03,.3,1)),log(c(.3,.1,2)),log(c(.01,1,.5)))
 if(literature_floor)starts<-list(log(c(.3,1)),log(c(.1,2)),log(c(1,.5)))
 fits<-list()
 if(isTRUE(getOption('m1.redesign_cached',FALSE))){
  fits<-readRDS(file.path(od,'fits.rds'))
  if(file.exists(file.path(od,'best.rds')))fits<-c(fits,list(readRDS(file.path(od,'best.rds'))))
 } else {
 for(j in seq_along(starts)){
  opt<-optim(starts[[j]],objective,method='Nelder-Mead',control=list(maxit=1200,reltol=1e-8))
  z<-objective(opt$par,ret=TRUE);if(!is.null(z)){z$convergence<-opt$convergence;fits[[length(fits)+1]]<-z}
  saveRDS(fits,file.path(od,'fits.rds'));cat('Redesign start',j,'loss',opt$value,'\n');flush.console()
 }}
 best<-fits[[which.min(vapply(fits,function(z)z$loss,0.))]]
 if(!isTRUE(getOption('m1.redesign_finalize',FALSE))){
  opt<-optim(best$par,function(v)objective(v,801L,300L),method='Nelder-Mead',control=list(maxit=2000,reltol=1e-7))
  best<-objective(opt$par,1601L,600L,TRUE);best$convergence<-opt$convergence
 }
 saveRDS(best,file.path(od,'best.rds'));cat('Redesign final loss',best$loss,'\n');print(best$m[keys]);flush.console()
 # Scale without refitting the five shape/flow parameters.
 money<-target['Median']/best$m['Median'];p<-best$e$p
 p$a<-p$a*money;p$p0<-p$p0*money;p$B<-p$B*money;p$b<-p$b*money;p$eps<-p$eps/money;p$M<-best$M
 e<-solve_eq(p,3201L);fine<-modelmom(e,1000L)
 correction<-unname(target['Median']/fine$m['Median'])
 p$a<-p$a*correction;p$p0<-p$p0*correction;p$B<-p$B*correction
 p$b<-p$b*correction;p$eps<-p$eps/correction;p$M<-fine$M
 e<-solve_eq(p,3201L);pred<-modelmom(e,1000L)$m
 # Preserve the anchored M when evaluating different regimes below.
 saveRDS(e,file.path(od,'equilibrium.rds'))
 checks<-rbindlist(lapply(seq(0,1,length.out=11),function(fr){pp<-p;pp$eps<-p$eps*fr;ee<-solve_eq(pp,1601L)
   v<-verify(ee);v[,`:=`(Fraction=fr,EffortGap=min(vapply(seq_len(K-1),function(j)min(head(ee$t[[j+1]]$h-ee$t[[j]]$h,-1)),0.)))];v}))
 fwrite(checks,file.path(od,'checks.csv'))
 # Jacobian of log target moments with respect to the five optimization coordinates.
 J<-sapply(seq_along(best$par),function(j){vp<-vm<-best$par;vp[j]<-vp[j]+.001;vm[j]<-vm[j]-.001
  (log(objective(vp,801L,300L,TRUE)$m[keys])-log(objective(vm,801L,300L,TRUE)$m[keys]))/.002})
 sv<-svd(J)$d;fwrite(data.table(SingularValue=sv),file.path(od,'identification.csv'))
 # Worker bootstrap, keeping preperiod type classification fixed. Refit wage controls.
 set.seed(20261101);ids<-unique(d$id);boot<-matrix(NA_real_,399,length(target),dimnames=list(NULL,names(target)))
 for(k in seq_len(nrow(boot))){
  mult<-data.table(id=sample(ids,length(ids),TRUE))[,.(mult=.N),by=id]
  dd<-merge(d,mult,by='id');dd[,wt:=wt*mult];dd[,lw:=adjust(dd)];setorder(dd,id,calendar,month)
  pp<-copy(dd);pp[,`:=`(priorw=shift(lw),priorjob=shift(job),priorcal=shift(calendar+month/12)),by=id]
  pp[,horizon:=calendar+month/12-priorcal];pp<-pp[between(horizon,1.5,2.5)&job!=priorjob];pp[,wt:=mult/.N,by=id]
  vv<-clean_names(datastats(dd,pp));fs<-merge(ff,mult,by='id')
  for(ev in c('UE','EE','EU')){st<-if(ev=='UE')'U' else 'E';vv[ev]<-fs[state==st,sum(mult*(event==ev))/sum(mult*weeks/52)]}
  rr<-fs[state=='E',.(rate=sum(mult*(event=='EE'))/sum(mult*weeks/52)),by=High]
  vv['EEGap']<-rr[High==K-1,rate]-rr[High==0,rate];boot[k,]<-vv[names(target)]
 }
 ci<-apply(boot,2,quantile,c(.025,.975),na.rm=TRUE)
 tab<-data.table(Key=names(target),Data=as.numeric(target),Model=as.numeric(pred[names(target)]),Lower=ci[1,],Upper=ci[2,])
 tab[,Role:=fifelse(Key%in%keys,'Targeted',fifelse(Key%in%c('Median','LargeShare','EU'),'Data anchor','Untargeted'))]
 tab[,InsideCI:=fifelse(Role=='Untargeted',fifelse(Model>=Lower&Model<=Upper,'Yes','No'),'')]
 fwrite(tab,file.path(od,'moments.csv'))
 groupdata<-d[,.(Workers=uniqueN(id),LargeShare=weighted.mean(large,wt),MeanLogWage=weighted.mean(lw,wt)),by=High][order(High)]
 q<-e$t[[1]]$q;sz<-p$M*Reduce('+',Map(function(t,m)m*t$n,e$t,p$mu))
 cut<-if(min(sz)>=100)0 else if(max(sz)<100)1 else approx(sz,q,100)$y
 grouppred<-rbindlist(lapply(seq_len(K),function(j){t<-e$t[[j]];data.table(High=j-1,Productivity=p$a[j],ModelLargeShare=(1-cut)*exp(approx(q,cumtrap(q,t$h/t$d),cut)$y),ModelMeanLogWage=weighted.mean(log(approx(q,t$w,(head(q,-1)+tail(q,-1))/2)$y),approx(q,t$n,(head(q,-1)+tail(q,-1))/2)$y),ModelEE=trap(q,t$n*t$h*(1-q))/trap(q,t$n))}))
 fwrite(merge(merge(groupdata,er,by='High'),grouppred,by='High'),file.path(od,'type_moments.csv'))
 pars<-data.table(Group=c('External',rep('Internal: jointly fitted',5),rep('Internal: data anchors',3),'Data composition'),
  Parameter=c('Annual discount rate','Unsolicited contacts per year','Search-cost parameter','Worker productivity gap','Firm productivity range','Nonemployment payoff','Destruction per year','Minimum firm productivity (money scale)','Workers per unit firm mass','High-type population share'),
  Value=c(p$rho,p$le,p$eps,tail(p$a,1),p$B,p$b,p$delta,p$p0,p$M,tail(p$mu,1)))
 if(literature_only)pars<-data.table(Group=c(rep('External: MPV2016',4),rep('Internal: jointly fitted',3),rep('Internal: data anchors',3),'Data composition'),
  Parameter=c('Annual discount rate','Nonemployment payoff','Firm productivity maximum / minimum','Firm Pareto shape','Unsolicited contacts per year','Search-cost parameter','Worker productivity gap','Destruction per year','Minimum firm productivity (money scale)','Workers per unit firm mass','High-type population share'),
  Value=c(p$rho,p$b,10,2.5,p$le,p$eps,tail(p$a,1),p$delta,p$p0,p$M,tail(p$mu,1)))
 if(literature_floor)pars[Parameter=='Unsolicited contacts per year',Group:='External: BL2016 draft']
 fwrite(pars,file.path(od,'parameters.csv'))
 if(literature_only){
  pp<-p;pp$eps<-0;ez<-solve_eq(pp,3201L)
  # Hold workplace and monetary scales fixed; modelmom otherwise reanchors size.
  q<-ez$t[[1]]$q;size<-pp$M*Reduce('+',Map(function(t,m)m*t$n,ez$t,pp$mu))
  cut<-if(max(size)<100)1 else if(min(size)>=100)0 else approx(size,q,100)$y
  lg<-vapply(ez$t,function(t)(1-cut)*exp(approx(q,cumtrap(q,t$h/t$d),cut)$y),0.)
  rr<-metrics(ez)$row
  fwrite(data.table(Case=c('Fitted active search','No active search'),UE=c(pred['UE'],rr$UE),EE=c(pred['EE'],rr$EE),
    LargeGap=c(pred['LargeGap'],tail(lg,1)-lg[1]),LargeShare=c(pred['LargeShare'],sum(es*lg))),file.path(od,'counterfactual.csv'))
 }
 jsonlite::write_json(list(timestamp=as.character(Sys.time()),source=digest::digest(file='m1.R',algo='sha256'),
  inputs=setNames(lapply(c(inputs,'data/derived/worker_effect_analysis.rds'),function(x)digest::digest(file=x,algo='sha256')),c(inputs,'data/derived/worker_effect_analysis.rds')),
  loss=best$loss,convergence=best$convergence,condition=max(sv)/min(sv),rank=sum(sv>max(sv)*1e-6),
  optimization_coordinates=best$par,bootstrap=399,seed=20261101,intervals='Worker percentile bootstrap; wage controls refitted; preperiod classifications fixed',
  type_scheme=type_scheme,type_quantile=type_quantile,type_cutoff=type_cutoff,relative_type_support=support,
  period='1994-2000',equal_technology=TRUE,R=R.version.string,
  packages=sapply(c('data.table','fixest','deSolve'),function(x)as.character(packageVersion(x)))),file.path(od,'manifest.json'),auto_unbox=TRUE,pretty=TRUE)
 print(tab);cat('Redesigned calibration finished\n')
 if(literature_floor){
  cases<-c('Median split'='median_recheck','60th percentile'='cutoff_60',
   '70th percentile'='cutoff_70','80th percentile'='cutoff_80',
   'Bottom/top quartiles'='tails','Five quintiles'='quintiles')
  root<-file.path(out,'literature_floor')
  available<-cases[vapply(cases,function(x)file.exists(file.path(root,x,'moments.csv')),TRUE)]
  comparison<-rbindlist(lapply(names(available),function(nm){
   z<-fread(file.path(root,available[[nm]],'moments.csv'));z[,Classification:=nm];z
  }))
  fwrite(comparison,file.path(root,'classification_moments.csv'))
  summary<-rbindlist(lapply(names(available),function(nm){
   path<-file.path(root,available[[nm]]);z<-fread(file.path(path,'moments.csv'))
   pp<-fread(file.path(path,'parameters.csv'));nn<-fread(file.path(path,'sample.csv'))
   g<-z[Key=='LargeGap']
   data.table(Classification=nm,Workers=nn[Sample=='Wage-size observations',Workers],
    SearchCost=pp[Parameter=='Search-cost parameter',Value],
    ProductivitySpan=pp[Parameter=='Worker productivity gap',Value],
    DataSortingPP=100*g$Data,ModelSortingPP=100*g$Model,
    LowerSortingPP=100*g$Lower,UpperSortingPP=100*g$Upper,
    SortingInsideCI=g$InsideCI,UntargetedInside=sum(z$InsideCI=='Yes'),
    UntargetedTotal=sum(z$Role=='Untargeted'),
    LargestTargetRelativeError=max(abs(z[Role=='Targeted',Model/Data-1])))
  }))
  fwrite(summary,file.path(root,'classification_summary.csv'))
 }
}
