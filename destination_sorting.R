# Frozen-model destination validation. Run: Rscript destination_sorting.R
# Does not source the calibration pipeline, optimize, or overwrite its outputs.
library(data.table);library(fixest);library(digest);library(jsonlite)
setDTthreads(1);setFixest_nthreads(1)
od<-'output/destination_sorting';dir.create(od,recursive=TRUE,showWarnings=FALSE)
protected<-c('friction_model.R','output/friction_model/final_fits.rds','output/friction_model/inputs.rds','output/friction_model/parameters.csv')
freeze<-setNames(vapply(protected,function(p)digest(file=p,algo='sha256'),''),protected)
x<-readRDS(protected[3]);fits<-readRDS(protected[2]);pre<-copy(x$pre);n<-copy(x$n)
stopifnot(nrow(n)==2181L,!anyDuplicated(n$id),all(n$wt==1))
delta<-unname(x$target['EU'])
controls<-'A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
# Import only approved pure function definitions, never top-level calibration code.
wanted<-c('scorefit','formula_for','reg','proj','slope','transition','predict_rows','wq')
loaded<-character()
for(z in as.list(parse(protected[1]))){
 if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&as.character(z[[2]])%in%wanted&&is.call(z[[3]])&&identical(z[[3]][[1]],as.name('function'))){eval(z);loaded<-c(loaded,as.character(z[[2]]))}
}
stopifnot(setequal(loaded,wanted))
# Rank is worker-weighted mid-CDF, in percentile points, within destinations.
midrank<-function(value,weight){
 z<-data.table(value=value,weight=weight);a<-z[,.(mass=sum(weight)),by=value][order(value)]
 a[,rank:=100*(cumsum(mass)-mass/2)/sum(mass)]
 a$rank[match(value,a$value)]
}
addoutcomes<-function(z){z<-copy(z);z[,`:=`(D1=logs,D2=100*as.numeric(size>=100),D3=100*as.numeric(size>=500))];z[,D4:=midrank(size,wt)];z}
groupformula<-as.formula(paste('~g+',controls))
groupfit<-function(z,y=z$D1){
 X<-model.matrix(groupformula,z);q<-qr(X*sqrt(z$wt));b<-qr.coef(q,y*sqrt(z$wt));b[is.na(b)]<-0
 means<-vapply(1:5,function(group_value){zz<-copy(z);zz[,g:=factor(group_value,levels=1:5)];xx<-model.matrix(groupformula,zz);sum(colSums(xx*z$wt)/sum(z$wt)*b)},0.)
 list(gap=unname(b['g5']),means=means)
}
measure<-function(z){z<-addoutcomes(z);z[,g:=factor(g,levels=1:5)];P<-proj(z)
 vals<-vapply(paste0('D',1:4),function(k)unname(slope(z[[k]],P)),0.)
 gf<-groupfit(z);list(m=c(vals,D5=gf$gap),group=gf$means)
}
# Exact CDF conditional on employment at a genuinely different employer.
# Employer rank is common across types and workplace size is increasing in rank.
model_outcomes<-function(e,N=1601L){
 edges<-seq(0,1,length.out=N+1);mid<-(head(edges,-1)+tail(edges,-1))/2
 H<-matrix(0,nrow(n),length(edges));q0<-approx(e$mixG,e$q,n$v0,rule=2)$y
 probability<-numeric(nrow(n))
 for(g in 1:5){ix<-which(n$g==g);T<-n$newhorizon[ix]
  atom<-exp(-(delta+e$le[g]*(1-q0[ix]))*T)
  F<-transition(edges,T,q0[ix],e$lu[g],e$le[g]);Fnew<-F-atom*outer(q0[ix],edges,'<=')
  den<-1-delta/(delta+e$lu[g])*(1-exp(-(delta+e$lu[g])*T))-atom
  stopifnot(all(den>0));H[ix,]<-Fnew/den;probability[ix]<-den
 }
 masses<-H[,-1,drop=FALSE]-H[,-ncol(H),drop=FALSE]
 stopifnot(min(masses)> -1e-9,max(abs(rowSums(masses)-1))<1e-9)
 masses<-pmax(masses,0);pooled<-colMeans(H)
 rankmid<-100*(head(pooled,-1)+tail(pooled,-1))/2
 logsize<-log(approx(e$q,e$size,mid)$y)
 threshold<-function(size){
  if(size>max(e$size))return(rep(0,nrow(n)))
  if(size<=min(e$size))return(rep(100,nrow(n)))
  cut<-approx(e$size,e$q,size)$y;p<-numeric(nrow(n))
  for(g in 1:5){ix<-which(n$g==g);T<-n$newhorizon[ix];atom<-exp(-(delta+e$le[g]*(1-q0[ix]))*T)
   cdf<-(as.numeric(transition(cut,T,q0[ix],e$lu[g],e$le[g]))-atom*as.numeric(q0[ix]<=cut))/probability[ix]
   p[ix]<-100*(1-cdf)};p
 }
 out<-data.table(id=n$id,D1=drop(masses%*%logsize),D2=threshold(100),D3=threshold(500),D4=drop(masses%*%rankmid))
 stopifnot(all(out$D2>=-1e-8),all(out$D2<=100+1e-8),all(out$D3<=out$D2+1e-8),abs(mean(out$D4)-50)<1e-7)
 list(out=out,masses=masses,edges=edges,rankmid=rankmid)
}
if(!'--tables-only'%in%commandArgs(TRUE)){
point<-measure(n);model<-list();profile<-list();projection<-proj(n)
for(name in names(fits)){
 pred<-model_outcomes(fits[[name]]$e);out<-pred$out
 b<-vapply(paste0('D',1:4),function(k)unname(slope(out[[k]],projection)),0.)
 gf<-groupfit(transform(n,g=factor(g,levels=1:5)),out$D1)
 model[[name]]<-c(b,D5=gf$gap)
 profile[[name]]<-data.table(Model=name,Quintile=1:5,AdjustedMeanLogSize=gf$means)
 fwrite(out,file.path(od,paste0(name,'_conditional_predictions.csv')))
}
fine<-model_outcomes(fits$M2$e,3201L)$out
fine_b<-vapply(paste0('D',1:4),function(k)unname(slope(fine[[k]],projection)),0.)
grid_error<-max(abs(fine_b-model$M2[1:4]));stopifnot(grid_error<1e-3)
old<-fits$M2$m['Destination'];stopifnot(abs(model$M2['D1']-old)<1e-4)
# A separate check against the frozen D2 routine prevents threshold remapping.
oldprob<-predict_rows(fits$M2$e,n,TRUE,801)[,'large']*100
stopifnot(max(abs(oldprob-model_outcomes(fits$M2$e,801)$out$D2))<1e-5)
# Bootstrap the same complete worker histories and seed schedule as friction_model.
# Re-estimate Q and quintiles; recalculate destination ranks within each draw.
B<-399L;ids<-unique(pre$id);seed<-20261101L
base<-as.data.frame(n)[,setdiff(names(n),c('score','g'))]
draws<-list();groups<-list()
for(b in seq_len(B)){
 set.seed(seed+b);mult<-data.table(id=sample(ids,length(ids),TRUE))[,.(mult=.N),by=id]
 bt<-scorefit(mult);cuts<-vapply(c(.2,.4,.6,.8),function(p)wq(bt$score,bt$mult,p),0.)
 bt[,g:=findInterval(score,cuts,left.open=TRUE)+1L]
 z<-merge(as.data.table(base),bt,by='id');z[,wt:=mult]
 ans<-measure(z)
 draws[[b]]<-data.table(Draw=b,Test=names(ans$m),Estimate=as.numeric(ans$m))
 groups[[b]]<-data.table(Draw=b,Quintile=1:5,Estimate=ans$group)
 if(b%%50==0){cat('Destination bootstrap',b,'of',B,'\n');flush.console()}
}
boot<-rbindlist(draws);gb<-rbindlist(groups);stopifnot(all(is.finite(boot$Estimate)),all(is.finite(gb$Estimate)))
fwrite(boot,file.path(od,'bootstrap_draws.csv'));fwrite(gb,file.path(od,'quintile_bootstrap.csv'))
CI<-boot[,.(Lower=quantile(Estimate,.025),Upper=quantile(Estimate,.975)),by=Test]
result<-merge(data.table(Test=names(point$m),Data=as.numeric(point$m),CommonAccess=as.numeric(model$M1),Model=as.numeric(model$M2)),CI,by='Test')
result[,InsideCI:=ifelse(Model>=Lower&Model<=Upper,'Yes','No')]
result[,Outcome:=c('Log workplace size','Workplace >=100 (pp)','Workplace >=500 (pp)','Workplace-size percentile (points)','Adjusted top-bottom quintile log-size gap')]
setcolorder(result,c('Test','Outcome','Data','Lower','Upper','Model','CommonAccess','InsideCI'))
fwrite(result,file.path(od,'comparison.csv'))
gp<-merge(data.table(Quintile=1:5,Data=point$group),gb[,.(Lower=quantile(Estimate,.025),Upper=quantile(Estimate,.975)),by=Quintile],by='Quintile')
gp<-merge(gp,rbindlist(profile)[Model=='M2',.(Quintile,Model=AdjustedMeanLogSize)],by='Quintile')
gp<-merge(gp,n[,.N,by=g][,.(Quintile=g,Workers=N)],by='Quintile');fwrite(gp,file.path(od,'quintile_profile.csv'))
# Retain raw destination-level diagnostics; no refitting or rescaling of size.
lev<-data.table(Outcome=c('Mean log size','Share >=100','Share >=500','Mean percentile'),Data=c(mean(n$logs),mean(n$size>=100),mean(n$size>=500),50),Model=c(mean(fine$D1),mean(fine$D2)/100,mean(fine$D3)/100,mean(fine$D4)))
fwrite(lev,file.path(od,'level_diagnostics.csv'))
prior<-fread('output/friction_model/bootstrap_draws.csv')[Key=='Destination',.(Draw,Prior=Estimate)]
check<-merge(boot[Test=='D1'],prior,by='Draw');stopifnot(nrow(check)==B,max(abs(check$Estimate-check$Prior))<1e-9)
stopifnot(identical(freeze,setNames(vapply(protected,function(p)digest(file=p,algo='sha256'),''),protected)))
write_json(list(timestamp=as.character(Sys.time()),frozen_inputs=as.list(freeze),code_sha256=digest(file='destination_sorting.R',algo='sha256'),workers=nrow(n),bootstrap=B,seed_base=seed,seed_rule='base + draw',recalibration=FALSE,rank='Worker-weighted destination mid-CDF separately in data and model; 0-100',D5='Categorical quintile adjustment with the same other controls; top minus bottom adjusted mean log size',grid_error=grid_error,D1_reproduction_error=abs(model$M2['D1']-old),bootstrap_D1_error=max(abs(check$Estimate-check$Prior)),model_max_size=max(fits$M2$e$size),R=R.version.string,packages=as.list(sapply(c('data.table','fixest','digest','jsonlite'),function(p)as.character(packageVersion(p))))),file.path(od,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(result);print(gp);print(lev)
}

# Generate paper exhibits and prose numbers from the saved numerical outputs.
fmt<-function(x,d=3)formatC(x,format='f',digits=d)
interval<-function(lo,hi,d=3)paste0('[',fmt(lo,d),', ',fmt(hi,d),']')
rowtex<-function(x)paste0(paste(x,collapse=' & '),' \\\\')
write_table<-function(file,caption,label,align,headers,rows,note){
 writeLines(c('\\begin{table}[htbp]','\\centering',paste0('\\caption{',caption,'}'),paste0('\\label{',label,'}'),
 '\\begingroup\\singlespacing\\small','\\setlength{\\tabcolsep}{4pt}',paste0('\\begin{tabular}{',align,'}\\toprule'),
 rowtex(headers),'\\midrule',vapply(rows,rowtex,''),'\\bottomrule\\end{tabular}',
 '\\par\\medskip\\begin{minipage}{\\textwidth}\\footnotesize',paste0('\\textit{Notes:} ',note),
 '\\end{minipage}\\endgroup','\\end{table}'),file.path(od,file))
}
r<-fread(file.path(od,'comparison.csv'));gp<-fread(file.path(od,'quintile_profile.csv'))
co<-fread('output/friction_model/comparison.csv');pa<-fread('output/friction_model/parameters.csv')
ss<-fread('output/friction_model/samples.csv');cf<-fread('output/friction_model/counterfactual.csv')
labels<-c('D1. Log workplace size','D2. Workplace $\\geq100$ (pp)',
 'D3. Workplace $\\geq500$ (pp)','D4. Size percentile (points)',
 'D5. Top--bottom quintile gap$^{a}$')
write_table('comparison.tex','Destination sorting: data and the frozen model','tab:destinations',
 'p{0.37\\textwidth}rrrr',c('Destination outcome','Data','95\\% CI','Model','Inside?'),
 lapply(1:5,function(i)c(labels[i],fmt(r$Data[i]),interval(r$Lower[i],r$Upper[i]),fmt(r$Model[i]),r$InsideCI[i])),
 paste('All outcomes use the same 2,181 workers, one observation per worker, and the controls in equation~\\eqref{eq:destination}.',
 'D1--D4 report the slope on standardized earnings capacity. Indicators are in percentage points (pp); ranks are on a 0--100 scale.',
 '$^{a}$D5 replaces continuous earnings capacity with quintile indicators and reports the adjusted top-minus-bottom log-size difference.',
 'Intervals are percentile intervals from 399 whole-worker bootstrap draws, re-estimating earnings capacity and quintiles.',
 'The model and all calibration targets are unchanged across rows. Inside? refers to the data interval, not a joint specification test or structural-parameter uncertainty.'))
write_table('quintile_profile.tex','Adjusted destination log size by earnings quintile','tab:quintiles',
 'lrrrr',c('Earnings quintile','Workers','Data mean','95\\% CI','Model mean'),
 lapply(1:5,function(i)c(i,gp$Workers[i],fmt(gp$Data[i]),interval(gp$Lower[i],gp$Upper[i]),fmt(gp$Model[i]))),
 'Predicted log size is averaged over the same observed controls after setting every worker to each quintile. The regression contains quintile indicators and the controls in equation~\\eqref{eq:destination}, but no continuous earnings score. These are adjusted means of log size, not logs of arithmetic mean size. Intervals use the same 399 worker draws as Table~\\ref{tab:destinations}; quintile membership is re-estimated in each draw. The model row predictions are projected on the identical categorical design.')
write_table('other_moments.tex','Additional model discrepancies retained from the calibration exercise','tab:limitations',
 'p{0.38\\textwidth}rrrr',c('Moment','Data','95\\% CI','Model','Inside?'),
 lapply(c('EEGradient','SizeSD','WageSD'),function(k){z<-co[Key==k&Specification=='M2'];scale<-if(k=='EEGradient')100 else 1
 c(switch(k,EEGradient='EE gradient (pp/year/SD)',SizeSD='SD of log workplace size',WageSD='Adjusted log-wage SD$^{a}$'),fmt(z$Data*scale),interval(z$Lower*scale,z$Upper*scale),fmt(z$Model*scale),z$InsideCI)}),
 'Flow hazards use 11,281 spells from 3,774 workers; dispersion uses 10,670 observations from these workers with equal total weight per worker. The EE gradient is the slope through five type-specific hazards against their mean earnings scores. Wage dispersion removes fitted non-score controls while retaining the earnings-score component and residual. $^{a}$Wage dispersion was an unsuccessful target in an earlier richer calibration, so it is a retained diagnostic rather than a new validation outcome. Intervals re-estimate earnings capacity in 399 worker draws.')
write_table('benchmarks.tex','Common access and type-dependent access','tab:benchmark',
 'p{0.45\\textwidth}rrr',c('Moment','Data','Common access','Type-dependent'),
 c(list(c('Stationary top--bottom large-share gap (pp)','---','0.000',fmt(100*cf[Case=='Calibrated',LargeGap]))),
 lapply(c('Sorting','Destination'),function(k){z<-co[Key==k];sc<-if(k=='Sorting')100 else 1;c(if(k=='Sorting')'Later large-workplace slope (pp)' else 'New-employer log-size slope',fmt(z$Data[1]*sc),fmt(z[Specification=='M1',Model]*sc),fmt(z[Specification=='M2',Model]*sc))})),
 'The common-access benchmark imposes $\\eta=0$ and was calibrated to the same pooled UE and EE hazards and wage-portability slope. It omits the allocation target. Both equilibria are saved calibrations, not new fits. The stationary gap is a model population difference, not the conditional slope used in calibration. Separately setting $\\eta=0$ in the type-dependent equilibrium while holding all its other primitives fixed also makes this stationary gap zero. Finite-horizon regression predictions can be nonzero because initial allocation differs across workers.')
# One calibration table, with separate parameter and target panels.
mpv<-'https://bpb-us-e1.wpmucdn.com/campuspress-test.yale.edu/dist/1/1241/files/2017/01/Mortensen_volume_MPV-1yk7xuz.pdf\\#page=20'
plab<-c('$r$: annual discount rate','$b$: nonemployment payoff','$\\lambda_{U0}$: unemployed offers',
 '$\\lambda_{E0}$: employed offers','$\\eta$: access gradient','$A$: productivity span',
 '$\\delta$: destruction rate','$p_0$: output/money scale','$M$: worker/firm mass')
inp<-c('Annual factor 0.95','Convention: zero','UE: 1.800/year','EE: 0.076/year',
 'Allocation slope: 2.668 pp','Wage slope: 0.305','EU: 0.0569/year',
 paste0('Median wage: \\$',fmt(pa$Input[8],2)),paste0('Large share: ',fmt(100*pa$Input[9],2),'\\%'))
source<-c(rep(paste0('\\href{',mpv,'}{MPV, Table 2}'),2),rep('NLSY79',7))
panelA<-vapply(1:9,function(i)rowtex(c(plab[i],inp[i],fmt(pa$Value[i],4),source[i])), '')
keys<-c('UE','EE','Portability','Sorting');mlab<-c('UE hazard, per year','EE hazard, per year','New-employer log-wage slope','Later large-workplace slope, pp')
panelB<-vapply(1:4,function(i){z<-co[Key==keys[i]&Specification=='M2'];sc<-if(i==4)100 else 1;rowtex(c(mlab[i],fmt(z$Data*sc),fmt(z$Model*sc),interval(z$Lower*sc,z$Upper*sc)))},'')
writeLines(c('\\begin{table}[p]\\centering','\\caption{Parameters, sources, and calibration targets}\\label{tab:calibration}',
 '\\begingroup\\singlespacing\\small\\setlength{\\tabcolsep}{4pt}',
 '\\begin{tabular}{p{0.36\\textwidth}p{0.25\\textwidth}rp{0.20\\textwidth}}\\toprule',
 '\\multicolumn{4}{l}{\\textit{A. Parameters and calibration inputs}}\\\\',
 'Parameter & Input / restriction & Value & Source \\\\\\midrule',panelA,
 '\\midrule\\multicolumn{4}{l}{\\textit{B. Four jointly fitted moments}}\\\\',
 'Moment & Data & Model & Data 95\\% CI \\\\\\midrule',panelB,
 '\\bottomrule\\end{tabular}\\par\\medskip',
 '\\begin{minipage}{\\textwidth}\\footnotesize',
 '\\textit{Notes:} MPV is \\cite{MoscariniPostelVinay2016Quantitative}, August 2015 author manuscript, Table 2, printed p.~19 (PDF p.~20); the source links open that table. The discount factor and zero nonemployment payoff are borrowed conventions, not estimated U.S. preferences or income. The four jointly fitted shape parameters are $\\lambda_{U0},\\lambda_{E0},\\eta,A/p_0$; $A$ is reported after converting to wage units. The input-to-parameter associations are economic guidance, not four independent one-equation estimates. Destruction, money units, and workplace scale are direct data anchors. $a_1=0$ fixes the additive location. Time is in years; wage/output units are hourly 2018 dollars. The wage median and the large-workplace share are matched by construction. Flow targets use 11,281 spells from 3,774 workers; the wage target uses 2,181 new-employer observations; the allocation target uses 10,670 observations on 3,774 workers. Panel B intervals use 399 whole-worker bootstrap draws.',
 '\\end{minipage}\\endgroup\\end{table}'),file.path(od,'calibration.tex'))
# Named macros keep the abstract and prose synchronized with the numerical tables.
macros<-character();addmacro<-function(k,v){macros<<-c(macros,paste0('\\newcommand{\\',k,'}{',v,'}'))}
for(i in 1:5){nm<-c('One','Two','Three','Four','Five')[i];for(col in c('Data','Model','Lower','Upper'))addmacro(paste0('Dest',nm,col),fmt(r[[col]][i]))}
addmacro('DestinationWorkers',format(nrow(n),big.mark=',',trim=TRUE));addmacro('PanelWorkers',format(ss[Sample=='Later panel',Workers],big.mark=',',trim=TRUE));addmacro('PanelObservations',format(ss[Sample=='Later panel',Observations],big.mark=',',trim=TRUE))
addmacro('AccessGradient',fmt(fits$M2$e$eta));addmacro('OfferMultiplier',fmt(exp(fits$M2$e$eta),2));addmacro('StationaryGap',fmt(100*cf[Case=='Calibrated',LargeGap],1));addmacro('ModelMaximumSize',fmt(max(fits$M2$e$size),1))
addmacro('DestinationVeryLargeShare',fmt(100*mean(n$size>=500),1));addmacro('InsideCount',sum(r$InsideCI=='Yes'))
addmacro('RelativeProductivitySpan',fmt(max(fits$M2$e$a)));addmacro('DestinationSizeRatio',fmt(100*(exp(r$Data[1])-1),1))
one<-fread('output/friction_model/single_source_sensitivity.csv');for(k in c('Data','Model','Lower','Upper'))addmacro(paste0('SingleSource',k),fmt(one[[k]]));addmacro('SingleSourceWorkers',one$Workers)
addmacro('CommonDestination',fmt(co[Key=='Destination'&Specification=='M1',Model]));addmacro('CommonSorting',fmt(100*co[Key=='Sorting'&Specification=='M1',Model]));addmacro('CalibratedSorting',fmt(100*co[Key=='Sorting'&Specification=='M2',Model]))
writeLines(macros,file.path(od,'numbers.tex'))
# Cross-check the quintile contrast with a second estimation implementation.
z<-addoutcomes(n);z[,g:=factor(g,levels=1:5)]
independent<-feols(as.formula(paste('D1~g+',controls)),z,weights=~wt,vcov=~id,notes=FALSE)
stopifnot(abs(coef(independent)['g5']-r[Test=='D5',Data])<1e-10,
 abs((gp$Data[5]-gp$Data[1])-r[Test=='D5',Data])<1e-10,
 abs((gp$Model[5]-gp$Model[1])-r[Test=='D5',Model])<1e-10)
mf<-read_json(file.path(od,'manifest.json'),simplifyVector=TRUE)
mf$code_sha256<-digest(file='destination_sorting.R',algo='sha256')
mf$lockfile_sha256<-digest(file='renv.lock',algo='sha256')
mf$original_calibration_manifest_sha256<-digest(file='output/friction_model/manifest.json',algo='sha256')
git_head<-suppressWarnings(system2('git',c('rev-parse','HEAD'),stdout=TRUE,stderr=FALSE))
mf$git_commit<-if(is.null(attr(git_head,'status')))git_head[1] else 'No committed revision; code identified by SHA-256'
mf$git_dirty<-length(system2('git',c('status','--porcelain'),stdout=TRUE))>0
mf$independent_D5_error<-unname(abs(coef(independent)['g5']-r[Test=='D5',Data]))
write_json(mf,file.path(od,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
