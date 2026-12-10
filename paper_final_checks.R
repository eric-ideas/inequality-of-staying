# Paper-final validation checks: union coverage and hiring selectivity, separation
# from large workplaces, and the stationary large-share decomposition.
# Run: Rscript paper_final_checks.R   (B=<draws> to change the bootstrap size)
# Reads frozen inputs only; writes to output/paper_final/.
library(data.table);library(fixest);library(digest);library(jsonlite)
setDTthreads(2);setFixest_nthreads(1)
od<-'output/paper_final';dir.create(od,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv('B','399'));seed<-20261101L
frozen<-'output/friction_model/inputs.rds'
raw_base<-'data/raw/nlsy79/nlsy79_all_1979-2022/nlsy79_all_1979-2022'
x<-readRDS(frozen);pre<-copy(x$pre);n<-copy(x$n);d<-copy(x$d);sf<-copy(x$sf)
controls<-'A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
controls_noA<-sub('^A\\+','',controls)
# Import only the score routine from the calibration pipeline (same as destination_sorting.R).
for(z in as.list(parse('friction_model.R'))){
 if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&as.character(z[[2]])%in%c('scorefit','wq')&&is.call(z[[3]]))eval(z)
}
stopifnot(exists('scorefit'))
base_types<-scorefit()

# ---- Raw union coverage and employer start dates, keyed by longitudinal job number ----
cb<-readLines(paste0(raw_base,'.cdb'),warn=FALSE);hr<-grep('^[A-Z][0-9]{5}\\.[0-9]{2} +\\[',cb)
meta<-data.table(code=gsub('\\.','',substr(cb[hr],1,9)),qname=sub('^.*\\[([^]]+)\\].*$','\\1',cb[hr]))
rm(cb)
umap<-meta[grepl('^EMPLOYERS_ALL_UNION_(199[0-9]|200[0-2])\\.[0-9]{2}$',qname)]
umap[,`:=`(year=as.integer(sub('.*_([0-9]{4})\\..*','\\1',qname)),job=as.integer(sub('.*\\.','',qname)))]
smap<-meta[grepl('^EMPLOYERS_ALL_STARTDATE_ORIGINAL\\.[0-9]{2}~[MY]$',qname)]
smap[,`:=`(job=as.integer(sub('^.*\\.([0-9]{2})~.*$','\\1',qname)),part=sub('^.*~','',qname))]
caseid<-meta[qname=='CASEID',code][1]
wide<-fread(paste0(raw_base,'.csv'),select=c(caseid,umap$code,smap$code),showProgress=FALSE)
clean<-function(v){v[v<0]<-NA;v}
union<-rbindlist(lapply(seq_len(nrow(umap)),function(k){m<-umap[k];v<-clean(wide[[m$code]]);ii<-which(!is.na(v));data.table(id=wide[[caseid]][ii],uyear=m$year,job=m$job,union=as.integer(v[ii]==1))}))
starts<-dcast(rbindlist(lapply(seq_len(nrow(smap)),function(k){m<-smap[k];data.table(id=wide[[caseid]],job=m$job,part=m$part,v=clean(wide[[m$code]]))})),id+job~part,value.var='v')
starts[Y<100,Y:=Y+1900];starts[,startmonth:=fifelse(M%in%1:12&!is.na(Y),Y*12+M-1,NA_real_)];starts<-starts[,.(id,job,startmonth)]
rm(wide)
# Same-round report first; otherwise the nearest 1990-2002 round for the same employer.
attach_union<-function(z){
 z<-copy(z);z[,row_:=.I]
 m<-merge(z[,.(row_,id,job,year)],union,by=c('id','job'),allow.cartesian=TRUE)
 m[,dist:=abs(uyear-year)];setorder(m,row_,dist,-uyear);m<-m[,.SD[1],by=row_]
 z[m,on='row_',`:=`(union=i.union,union_same_round=i.dist==0)];z[,row_:=NULL];z
}
n<-attach_union(n);d<-attach_union(d)
coverage<-rbind(n[,.(Sample='New hires 1994-2000',Rows=.N,Workers=uniqueN(id),WithUnion=sum(!is.na(union)),SameRound=sum(union_same_round,na.rm=TRUE),Covered=mean(union,na.rm=TRUE))],
 d[,.(Sample='All wage observations 1994-2000',Rows=.N,Workers=uniqueN(id),WithUnion=sum(!is.na(union)),SameRound=sum(union_same_round,na.rm=TRUE),Covered=mean(union,na.rm=TRUE))])
fwrite(coverage,file.path(od,'union_coverage.csv'));print(coverage)

# ---- Regression helpers: worker-clustered OLS/Poisson plus re-estimated-score bootstrap ----
specs<-list()
add<-function(key,label,spec,sample,data,fml,term,family='ols',offset=NULL){
 specs[[key]]<<-list(label=label,spec=spec,sample=sample,data=data,fml=as.formula(fml),term=term,family=family,offset=offset)
}
fit<-function(s,z){
 if(s$family=='ols')feols(s$fml,z,weights=~wt,vcov=~id,notes=FALSE,warn=FALSE)
 else fepois(s$fml,z,weights=~wt,offset=~log(exposure),vcov=~id,notes=FALSE,warn=FALSE)
}
prep<-function(z,types){z<-copy(z);z[,c('score','g','wt'):=NULL];merge(z,types[,.(id,score,wt=mult)],by='id')}

# ---- Regression 1: union coverage and hiring selectivity (new-hire rows of destination_sorting) ----
nu<-n[!is.na(union)&!is.na(occ)&!is.na(ind)]
du<-d[!is.na(union)&!is.na(occ)&!is.na(ind)]
fe_io<-'+factor(ind)+factor(occ)'
add('R1_premise_new','Premise: compressed pay under coverage','real_lw ~ Q*union + log size + ind + occ + controls','New hires',nu,paste('real_lw~score*union+logs+',controls,fe_io),'score:union')
add('R1_premise_new_A','Premise: compressed pay under coverage','real_lw ~ AFQT*union + log size + ind + occ + controls (no Q)','New hires',nu,paste('real_lw~A*union+logs+',controls_noA,fe_io),'A:union')
add('R1_premise_panel','Premise: compressed pay under coverage','real_lw ~ Q*union + log size + ind + occ + controls','All wage obs 1994-2000',du,paste('real_lw~score*union+logs+',controls,fe_io),'score:union')
add('R1_premise_panel_A','Premise: compressed pay under coverage','real_lw ~ AFQT*union + log size + ind + occ + controls (no Q)','All wage obs 1994-2000',du,paste('real_lw~A*union+logs+',controls_noA,fe_io),'A:union')
add('R1_select_Q','Selectivity: covered on ability','union ~ Q + log size + ind + occ + controls (LPM)','New hires',nu,paste('union~score+logs+',controls,fe_io),'score')
add('R1_select_A','Selectivity: covered on ability','union ~ AFQT + log size + ind + occ + controls (no Q, LPM)','New hires',nu,paste('union~A+logs+',controls_noA,fe_io),'A')
add('R1_select_Q_noio','Selectivity: covered on ability','union ~ Q + log size + controls (LPM, no ind/occ)','New hires',nu,paste('union~score+logs+',controls),'score')
add('R1_select_A_noio','Selectivity: covered on ability','union ~ AFQT + log size + controls (no Q, LPM, no ind/occ)','New hires',nu,paste('union~A+logs+',controls_noA),'A')
add('R1_size_Q','Destination size gradient by coverage','log size ~ Q*union + controls','New hires',nu,paste('logs~score*union+',controls),'score:union')
add('R1_size_Q_ind','Destination size gradient by coverage','log size ~ Q*union + ind + controls','New hires',nu,paste('logs~score*union+',controls,'+factor(ind)'),'score:union')
add('R1_size_A','Destination size gradient by coverage','log size ~ AFQT*union + controls (no Q)','New hires',nu,paste('logs~A*union+',controls_noA),'A:union')

# ---- Regression 2: separation from large workplaces (1994-2000 spells, piecewise-exponential) ----
workers<-unique(rbind(n,d,fill=TRUE)[,.(id,A,initialedu,initialage,sex,race,initialregion,initiallogs)],by='id')
expfit<-d[,.(e0=if(.N>1)coef(lm(experience~I(calendar+month/12)))[1] else experience[1]-(calendar[1]+month[1]/12),
             e1=if(.N>1)coef(lm(experience~I(calendar+month/12)))[2] else 1),by=id]
jobattr<-unique(rbind(d[,.(id,job,ind,calendar)],n[,.(id,job,ind,calendar)],x$pairs[,.(id,job,ind,calendar)])[!is.na(ind)][order(id,job,calendar)],by=c('id','job'))[,.(id,job,ind)]
es<-sf[state=='E'&!is.na(size)&job>0]
es<-merge(es,starts,by=c('id','job'),all.x=TRUE)
week_month<-function(w)as.numeric(format(as.Date('1978-01-01')+7*w,'%Y'))*12+as.numeric(format(as.Date('1978-01-01')+7*w,'%m'))-1
ep<-es[,{a<-as.numeric(seq(startweek,endweek,52));b<-pmin(a+51,as.numeric(endweek));.(pstart=a,pend=b,last=b==endweek)},by=.(spell_id,id,job,size,event,reason,startmonth)]
ep[,`:=`(exposure=(pend-pstart+1)/52,EU=as.integer(last&event=='EU'),EE=as.integer(last&event=='EE'))]
ep[,EUinv:=as.integer(EU==1&reason%in%1:5)];ep[,EUquit:=as.integer(EU==1&reason%in%6:9)]
ep[,`:=`(t=1978+(pstart*7)/365.25,calendar=as.integer(format(as.Date('1978-01-01')+7*pstart,'%Y')))]
ep[,tenure:=pmax(0,(week_month(pstart)-startmonth)/12)]
ep[,`:=`(large=as.integer(size>=100),logs=log(size))]
ep<-merge(ep,workers,by='id');ep<-merge(ep,expfit,by='id');ep[,experience:=pmax(0,e0+e1*t)];ep[,experience2:=experience^2]
ep<-merge(ep,jobattr,by=c('id','job'),all.x=TRUE);ep[is.na(ind),ind:='Unknown']
ep<-merge(ep,base_types[,.(id,score,wt=mult)],by='id')
ep<-ep[!is.na(tenure)&complete.cases(ep[,.(A,initialedu,initialage,sex,race,initialregion,initiallogs,experience)])]
eL<-ep[large==1]
sep_rhs<-'+log1p(tenure)+tenure+logs+factor(ind)+'
for(ev in c('EU','EUinv','EE')){
 add(paste0('R2_',ev,'_Q'),paste('Separation from >=100:',ev),paste(ev,'hazard ~ Q + tenure + log size + ind + year + controls (Poisson, log exposure offset)'),'Large-workplace spell-years',eL,paste0(ev,'~score',sep_rhs,controls),'score','pois')
 add(paste0('R2_',ev,'_A'),paste('Separation from >=100:',ev),paste(ev,'hazard ~ AFQT + tenure + log size + ind + year + controls (no Q, Poisson)'),'Large-workplace spell-years',eL,paste0(ev,'~A',sep_rhs,controls_noA),'A','pois')
 add(paste0('R2_',ev,'_Qxlarge'),paste('Separation, all workplaces:',ev),paste(ev,'hazard ~ Q*large + tenure + log size + ind + year + controls (Poisson)'),'All spell-years',ep,paste0(ev,'~score*large',sep_rhs,controls),'score:large','pois')
}
add('R2_EU_Q_lpm','Separation from >=100: EU','1{EU in spell-year} ~ Q + exposure + tenure + log size + ind + year + controls (LPM)','Large-workplace spell-years',eL,paste0('EU~score+exposure',sep_rhs,controls),'score')
add('R2_EE_Q_lpm','Separation from >=100: EE','1{EE in spell-year} ~ Q + exposure + tenure + log size + ind + year + controls (LPM)','Large-workplace spell-years',eL,paste0('EE~score+exposure',sep_rhs,controls),'score')
rates<-rbind(eL[,.(Sample='Large',Workers=uniqueN(id),SpellYears=.N,Exposure=sum(exposure),EU=sum(EU)/sum(exposure),EUinv=sum(EUinv)/sum(exposure),EE=sum(EE)/sum(exposure))],
 ep[large==0,.(Sample='Small',Workers=uniqueN(id),SpellYears=.N,Exposure=sum(exposure),EU=sum(EU)/sum(exposure),EUinv=sum(EUinv)/sum(exposure),EE=sum(EE)/sum(exposure))])
fwrite(rates,file.path(od,'separation_base_rates.csv'));print(rates)

# ---- Point estimates, then worker bootstrap that re-estimates Q in every draw ----
point<-rbindlist(lapply(names(specs),function(k){s<-specs[[k]];f<-fit(s,s$data);ct<-coeftable(f);b<-ct[s$term,1];se<-ct[s$term,2]
 data.table(Key=k,Regression=s$label,Specification=s$spec,Sample=s$sample,Term=s$term,Estimate=b,SE=se,ClusterLower=b-1.959964*se,ClusterUpper=b+1.959964*se,P=ct[s$term,4],N=nobs(f),Workers=uniqueN(s$data$id[obs(f)]),
  R2=if(s$family=='ols')unname(r2(f,'r2')) else unname(r2(f,'pr2')),MeanOutcome=mean(s$data[[all.vars(s$fml)[1]]][obs(f)]))}))
fwrite(point,file.path(od,'regressions_point.csv'))
print(point[,.(Key,Estimate,SE,P,N,Workers)])
ids<-unique(pre$id);draws<-vector('list',B)
for(b in seq_len(B)){
 set.seed(seed+b);mult<-data.table(id=sample(ids,length(ids),TRUE))[,.(mult=.N),by=id]
 bt<-scorefit(mult)
 draws[[b]]<-rbindlist(lapply(names(specs),function(k){s<-specs[[k]];z<-prep(s$data,bt)
  est<-tryCatch(coef(fit(s,z))[s$term],error=function(e)NA_real_);data.table(Draw=b,Key=k,Estimate=unname(est))}))
 if(b%%50==0){cat('Bootstrap',b,'of',B,'\n');flush.console()}
}
boot<-rbindlist(draws);fwrite(boot,file.path(od,'regressions_bootstrap.csv'))
ci<-boot[,.(BootLower=quantile(Estimate,.025,na.rm=TRUE),BootUpper=quantile(Estimate,.975,na.rm=TRUE),BootValid=sum(is.finite(Estimate))),by=Key]
res<-merge(point,ci,by='Key',sort=FALSE)
res[grepl('pois',Specification,ignore.case=TRUE)|grepl('Poisson',Specification),`:=`(HazardRatio=exp(Estimate),HRLower=exp(BootLower),HRUpper=exp(BootUpper))]
fwrite(res,file.path(od,'regressions.csv'))
print(res[,.(Key,Estimate,ClusterLower,ClusterUpper,BootLower,BootUpper,N,Workers)])

# ---- Stationary large-share decomposition (recruitment_checks interview-pair flows) ----
z<-readRDS('data/derived/stylizedfact_analysis.rds');p<-copy(z$panel)
fmeta<-fread('output/stylizedfact/base_variable_map.csv');fw<-as.data.table(readRDS('data/derived/stylizedfact_base.rds')$data)
ref<-function(q,y=NULL){a<-fmeta[qname==q&(is.null(y)|survey%in%as.character(y)),code];stopifnot(length(a)==1);a}
get<-function(q,y=NULL)clean(fw[[ref(q,y)]])
fids<-get('CASEID',1979)
# State construction copied from recruitment_checks.rmd (U = all nonemployment).
roundstates<-rbindlist(lapply(seq(1994,2018,2),function(y){
 yy<-get('CURDATE~Y',y);yy[which(yy<100)]<-yy[which(yy<100)]+1900;mm<-get('CURDATE~M',y)
 ss<-get('QES-FIRMSZ2.01',y);ss[ss==99995|ss<=0]<-NA_real_
 cow<-get(if(y==2006)'COWALL-EMP_REVISED.01' else 'COWALL-EMP.01',y)
 cur<-get('QES-23.01',y);emp<-get('DOI_EMPLOYED',y)
 data.table(id=fids,year=y,month=yy*12+mm-1,age=get('AGEATINT',y),state=fcase(emp==0,'U',emp==1&cur==1&cow%in%c(2,3)&ss>=100,'L',emp==1&cur==1&cow%in%c(2,3)&ss<100,'S',default=NA_character_))
}))
rm(fw)
rtypes<-unique(p[!is.na(Q),.(id,Q,A,holdout)]);stopifnot(!anyDuplicated(rtypes$id))
quart<-function(v,ref)findInterval(v,quantile(ref,c(.25,.5,.75),names=FALSE,na.rm=TRUE))+1L
rtypes[,`:=`(qQ=quart(Q,Q[holdout==FALSE]),qA=quart(A,A[holdout==FALSE]))]
rtypes<-merge(rtypes,base_types[,.(id,paperscore=score)],by='id',all.x=TRUE);rtypes[,qP:=quart(paperscore,paperscore)]
roundstates<-merge(roundstates,rtypes,by='id');setorder(roundstates,id,year)
roundstates[,`:=`(nextyear=shift(year,type='lead'),nextmonth=shift(month,type='lead'),nextstate=shift(state,type='lead')),by=id]
flow<-roundstates[nextyear==year+2&between(age,25,55)&between(nextmonth-month,22,26)&!is.na(state)&!is.na(nextstate)]
S<-c('U','S','L')
stationary<-function(M){e<-eigen(t(M));v<-Re(e$vectors[,which.min(abs(e$values-1))]);v<-v/sum(v);v[3]/(v[2]+v[3])}
decomp<-function(f,qv,w=rep(1,nrow(f))){
 P<-lapply(1:4,function(q){ii<-f[[qv]]==q;M<-as.matrix(dcast(data.table(s=factor(f$state[ii],S),t=factor(f$nextstate[ii],S),w=w[ii]),s~t,value.var='w',fun.aggregate=sum,drop=FALSE)[,-1]);M/rowSums(M)})
 base<-stationary(P[[4]])-stationary(P[[1]])
 sw<-vapply(1:3,function(i){M<-P[[4]];M[i,]<-P[[1]][i,];1-(stationary(M)-stationary(P[[1]]))/base},0)
 c(Q1=stationary(P[[1]]),Q4=stationary(P[[4]]),Gap=base,Share_U_row=sw[1],Share_S_row=sw[2],Share_L_row=sw[3],
   UL_given_exit_Q1=P[[1]][1,3]/(1-P[[1]][1,1]),UL_given_exit_Q4=P[[4]][1,3]/(1-P[[4]][1,1]),
   SL_given_exit_Q1=P[[1]][2,3]/(1-P[[1]][2,2]),SL_given_exit_Q4=P[[4]][2,3]/(1-P[[4]][2,2]),
   LU_Q1=P[[1]][3,1],LU_Q4=P[[4]][3,1],LS_Q1=P[[1]][3,2],LS_Q4=P[[4]][3,2])
}
fid<-unique(flow$id);dec<-list()
for(qv in c('qQ','qA','qP')){
 ff<-flow[!is.na(flow[[qv]])];pt<-decomp(ff,qv)
 set.seed(791026L);bd<-t(vapply(1:B,function(b){w<-tabulate(sample.int(length(fid),length(fid),TRUE),nbins=length(fid));tryCatch(decomp(ff,qv,w[match(ff$id,fid)]),error=function(e)rep(NA_real_,length(pt)))},pt))
 dec[[qv]]<-data.table(Grouping=c(qQ='Q (recruitment_checks quartiles)',qA='AFQT quartiles',qP='Paper score quartiles')[qv],Quantity=sub('\\..*$','',names(pt)),Estimate=unname(pt),
  Lower=apply(bd,2,quantile,.025,na.rm=TRUE),Upper=apply(bd,2,quantile,.975,na.rm=TRUE),Pairs=nrow(ff),Workers=uniqueN(ff$id))
}
dec<-rbindlist(dec);fwrite(dec,file.path(od,'stationary_decomposition.csv'));print(dec)

write_json(list(timestamp=as.character(Sys.time()),code_sha256=digest(file='paper_final_checks.R',algo='sha256'),frozen_inputs=digest(file=frozen,algo='sha256'),bootstrap=B,seed_base=seed,
 union_rule='EMPLOYERS_ALL_UNION_<year>.<job> on the longitudinal job number; same-round report, else nearest 1990-2002 round for that employer',
 separation_rule='E spells from friction_model inputs (weeks 835-1200), split into <=52-week pieces; tenure from EMPLOYERS_ALL_STARTDATE_ORIGINAL; experience linearly interpolated from 1994-2000 wage reports; EUinv = reason 1-5',
 decomposition_rule='recruitment_checks interview pairs 1994-2018, ages 25-55, 22-26 months apart; U is all nonemployment; worker bootstrap holds types fixed'),
 file.path(od,'manifest.json'),pretty=TRUE,auto_unbox=TRUE)
