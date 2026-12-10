# Median-split separation hazards and aggregate flows for the two-type model.
# Run: Rscript paper_final_median.R   (B=<draws> to change the bootstrap size)
# High = score above the median of the eligible score population (as in m1.R, output/m1/minimal).
# Spell-years and controls reproduce the R2 sample of paper_final_checks.R.
library(data.table);library(fixest);library(digest);library(jsonlite)
setDTthreads(2);setFixest_nthreads(1)
od<-'output/paper_final';dir.create(od,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv('B','199'));seed<-20261101L
frozen<-'output/friction_model/inputs.rds'
raw_base<-'data/raw/nlsy79/nlsy79_all_1979-2022/nlsy79_all_1979-2022'
x<-readRDS(frozen);pre<-copy(x$pre);n<-copy(x$n);d<-copy(x$d);sf<-copy(x$sf)
controls<-'A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
controls_noA<-sub('^A\\+','',controls)
for(z in as.list(parse('friction_model.R'))){
 if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&as.character(z[[2]])%in%c('scorefit','wq')&&is.call(z[[3]]))eval(z)
}
base_types<-scorefit()
m1types<-fread('output/m1/minimal/worker_types.csv')
chk<-merge(base_types,m1types,by='id');stopifnot(nrow(chk)==nrow(m1types),max(abs(chk$score.x-chk$score.y))<1e-8)
clean<-function(v){v[v<0]<-NA;v}

# AFQT for the eligible score population, from the frozen inputs and the stylized-fact panel.
afqt<-unique(rbind(n[,.(id,A)],d[,.(id,A)],x$pairs[,.(id,A)],readRDS('data/derived/stylizedfact_analysis.rds')$panel[,.(id,A)])[!is.na(A)],by='id')
split<-function(types){
 t<-merge(types[,.(id,score,mult)],afqt,by='id',all.x=TRUE)
 qc<-wq(t$score,t$mult,.5);ac<-wq(t$A[!is.na(t$A)],t$mult[!is.na(t$A)],.5)
 t[,`:=`(HighQ=as.integer(score>qc),HighA=fifelse(is.na(A),NA_integer_,as.integer(A>ac)))];t
}
base_split<-split(base_types)
# The unweighted point split must equal m1's High.
stopifnot(all(merge(base_split,m1types,by='id')[,HighQ==High]))

# ---- Spell-years: identical construction to R2 in paper_final_checks.R ----
cb<-readLines(paste0(raw_base,'.cdb'),warn=FALSE);hr<-grep('^[A-Z][0-9]{5}\\.[0-9]{2} +\\[',cb)
meta<-data.table(code=gsub('\\.','',substr(cb[hr],1,9)),qname=sub('^.*\\[([^]]+)\\].*$','\\1',cb[hr]));rm(cb)
smap<-meta[grepl('^EMPLOYERS_ALL_STARTDATE_ORIGINAL\\.[0-9]{2}~[MY]$',qname)]
smap[,`:=`(job=as.integer(sub('^.*\\.([0-9]{2})~.*$','\\1',qname)),part=sub('^.*~','',qname))]
caseid<-meta[qname=='CASEID',code][1]
wide<-fread(paste0(raw_base,'.csv'),select=c(caseid,smap$code),showProgress=FALSE)
starts<-dcast(rbindlist(lapply(seq_len(nrow(smap)),function(k){m<-smap[k];data.table(id=wide[[caseid]],job=m$job,part=m$part,v=clean(wide[[m$code]]))})),id+job~part,value.var='v')
starts[Y<100,Y:=Y+1900];starts[,startmonth:=fifelse(M%in%1:12&!is.na(Y),Y*12+M-1,NA_real_)];starts<-starts[,.(id,job,startmonth)];rm(wide)
workers<-unique(rbind(n,d,fill=TRUE)[,.(id,A,initialedu,initialage,sex,race,initialregion,initiallogs)],by='id')
expfit<-d[,.(e0=if(.N>1)coef(lm(experience~I(calendar+month/12)))[1] else experience[1]-(calendar[1]+month[1]/12),
             e1=if(.N>1)coef(lm(experience~I(calendar+month/12)))[2] else 1),by=id]
jobattr<-unique(rbind(d[,.(id,job,ind,calendar)],n[,.(id,job,ind,calendar)],x$pairs[,.(id,job,ind,calendar)])[!is.na(ind)][order(id,job,calendar)],by=c('id','job'))[,.(id,job,ind)]
es<-merge(sf[state=='E'&!is.na(size)&job>0],starts,by=c('id','job'),all.x=TRUE)
week_month<-function(w)as.numeric(format(as.Date('1978-01-01')+7*w,'%Y'))*12+as.numeric(format(as.Date('1978-01-01')+7*w,'%m'))-1
ep<-es[,{a<-as.numeric(seq(startweek,endweek,52));b<-pmin(a+51,as.numeric(endweek));.(pstart=a,pend=b,last=b==endweek)},by=.(spell_id,id,job,size,event,reason,startmonth)]
ep[,`:=`(exposure=(pend-pstart+1)/52,EU=as.integer(last&event=='EU'),EE=as.integer(last&event=='EE'))]
ep[,EUinv:=as.integer(EU==1&reason%in%1:5)]
ep[,`:=`(t=1978+(pstart*7)/365.25,calendar=as.integer(format(as.Date('1978-01-01')+7*pstart,'%Y')))]
ep[,tenure:=pmax(0,(week_month(pstart)-startmonth)/12)]
ep[,`:=`(large=as.integer(size>=100),logs=log(size))]
ep<-merge(ep,workers,by='id');ep<-merge(ep,expfit,by='id');ep[,experience:=pmax(0,e0+e1*t)];ep[,experience2:=experience^2]
ep<-merge(ep,jobattr,by=c('id','job'),all.x=TRUE);ep[is.na(ind),ind:='Unknown']
ep<-ep[id%in%base_types$id&!is.na(tenure)&complete.cases(ep[,.(A,initialedu,initialage,sex,race,initialregion,initiallogs,experience)])]
stopifnot(ep[large==1,.N]==10217L,ep[large==1,uniqueN(id)]==2057L)
samples<-list(Large=ep[large==1],Small=ep[large==0],All=ep)

# ---- Specifications ----
events<-c('EU','EUinv','EE')
specs<-CJ(Sample=names(samples),Event=events,Split=c('HighQ','HighA'),Controls=c('Year FE only','Full R2 controls'),sorted=FALSE)
rhs<-function(split,ctl){
 if(ctl=='Year FE only')return('|calendar')
 paste0('+log1p(tenure)+tenure+logs+',if(split=='HighA')controls_noA else controls,'|ind')
}
fitone<-function(z,s)fepois(as.formula(paste0(s$Event,'~',s$Split,rhs(s$Split,s$Controls))),z,weights=~wt,offset=~log(exposure),vcov=~id,notes=FALSE,warn=FALSE)
attach_split<-function(z,sp,w){z<-merge(z,sp[,.(id,HighQ,HighA,wt=mult)],by='id');z[,wt:=as.numeric(wt)];z}
raw_rates<-function(z)rbindlist(lapply(c('HighQ','HighA'),function(col){zz<-copy(z);hv<-zz[[col]];zz[,High:=hv];zz[!is.na(High),.(Split=col,Workers=uniqueN(id),SpellYears=.N,Exposure=sum(wt*exposure),
 EU=sum(wt*EU)/sum(wt*exposure),EUinv=sum(wt*EUinv)/sum(wt*exposure),EE=sum(wt*EE)/sum(wt*exposure)),by=High]}))
# Aggregate flows on the friction_model spell definitions (data_moments.csv).
flowrates<-function(sp){z<-merge(sf,sp[,.(id,HighQ,HighA,wt=mult)],by='id')
 rbindlist(lapply(c('HighQ','HighA'),function(col){zz<-copy(z);hv<-zz[[col]];zz[,High:=hv];zz[!is.na(High),.(Split=col,Workers=uniqueN(id),
  UE=sum(wt*(event=='UE'))/sum((wt*weeks/52)[state=='U']),EU=sum(wt*(event=='EU'))/sum((wt*weeks/52)[state=='E']),
  EE=sum(wt*(event=='EE'))/sum((wt*weeks/52)[state=='E']),EUinv=sum(wt*(event=='EU'&reason%in%1:5))/sum((wt*weeks/52)[state=='E']),
  Uweeks=sum((wt*weeks)[state=='U']),Eweeks=sum((wt*weeks)[state=='E'])),by=High]}))}
estimate<-function(sp,se=TRUE){
 ss<-lapply(samples,attach_split,sp=sp)
 hz<-rbindlist(lapply(seq_len(nrow(specs)),function(i){s<-specs[i];z<-ss[[s$Sample]];z<-z[!is.na(z[[s$Split]])]
  f<-tryCatch(fitone(z,s),error=function(e)NULL);if(is.null(f))return(cbind(s,LogHR=NA_real_,SE=NA_real_,N=NA_integer_,Workers=NA_integer_))
  cbind(s,LogHR=unname(coef(f)[s$Split]),SE=if(se)unname(se(f)[s$Split]) else NA_real_,N=nobs(f),Workers=uniqueN(z$id[obs(f)]))}))
 rr<-rbindlist(lapply(names(ss),function(k)cbind(Sample=k,raw_rates(ss[[k]]))))
 list(hz=hz,raw=rr,flows=flowrates(sp))
}
base_split[,mult:=1]
pt<-estimate(base_split)
agg<-sf[,.(UE=sum(event=='UE')/sum((weeks/52)[state=='U']),EE=sum(event=='EE')/sum((weeks/52)[state=='E']),EU=sum(event=='EU')/sum((weeks/52)[state=='E']))]
dm<-fread('output/friction_model/data_moments.csv');stopifnot(abs(agg$UE-dm[Key=='UE',Data])<1e-8,abs(agg$EE-dm[Key=='EE',Data])<1e-8,abs(agg$EU-dm[Key=='EU',Data])<1e-8)
print(pt$hz[Sample=='Large'&Controls=='Year FE only']);print(pt$flows)

ids<-unique(pre$id);bh<-list();br<-list();bf<-list();t0<-Sys.time()
for(b in seq_len(B)){
 set.seed(seed+b);mult<-data.table(id=sample(ids,length(ids),TRUE))[,.(mult=.N),by=id]
 sp<-split(scorefit(mult));e<-estimate(sp,FALSE)
 bh[[b]]<-cbind(Draw=b,e$hz[,.(Sample,Event,Split,Controls,LogHR)]);br[[b]]<-cbind(Draw=b,e$raw);bf[[b]]<-cbind(Draw=b,e$flows)
 if(b==5)cat('Seconds per draw:',as.numeric(difftime(Sys.time(),t0,units='secs'))/5,'\n')
 if(b%%25==0){cat('Bootstrap',b,'of',B,'\n');flush.console()}
}
bh<-rbindlist(bh);br<-rbindlist(br);bf<-rbindlist(bf)
q<-function(v,p)quantile(v,p,na.rm=TRUE,names=FALSE)
hci<-bh[,.(BootLower=exp(q(LogHR,.025)),BootUpper=exp(q(LogHR,.975)),BootValid=sum(is.finite(LogHR))),by=.(Sample,Event,Split,Controls)]
hz<-merge(pt$hz,hci,by=c('Sample','Event','Split','Controls'),sort=FALSE)
hz[,`:=`(HazardRatio=exp(LogHR),ClusterLower=exp(LogHR-1.959964*SE),ClusterUpper=exp(LogHR+1.959964*SE))]
# Raw hazards and their high/low ratios, long format.
rl<-function(r,keys)melt(r,id.vars=keys,measure.vars=intersect(c('UE','EU','EUinv','EE'),names(r)),variable.name='Event',value.name='Rate')
rawp<-rl(pt$raw,c('Sample','Split','High'));rawb<-rl(br,c('Draw','Sample','Split','High'))
flp<-rl(pt$flows,c('Split','High'));flb<-rl(bf,c('Draw','Split','High'))
summarize_rates<-function(p,bd,keys){
 lev<-merge(p,bd[,.(RateLower=q(Rate,.025),RateUpper=q(Rate,.975)),by=c(keys,'High')],by=c(keys,'High'))
 w<-dcast(bd,as.formula(paste(paste(c('Draw',keys),collapse='+'),'~High')),value.var='Rate');w[,ratio:=`1`/`0`]
 rp<-dcast(p,as.formula(paste(paste(keys,collapse='+'),'~High')),value.var='Rate');rp[,`:=`(RawRatio=`1`/`0`,Low=`0`,HighRate=`1`)]
 list(levels=lev,ratios=merge(rp[,c(keys,'Low','HighRate','RawRatio'),with=FALSE],w[,.(RatioLower=q(ratio,.025),RatioUpper=q(ratio,.975)),by=keys],by=keys))
}
rs<-summarize_rates(rawp,rawb,c('Sample','Split','Event'));fs<-summarize_rates(flp,flb,c('Split','Event'))
out<-rbindlist(list(
 hz[,.(Block='Poisson hazard ratio High/Low',Sample,Split,Event,Controls,Estimate=HazardRatio,ClusterLower,ClusterUpper,BootLower,BootUpper,BootValid,LowRate=NA_real_,HighRate=NA_real_,N,Workers)],
 rs$ratios[,.(Block='Raw exposure-weighted annual hazard',Sample,Split,Event,Controls='None',Estimate=RawRatio,ClusterLower=NA_real_,ClusterUpper=NA_real_,BootLower=RatioLower,BootUpper=RatioUpper,BootValid=B,LowRate=Low,HighRate,N=NA_integer_,Workers=NA_integer_)],
 fs$ratios[,.(Block='Aggregate flow (friction_model definitions)',Sample='All spells',Split,Event,Controls='None',Estimate=RawRatio,ClusterLower=NA_real_,ClusterUpper=NA_real_,BootLower=RatioLower,BootUpper=RatioUpper,BootValid=B,LowRate=Low,HighRate,N=NA_integer_,Workers=NA_integer_)]),use.names=TRUE)
out[,Split:=fifelse(Split=='HighQ','Q median','AFQT median')]
out[,Note:=fifelse(Block=='Poisson hazard ratio High/Low','Estimate = hazard ratio High/Low','Estimate = HighRate/LowRate; rates per year')]
fwrite(out,file.path(od,'median_split.csv'))
fwrite(rbind(cbind(Kind='Spell-year hazard',rs$levels),cbind(Kind='Aggregate flow',Sample='All spells',fs$levels),fill=TRUE),file.path(od,'median_split_levels.csv'))
fwrite(bh,file.path(od,'median_split_bootstrap.csv'))
write_json(list(timestamp=as.character(Sys.time()),code_sha256=digest(file='paper_final_median.R',algo='sha256'),frozen_inputs=digest(file=frozen,algo='sha256'),bootstrap=B,seed_base=seed,
 split='High = score > median of the 5,822-worker eligible score population (identical to output/m1/minimal/worker_types.csv); bootstrap recomputes score and the weighted median in each draw. AFQT split uses the median of AFQT in the same population.',
 hazards='Large/Small/All spell-years as R2 in paper_final_checks.R; Poisson with log-exposure offset; Year FE only = calendar FE; Full = R2 controls (AFQT split drops continuous AFQT); worker-clustered',
 flows='friction_model sf spells: UE per U-year, EU/EE per E-year, unweighted; matches data_moments.csv'),
 file.path(od,'median_split.json'),pretty=TRUE,auto_unbox=TRUE)
print(out[,.(Block=substr(Block,1,12),Sample,Split,Event,Controls=substr(Controls,1,8),Estimate,ClusterLower,ClusterUpper,BootLower,BootUpper,LowRate,HighRate)],nrows=200)
