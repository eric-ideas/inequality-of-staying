# Stationary large-share decomposition with employer-change flows.
# Run: Rscript paper_final_decomp.R   (B=<draws> to change the bootstrap size)
# Interview-pair states follow recruitment_checks.rmd. The employer version reclassifies
# S/L crossings at the same employer (workplace growth or shrinkage) as no change.
library(data.table);library(fixest);library(jsonlite);library(digest);setDTthreads(2);setFixest_nthreads(1)
od<-'output/paper_final';dir.create(od,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv('B','399'))
clean<-function(v){v[v<0]<-NA;v}
x<-readRDS('output/friction_model/inputs.rds');pre<-copy(x$pre)
for(z in as.list(parse('friction_model.R'))){
 if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&as.character(z[[2]])=='scorefit'&&is.call(z[[3]]))eval(z)
}
base_types<-scorefit()
p<-copy(readRDS('data/derived/stylizedfact_analysis.rds')$panel)
fmeta<-fread('output/stylizedfact/base_variable_map.csv');fw<-as.data.table(readRDS('data/derived/stylizedfact_base.rds')$data)
ref<-function(q,y=NULL){a<-fmeta[qname==q&(is.null(y)|survey%in%as.character(y)),code];stopifnot(length(a)==1);a}
nlsy<-function(q,y=NULL)clean(fw[[ref(q,y)]])
fids<-nlsy('CASEID',1979)
roundstates<-rbindlist(lapply(seq(1994,2018,2),function(y){
 yy<-nlsy('CURDATE~Y',y);yy[which(yy<100)]<-yy[which(yy<100)]+1900;mm<-nlsy('CURDATE~M',y)
 ss<-nlsy('QES-FIRMSZ2.01',y);ss[ss==99995|ss<=0]<-NA_real_
 cow<-nlsy(if(y==2006)'COWALL-EMP_REVISED.01' else 'COWALL-EMP.01',y)
 cur<-nlsy('QES-23.01',y);emp<-nlsy('DOI_EMPLOYED',y)
 data.table(id=fids,year=y,month=yy*12+mm-1,age=nlsy('AGEATINT',y),state=fcase(emp==0,'U',emp==1&cur==1&cow%in%c(2,3)&ss>=100,'L',emp==1&cur==1&cow%in%c(2,3)&ss<100,'S',default=NA_character_))
}))
# Longitudinal job number of round job 1, as in recruitment_checks.rmd.
emap<-fmeta[grepl('^EMPLOYERS_ALL_ID_[0-9]{4}\\.[0-9]{2}$',qname)]
emap[,`:=`(year=as.integer(sub('.*_([0-9]{4})\\..*','\\1',qname)),job=as.integer(sub('.*\\.','',qname)))]
mainids<-rbindlist(lapply(seq_len(nrow(emap)),function(k){m<-emap[k];ii<-which(fw[[m$code]]==1);data.table(id=fids[ii],year=m$year,job=m$job)}))
stopifnot(!anyDuplicated(mainids[,.(id,year)]))
rm(fw)
roundstates<-merge(roundstates,mainids,by=c('id','year'),all.x=TRUE)
rtypes<-unique(p[!is.na(Q),.(id,Q,A,holdout)]);stopifnot(!anyDuplicated(rtypes$id))
quart<-function(v,r)findInterval(v,quantile(r,c(.25,.5,.75),names=FALSE,na.rm=TRUE))+1L
rtypes[,`:=`(qQ=quart(Q,Q[holdout==FALSE]),qA=quart(A,A[holdout==FALSE]))]
rtypes<-merge(rtypes,base_types[,.(id,paperscore=score)],by='id',all.x=TRUE);rtypes[,qP:=quart(paperscore,paperscore)]
roundstates<-merge(roundstates,rtypes,by='id');setorder(roundstates,id,year)
roundstates[,`:=`(nextyear=shift(year,type='lead'),nextmonth=shift(month,type='lead'),nextstate=shift(state,type='lead'),nextjob=shift(job,type='lead')),by=id]
flow<-roundstates[nextyear==year+2&between(age,25,55)&between(nextmonth-month,22,26)&!is.na(state)&!is.na(nextstate)]
flow[,cross:=state%in%c('S','L')&nextstate%in%c('S','L')&state!=nextstate]
flow[,crosstype:=fcase(!cross,'None',is.na(job)|is.na(nextjob),'Unknown employer',job==nextjob,'Same employer',default='Different employer')]
# Employer version: a same-employer crossing keeps the origin size class.
flow[,nextemp:=fifelse(crosstype=='Same employer',state,nextstate)]
S<-c('U','S','L')
stationary<-function(M){e<-eigen(t(M));v<-Re(e$vectors[,which.min(abs(e$values-1))]);v<-v/sum(v);v[3]/(v[2]+v[3])}
decomp<-function(f,qv,to,w){
 P<-lapply(1:4,function(q){ii<-which(f[[qv]]==q);k<-(match(f$state[ii],S)-1L)*3L+match(f[[to]][ii],S)
  M<-matrix(vapply(1:9,function(j)sum(w[ii][k==j]),0),3,3,byrow=TRUE);M/rowSums(M)})
 base<-stationary(P[[4]])-stationary(P[[1]])
 sw<-vapply(1:3,function(i){M<-P[[4]];M[i,]<-P[[1]][i,];1-(stationary(M)-stationary(P[[1]]))/base},0)
 c(Q1=stationary(P[[1]]),Q4=stationary(P[[4]]),Gap=base,Share_U_row=sw[1],Share_S_row=sw[2],Share_L_row=sw[3],
   UL_given_exit_Q1=P[[1]][1,3]/(1-P[[1]][1,1]),UL_given_exit_Q4=P[[4]][1,3]/(1-P[[4]][1,1]),
   SL_given_exit_Q1=P[[1]][2,3]/(1-P[[1]][2,2]),SL_given_exit_Q4=P[[4]][2,3]/(1-P[[4]][2,2]),
   SL_Q1=P[[1]][2,3],SL_Q4=P[[4]][2,3],LU_Q1=P[[1]][3,1],LU_Q4=P[[4]][3,1],LS_Q1=P[[1]][3,2],LS_Q4=P[[4]][3,2],SU_Q1=P[[1]][2,1],SU_Q4=P[[4]][2,1])
}
versions<-list(
 Interview=list(data=flow,to='nextstate',label='Interview size class (recruitment_checks)'),
 Employer=list(data=flow,to='nextemp',label='Employer change required for S/L crossing'),
 EmployerKnown=list(data=flow[crosstype!='Unknown employer'],to='nextemp',label='Employer change required; unknown-employer crossings dropped'))
groups<-c(qQ='Q (recruitment_checks quartiles)',qA='AFQT quartiles',qP='Paper score quartiles')
out<-list();draws<-list()
for(v in names(versions))for(qv in names(groups)){
 ff<-versions[[v]]$data[!is.na(get(qv))];to<-versions[[v]]$to
 pt<-decomp(ff,qv,to,rep(1,nrow(ff)));fid<-unique(ff$id);pos<-match(ff$id,fid)
 set.seed(791026L)
 bd<-t(vapply(1:B,function(b){w<-tabulate(sample.int(length(fid),length(fid),TRUE),nbins=length(fid));tryCatch(decomp(ff,qv,to,w[pos]),error=function(e)rep(NA_real_,length(pt)))},pt))
 draws[[paste(v,qv)]]<-data.table(Version=v,Grouping=groups[[qv]],Draw=rep(1:B,ncol(bd)),Quantity=rep(names(pt),each=B),Estimate=as.vector(bd))
 out[[paste(v,qv)]]<-data.table(Version=versions[[v]]$label,Grouping=groups[[qv]],Quantity=names(pt),Estimate=unname(pt),
  BootMean=colMeans(bd,na.rm=TRUE),Lower=apply(bd,2,quantile,.025,na.rm=TRUE),Upper=apply(bd,2,quantile,.975,na.rm=TRUE),Valid=colSums(is.finite(bd)),Pairs=nrow(ff),Workers=length(fid))
}
res<-rbindlist(out)
res[,Covers:=Estimate>=Lower&Estimate<=Upper]
fwrite(res,file.path(od,'stationary_decomposition_employer.csv'));fwrite(rbindlist(draws),file.path(od,'stationary_decomposition_employer_draws.csv'))
audit<-flow[cross==TRUE,.N,by=.(Direction=paste(state,'to',nextstate),crosstype,qP)][order(Direction,crosstype,qP)]
fwrite(audit,file.path(od,'stationary_decomposition_crossings.csv'))
write_json(list(timestamp=as.character(Sys.time()),code_sha256=digest(file='paper_final_decomp.R',algo='sha256'),bootstrap=B,seed=791026L,
 sample='recruitment_checks interview pairs 1994-2018, ages 25-55, 22-26 months apart; U is all nonemployment',
 employer_rule='S<->L crossings with the same EMPLOYERS_ALL_ID job number keep the origin class; unknown employer kept unless dropped',
 bootstrap_rule='worker resampling with quartile assignments held fixed; percentile intervals'),
 file.path(od,'stationary_decomposition_employer.json'),pretty=TRUE,auto_unbox=TRUE)
print(res[Quantity%in%c('Q1','Q4','Gap','Share_U_row','Share_S_row','Share_L_row','SL_Q1','SL_Q4','LU_Q1','LU_Q4'),.(Version=substr(Version,1,22),Grouping=substr(Grouping,1,12),Quantity,Estimate,BootMean,Lower,Upper,Valid,Covers)],nrows=200)
print(audit)
