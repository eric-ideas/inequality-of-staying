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
stopifnot(ep[size>=100,.N]==10217L,ep[size>=100,uniqueN(id)]==2057L)

# ---- Workplace-size thresholds: sorting gap and exit-to-nonemployment hazard ratios ----
# Gap: 1994-2000 worker-year panel of m1.R (minimal), each worker weighted equally, High from m1 worker types.
post<-merge(readRDS('data/derived/worker_effect_analysis.rds')$post,m1types[,.(id,High)],by='id')
post[,wt:=1/.N,by=id]
stopifnot(nrow(post)==14148L,uniqueN(post$id)==4588L)
ep<-merge(ep,base_split[,.(id,HighQ,HighA)],by='id')
res<-rbindlist(lapply(c(50,100,200,500),function(cut){
 post[,big:=as.integer(size>=cut)]
 g<-feols(big~High,post,weights=~wt,vcov=~id,notes=FALSE)
 hr<-function(z,split){f<-fepois(as.formula(paste0('EU~',split,'|calendar')),z,offset=~log(exposure),vcov=~id,notes=FALSE,warn=FALSE)
  b<-coef(f)[split];s<-se(f)[split];c(exp(b),exp(b-1.959964*s),exp(b+1.959964*s))}
 L<-ep[size>=cut];S<-ep[size<cut]
 hl<-hr(L,'HighQ');hs<-hr(S,'HighQ');ha<-hr(L[!is.na(HighA)],'HighA')
 data.table(Threshold=cut,LargeShare=post[,weighted.mean(big,wt)],
  Gap=100*coef(g)['High'],GapLo=100*(coef(g)['High']-1.959964*se(g)['High']),GapHi=100*(coef(g)['High']+1.959964*se(g)['High']),
  EULarge=hl[1],EULargeLo=hl[2],EULargeHi=hl[3],EUSmall=hs[1],EUSmallLo=hs[2],EUSmallHi=hs[3],
  EULargeAFQT=ha[1],EULargeAFQTLo=ha[2],EULargeAFQTHi=ha[3],LargeSpellYears=nrow(L),LargeWorkers=uniqueN(L$id))
}))
print(res,digits=3)
fwrite(res,file.path(od,'thresholds.csv'))
# LaTeX rows for the appendix table
f1<-function(x)sprintf('%.1f',x);f2<-function(x)sprintf('%.2f',x)
rows<-res[,sprintf('%s%d & %s & %s [%s, %s] & %s [%s, %s] & %s [%s, %s] & %s [%s, %s] \\\\',
 fifelse(Threshold==100,'\\textbf{',''),Threshold,f1(100*LargeShare),f1(Gap),f1(GapLo),f1(GapHi),
 f2(EULarge),f2(EULargeLo),f2(EULargeHi),f2(EUSmall),f2(EUSmallLo),f2(EUSmallHi),f2(EULargeAFQT),f2(EULargeAFQTLo),f2(EULargeAFQTHi))]
rows<-sub('^\\\\textbf\\{100 ','\\\\textbf{100} ',rows)
writeLines(c('% Generated by paper_final_thresholds.R',rows,'\\hline'),file.path(od,'thresholds_rows.tex'))
