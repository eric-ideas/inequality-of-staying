# High-low gap in annual employer-to-employer rates on the 1994-2000 flow spells that give the
# aggregate EE target (friction_model.R), with a worker-cluster bootstrap.
# Run: Rscript paper_final_eegap.R   -> output/paper_final/ee_gap.csv
library(data.table)
x<-readRDS('output/friction_model/inputs.rds');sf<-copy(x$sf)
t<-fread('output/m1/minimal/worker_types.csv')
per<-merge(sf,t[,.(id,High)],by='id')[state=='E',.(ee=sum(event=='EE'),yrs=sum(weeks/52)),by=.(id,High)]
gap<-function(p)p[High==1,sum(ee)/sum(yrs)]-p[High==0,sum(ee)/sum(yrs)]
set.seed(20261101L);ids<-unique(per$id)
bs<-replicate(999,gap(merge(data.table(id=sample(ids,replace=TRUE)),per,by='id')))
g<-gap(per);se<-sd(bs)
fwrite(data.table(EEGap=g,SE=se,Lower=g-1.96*se,Upper=g+1.96*se,Workers=length(ids),
                  EEHigh=per[High==1,sum(ee)/sum(yrs)],EELow=per[High==0,sum(ee)/sum(yrs)]),
       'output/paper_final/ee_gap.csv')
