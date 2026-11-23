args<-commandArgs(TRUE); out<-args[1]; reps<-as.integer(args[2]); if(is.na(reps)||reps<2)stop('At least two independent replicates required')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(p in c('glmnet','ranger','gbm','ggplot2','jsonlite'))if(!requireNamespace(p,quietly=TRUE))stop('Missing package: ',p)
set.seed(20261123)
auc<-function(y,p){if(length(unique(y))<2)return(NA_real_);(sum(rank(p)[y==1])-sum(y==1)*(sum(y==1)+1)/2)/(sum(y==1)*sum(y==0))}
ap<-function(y,p){o<-order(p,decreasing=TRUE);yy<-y[o];scores<-p[o];ends<-c(which(diff(scores)!=0),length(y));tp<-cumsum(yy)[ends];recall<-tp/sum(yy);sum(diff(c(0,recall))*(tp/ends))}
metrics<-function(y,p){p<-pmin(pmax(p,1e-6),1-1e-6);z<-qlogis(p);cal<-suppressWarnings(glm(y~z,family=binomial()));c(auroc=auc(y,p),average_precision=ap(y,p),brier=mean((p-y)^2),log_loss=-mean(y*log(p)+(1-y)*log1p(-p)),calibration_intercept=unname(coef(cal)[1]),calibration_slope=unname(coef(cal)[2]),prevalence=mean(y))}
generate<-function(seed,scenario){
 set.seed(seed);L<-16;P<-60
 # Clonal founders generate correlated neutral variants; independent gene gain/loss
 # introduces horizontal acquisition and imperfect lineage-resistance correlation.
 founder<-matrix(rbinom(L*P,1,.5),L,P);gene_founder<-matrix(rbinom(L*6,1,.3),L,6)
 nuisance<-rnorm(L,0,if(scenario=='lineage_confounding')1.5 else .2)
 cohort<-function(lineages,n,novel=FALSE){
  lineage<-rep(lineages,length.out=n);lineage<-sample(lineage)
  x<-founder[lineage,,drop=FALSE];flip<-matrix(runif(n*P)<.025,n,P);x[flip]<-1-x[flip]
  g<-gene_founder[lineage,,drop=FALSE];gainloss<-matrix(runif(n*6)<.12,n,6);g[gainloss]<-1-g[gainloss]
  eta<- -2+2*g[,1]+1.6*g[,2]+.8*g[,1]*g[,2]+nuisance[lineage]
  if(scenario=='null')eta<-rep(-1.4,n)
  if(novel && scenario=='mechanism_shift')eta<- -2+2*g[,3]+1.6*g[,4]+nuisance[lineage]
  prob<-plogis(eta);y<-rbinom(n,1,prob)
  x<-cbind(g,x);colnames(x)<-c(paste0('gene',1:6),paste0('neutral_snp',1:P))
  list(x=x,y=y,lineage=lineage,truth_probability=prob)
 }
 list(train=cohort(1:12,360),within=cohort(1:12,180),novel=cohort(13:16,180,TRUE))
}
rows<-list();preds<-list();importance<-list();k<-0
for(scenario in c('stable_mechanisms','lineage_confounding','mechanism_shift','null'))for(rep in seq_len(reps)){
 dat<-generate(40000+rep,scenario);tr<-dat$train
 stopifnot(length(intersect(unique(tr$lineage),unique(dat$novel$lineage)))==0,all(is.finite(tr$x)))
 # Hyperparameters fixed before evaluation, common feature matrix, no test tuning.
 ridge<-glmnet::glmnet(tr$x,tr$y,family='binomial',alpha=0,lambda=.1,standardize=TRUE)
 rf<-ranger::ranger(x=as.data.frame(tr$x),y=factor(tr$y,levels=c(0,1)),probability=TRUE,num.trees=200,mtry=8,min.node.size=10,seed=50000+rep,num.threads=1,importance='permutation')
 trainframe<-data.frame(y=tr$y,tr$x)
 boost<-gbm::gbm(y~.,data=trainframe,distribution='bernoulli',n.trees=250,interaction.depth=2,shrinkage=.03,n.minobsinnode=10,bag.fraction=.8,verbose=FALSE)
 for(domain in c('within','novel')){
  te<-dat[[domain]]
  ps<-list(ridge=drop(predict(ridge,te$x,type='response',s=.1)),random_forest=predict(rf,as.data.frame(te$x))$predictions[,'1'],gradient_boosting=as.numeric(predict(boost,as.data.frame(te$x),n.trees=250,type='response')),generating_oracle=te$truth_probability)
  for(model in names(ps)){
   k<-k+1; mm<-metrics(te$y,ps[[model]])
   rows[[k]]<-data.frame(scenario,replicate=rep,domain,model,as.list(mm),n=length(te$y))
   if(rep==1)preds[[length(preds)+1]]<-data.frame(scenario,domain,model,y=te$y,p=ps[[model]],lineage=te$lineage)
  }
 }
 importance[[length(importance)+1]]<-data.frame(scenario,replicate=rep,feature=names(rf$variable.importance),importance=unname(rf$variable.importance))
}
results<-do.call(rbind,rows);stopifnot(nrow(results)==reps*4*2*4,all(is.finite(results$auroc)),all(results$auroc>=0 & results$auroc<=1))
write.csv(results,file.path(out,'replicate_metrics.csv'),row.names=FALSE)
pr<-do.call(rbind,preds);write.csv(pr,file.path(out,'example_predictions.csv'),row.names=FALSE)
im<-do.call(rbind,importance);write.csv(im,file.path(out,'feature_importance.csv'),row.names=FALSE)
groups<-split(results,interaction(results$scenario,results$domain,results$model,drop=TRUE))
summary<-do.call(rbind,lapply(groups,function(x){se<-sd(x$auroc)/sqrt(nrow(x));data.frame(scenario=x$scenario[1],domain=x$domain[1],model=x$model[1],replicates=nrow(x),auroc=mean(x$auroc),mc_lower=mean(x$auroc)-qt(.975,nrow(x)-1)*se,mc_upper=mean(x$auroc)+qt(.975,nrow(x)-1)*se,average_precision=mean(x$average_precision),brier=mean(x$brier),calibration_slope=mean(x$calibration_slope))}))
rownames(summary)<-NULL;write.csv(summary,file.path(out,'summary.csv'),row.names=FALSE)
paired<-merge(results[results$domain=='within',],results[results$domain=='novel',],by=c('scenario','replicate','model'),suffixes=c('_within','_novel'))
paired$auroc_change<-paired$auroc_novel-paired$auroc_within;write.csv(paired,file.path(out,'paired_domain_differences.csv'),row.names=FALSE)
library(ggplot2)
theme_set(theme_bw(base_size=11))
p<-ggplot(summary,aes(model,auroc,color=domain))+geom_point(position=position_dodge(.4))+geom_errorbar(aes(ymin=mc_lower,ymax=mc_upper),width=.2,position=position_dodge(.4))+facet_wrap(~scenario)+coord_flip()+labs(x=NULL,y='Mean AUROC and 95% Monte Carlo interval',color='Test population')
ggsave(file.path(out,'discrimination.png'),p,width=11,height=5,dpi=300)
p<-ggplot(results,aes(model,brier,fill=domain))+geom_boxplot(outlier.size=.3)+facet_wrap(~scenario)+coord_flip()+labs(x=NULL,y='Brier score',fill='Test population')
ggsave(file.path(out,'brier.png'),p,width=11,height=5,dpi=300)
pr$bin<-pmin(9,floor(pr$p*10));cal<-aggregate(cbind(p,y)~scenario+domain+model+bin,pr,mean)
p<-ggplot(cal,aes(p,y,color=model))+geom_abline(slope=1,intercept=0,linetype=2)+geom_point()+geom_line()+facet_grid(scenario~domain)+labs(x='Mean predicted probability',y='Observed fraction resistant',subtitle='First replicate only; descriptive fixed-width probability bins')
ggsave(file.path(out,'calibration.png'),p,width=10,height=8,dpi=300)
jsonlite::write_json(list(passed=TRUE,replicates=reps,metric_records=nrow(results),features=66,training_n=360,within_test_n=180,novel_test_n=180,test_tuning=FALSE,novel_lineage_overlap=0,unit_tests=list(auc_perfect=auc(c(0,0,1,1),c(.1,.2,.8,.9))==1,auc_ties=auc(c(0,1),c(.5,.5))==.5,average_precision_ties=ap(c(0,1),c(.5,.5))==.5)),file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat('Completed',nrow(results),'evaluation records\n')
