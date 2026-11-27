source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])),'helpers.R'),encoding='UTF-8')
# Evaluate only the original generator definition, never the prediction loops.
expressions<-parse('scripts/analyse.R');selected<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('generate')),as.list(expressions));stopifnot(length(selected)==1)
env<-new.env(parent=globalenv());eval(selected[[1]],envir=env);dat<-env$generate(40001,'stable_mechanisms')
cohort<-do.call(rbind,lapply(names(dat),function(n){z<-dat[[n]];data.frame(isolate=paste0(n,'_',seq_along(z$y)),sampling_block=n,lineage=z$lineage,phenotype=z$y,z$x[,paste0('gene',1:6),drop=FALSE])}))
rownames(cohort)<-NULL;stopifnot(nrow(cohort)==720,!anyDuplicated(cohort$isolate),!anyNA(cohort),all(cohort$phenotype %in% 0:1))
original<-read.csv('results/analysis/example_predictions.csv')
for(n in c('within','novel')){z<-original[original$scenario=='stable_mechanisms'&original$domain==n&original$model=='ridge',];stopifnot(identical(as.integer(z$y),as.integer(dat[[n]]$y)),identical(as.integer(z$lineage),as.integer(dat[[n]]$lineage)))}
write.csv(cohort,file.path(ep,'synthetic_association_cohort.csv'),row.names=FALSE)
jsonlite::write_json(list(seed=40001,scenario='stable_mechanisms',generator_source='scripts/analyse.R generate definition only',generator_source_sha256=digest::digest(file='scripts/analyse.R',algo='sha256'),outcomes_and_lineages_match_existing_first_replicate=TRUE,records=720,block_sizes=c(train=360,within=180,novel=180),latent_generating_probabilities_used_as_predictors=FALSE),file.path(ep,'cohort_provenance.json'),pretty=TRUE,auto_unbox=TRUE)
lineage<-do.call(rbind,lapply(split(cohort,cohort$lineage),function(z){n<-nrow(z);k<-sum(z$phenotype);ci<-wilson(k,n);data.frame(Lineage=paste0('L',z$lineage[1]),N=n,Resistant=k,Proportion=k/n,lower=ci[1,1],upper=ci[1,2],Gene1_percent=mean(z$gene1)*100,Gene2_percent=mean(z$gene2)*100)}));rownames(lineage)<-NULL
save_table('lineage',data.frame(Lineage=lineage$Lineage,N=lineage$N,Resistant=lineage$Resistant,`Percent resistant (95% CI)`=fmtci(100*lineage$Proportion,100*lineage$lower,100*lineage$upper,1),`Gene 1 percent`=round(lineage$Gene1_percent,1),`Gene 2 percent`=round(lineage$Gene2_percent,1),check.names=FALSE),'Table 1 Resistance and gene carriage across the 16 sampled synthetic lineages')
profiles<-do.call(rbind,lapply(split(cohort,interaction(cohort$gene1,cohort$gene2)),function(z){n<-nrow(z);k<-sum(z$phenotype);ci<-wilson(k,n);data.frame(Gene1=z$gene1[1],Gene2=z$gene2[1],N=n,Resistant=k,Proportion=k/n,lower=ci[1,1],upper=ci[1,2])}));rownames(profiles)<-NULL
save_table('profiles',data.frame(`Gene 1`=profiles$Gene1,`Gene 2`=profiles$Gene2,N=profiles$N,Resistant=profiles$Resistant,`Percent resistant (95% CI)`=fmtci(100*profiles$Proportion,100*profiles$lower,100*profiles$upper,1),check.names=FALSE),'Table 2 Observed generated resistance by joint gene carriage pattern')
cohort$lineage<-factor(cohort$lineage)
fit<-glm(phenotype~gene1*gene2+lineage,data=cohort,family=binomial());additive<-glm(phenotype~gene1+gene2+lineage,data=cohort,family=binomial());unadjusted<-glm(phenotype~gene1*gene2,data=cohort,family=binomial())
stopifnot(fit$converged,fit$rank==length(coef(fit)),!separation(fit))
terms<-tidy_hc3(fit,exponentiate=TRUE);write.csv(terms,file.path(ep,'adjusted_coefficients.csv'),row.names=FALSE)
V<-sandwich::vcovHC(fit,type='HC3');b<-coef(fit)
contrast<-function(g,modifier,value){L<-setNames(rep(0,length(b)),names(b));L[g]<-1;if(value==1)L['gene1:gene2']<-1;v<-sum(L*b);se<-sqrt(as.numeric(t(L)%*%V%*%L));data.frame(Contrast=paste(g,'present vs absent when',modifier,'=',value),estimate=exp(v),conf.low=exp(v-qnorm(.975)*se),conf.high=exp(v+qnorm(.975)*se),p=2*pnorm(-abs(v/se)))}
contrasts<-rbind(contrast('gene1','gene2',0),contrast('gene1','gene2',1),contrast('gene2','gene1',0),contrast('gene2','gene1',1))
save_table('contrasts',data.frame(Contrast=contrasts$Contrast,`Lineage adjusted OR (95% CI)`=fmtci(contrasts$estimate,contrasts$conf.low,contrasts$conf.high),P=fmtp(contrasts$p),check.names=FALSE),'Table 3 Conditional gene associations with HC3 intervals')
gt<-gtsummary::tbl_regression(fit,exponentiate=TRUE,tidy_fun=tidy_hc3,include=c(gene1,gene2,`gene1:gene2`),label=list(gene1~'Gene 1 when gene 2 absent',gene2~'Gene 2 when gene 1 absent',`gene1:gene2`~'Gene 1 by gene 2 interaction'))
save_table('model',gt,'Table 4 Model coefficients for the prespecified gene terms adjusted for lineage')
lr<-anova(additive,fit,test='LRT');interaction_p<-lr$`Pr(>Chi)`[2]
un<-tidy_hc3(unadjusted,exponentiate=TRUE);model_check<-data.frame(Check=c('Cohort reconstruction','Outcome and genotype completeness','Model convergence and rank','Complete or quasi separation','Interaction likelihood ratio test','Influence'),Finding=c('Seed 40001; saved first-replicate outcomes and lineages reproduced','720 complete records; no exclusions',sprintf('Converged; rank %d of %d',fit$rank,length(coef(fit))),'Not detected by linear programming',paste('p',fmtp(interaction_p)),sprintf('%d records exceed Cook distance 4/N; all retained',sum(cooks.distance(fit)>4/nrow(cohort)))))
save_table('diagnostics',model_check,'Table S1 Reconstruction and model diagnostic checks')
write.csv(data.frame(isolate=cohort$isolate,cooks=cooks.distance(fit),leverage=hatvalues(fit)),file.path(ep,'influence.csv'),row.names=FALSE)
checks$records<-720;checks$lineages<-16;checks$events<-sum(cohort$phenotype);checks$generator_reconstructed_original_first_replicate<-TRUE;checks$no_prediction_models_refitted<-TRUE;checks$logistic_model<-list(converged=TRUE,separation=FALSE,rank=fit$rank,interaction_p=interaction_p)
lineage$Lineage<-factor(lineage$Lineage,levels=paste0('L',1:16))
f1<-save_plot('lineage_resistance',ggplot(lineage,aes(Proportion,Lineage))+geom_errorbar(aes(xmin=lower,xmax=upper),orientation='y',width=.18,colour='#167D9A')+geom_point(colour='#167D9A',size=2)+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1))+labs(x='Generated resistant phenotype proportion with Wilson 95% CI',y='Synthetic lineage',title='Resistance distribution across bacterial lineages',subtitle='720 synthetic isolates; 45 per lineage by design'),8,5)
profiles$Pattern<-paste0('G1=',profiles$Gene1,', G2=',profiles$Gene2)
f2<-save_plot('gene_profiles',ggplot(profiles,aes(Pattern,Proportion))+geom_pointrange(aes(ymin=lower,ymax=upper),colour='#167D9A')+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+labs(x='Prespecified fictional gene carriage pattern',y='Generated resistant phenotype proportion',title='Phenotypic resistance by joint gene carriage',subtitle='Observed proportions; differences can reflect lineage composition'),8,4)
f3<-save_plot('conditional_associations',ggplot(contrasts,aes(estimate,reorder(Contrast,estimate)))+geom_vline(xintercept=1,linetype=2)+geom_errorbar(aes(xmin=conf.low,xmax=conf.high),orientation='y',width=.18,colour='#167D9A')+geom_point(colour='#167D9A',size=2.3)+scale_x_log10()+labs(x='Lineage adjusted odds ratio with HC3 95% CI',y=NULL,title='Gene carriage associations conditional on the other gene',subtitle='One interaction model; gene labels denote synthetic mechanisms'),9,4)
hm<-do.call(rbind,lapply(levels(cohort$lineage),function(l)data.frame(Lineage=paste0('L',l),Gene=paste0('gene',1:6),Percent=colMeans(cohort[cohort$lineage==l,paste0('gene',1:6)])*100)))
hm$Lineage<-factor(hm$Lineage,levels=paste0('L',1:16))
f4<-save_plot('gene_carriage_heatmap',ggplot(hm,aes(Gene,Lineage,fill=Percent))+geom_tile(colour='white')+scale_fill_gradient(low='#F0F6F8',high='#167D9A',limits=c(0,100))+labs(x='Synthetic gene indicator',y='Synthetic lineage',fill='Carriage %',title='Gene carriage distributions differ across lineages',subtitle='Genes 1 and 2 enter the resistance generator; other genes are descriptive'),7,5.5)
body<-paste0(r"(## Abstract

**Background.** The distribution of resistance across bacterial lineages can reflect both gene carriage and population structure. **Aim.** To describe generated resistance across lineages and estimate gene-phenotype associations conditional on lineage in a fixed synthetic population. **Methods.** We reconstructed the original stable-mechanism first replicate using its unchanged generator and seed. The 720 isolates comprised three sampling blocks and 16 lineages. R provided descriptive proportions, gene-carriage summaries and lineage-adjusted logistic regression with a gene interaction. The earlier machine-learning benchmarks were preserved as supplementary analyses.

)",sprintf('**Results.** There were %d generated resistant phenotypes among 720 isolates. Gene 1 had adjusted OR %s when gene 2 was absent and %s when gene 2 was present. The gene interaction likelihood-ratio p value was %s. **Conclusion.** Resistance and carriage varied across simulated lineages. Conditional associations describe the specified synthetic mechanism and do not identify clinical biomarkers.\n\n',sum(cohort$phenotype),fmtci(contrasts$estimate[1],contrasts$conf.low[1],contrasts$conf.high[1]),fmtci(contrasts$estimate[2],contrasts$conf.low[2],contrasts$conf.high[2]),fmtp(interaction_p)),r"(## Introduction

An epidemiological analysis of resistance asks which sampled groups carry resistant phenotypes and how genetic characteristics relate to those phenotypes. Bacterial ancestry can influence gene carriage, so marginal gene associations may differ from associations conditional on lineage. This report addresses those substantive questions in a transparent synthetic example. It does not use predictive accuracy as the primary outcome.

### Aim and objectives

The aim was to characterise resistance distribution and prespecified gene-phenotype associations across simulated bacterial lineages. Objectives were to describe lineage-specific phenotype and gene-carriage proportions; examine joint carriage of two prespecified genes; estimate their conditional associations after lineage adjustment; and assess whether the association of one gene varies with the other. The study is an analytical cross-sectional isolate example, with no clinical recruitment population.

## Methods

### Data generation and reconstruction

No original prediction outputs were modified. The existing generator function was evaluated alone, using seed 40001 and the stable-mechanism scenario. It recreates 360 original training records, 180 additional represented-lineage records and 180 novel-lineage records. For this association analysis those blocks form one 720-isolate population under the same stable phenotype mechanism. The original block labels are retained as sampling provenance, not clinical exposures. Saved first-replicate outcome and lineage sequences were independently checked against the reconstruction.

Each of 16 lineages contributes 45 isolates by design, so their relative frequencies are imposed. Six fictional binary gene indicators follow lineage founders with independent gain/loss probability 0.12. Sixty neutral genomic features existed in the original prediction generator but are not candidate discoveries in this analysis. Genes 1 and 2 were chosen because they define the known generating mechanism; their recovery cannot be presented as an unbiased biomarker discovery. No real antimicrobial, species, patient phenotype, hospital, specimen or sampling date is represented.

### Outcome and association model

The binary phenotype is generated resistance, coded 1 versus 0. Under this scenario,

$$Y_i\sim\operatorname{Bernoulli}(p_i),\qquad\operatorname{logit}(p_i)=-2+2G_{i1}+1.6G_{i2}+0.8G_{i1}G_{i2}+u_{l(i)}.$$

This equation defines the simulation and is not an empirical clinical model. The fitted association model was

$$\operatorname{logit}\Pr(Y_i=1)=\alpha+\beta_1G_{i1}+\beta_2G_{i2}+\beta_{12}G_{i1}G_{i2}+\sum_{l=2}^{16}\gamma_l I\{l(i)=l\}.$$

Lineage was represented by fixed indicators. No generating probability or latent lineage random effect entered as an observed predictor. HC3 sandwich Wald intervals accompanied odds ratios. For gene 1 at gene-2 state g, the conditional OR was exp(beta1+g beta12); its standard error used the full coefficient covariance. A nested likelihood-ratio test compared the interaction model with the additive gene model. Interaction was assessed directly rather than by comparing separate significance labels.

Descriptive resistance proportions used Wilson intervals. We verified unique isolate identifiers, complete binary variables, full model rank, convergence, finite covariance and absence of detected complete or quasi separation by linear programming. Cook distances described influence without automatic exclusions. Binary genes and categorical lineage indicators do not require normal predictors or a continuous-predictor linearity test. The model assumes independent generated isolates conditional on their lineage and gene states. HC3 does not remove selection effects or unspecified clonal dependence in real data. All tests are exploratory.

## Results

### Resistance and carriage across lineages

All 720 records were complete and retained. The table describes the fixed equal-sized lineage samples, rather than lineage frequencies in a hospital or national surveillance population. Resistance proportions differed alongside gene-carriage distributions.

)",T('lineage'),r"(

The lineage plot shows the size and uncertainty of differences within the generated sample. Its intervals describe independent synthetic observations under the model, not a complex clinical sampling design.

)",F(f1,'Figure 1 Resistance proportions in the 16 synthetic lineage samples'),r"(

The heatmap displays how carriage differs between lineages, supplying population-structure context for the association models. Variation in the other four genes does not by itself establish a resistance mechanism.

)",F(f4,'Figure 2 Gene carriage proportions by synthetic lineage'),r"(

### Joint gene carriage and adjusted associations

Observed joint-carriage groups have different resistance proportions. These are marginal group descriptions, so lineage composition and the other gene must be considered before interpreting an individual gene association.

)",T('profiles'),'\n\n',F(f2,'Figure 3 Observed resistance by joint gene carriage pattern'),r"(

The interaction model supplies conditional associations for each gene. A ratio of conditional odds ratios measures modification on the odds scale. The formal interaction test evaluates whether the data distinguish the fitted interaction from an additive logit relationship; the point estimates alone do not establish a clinical biological interaction.

)",T('contrasts'),'\n\n',sprintf('The interaction likelihood-ratio p value was %s. %s The full gene-term table shows the main effects at absence of the other gene and the multiplicative interaction term. Their interpretation depends on that reference coding.\n\n',fmtp(interaction_p),if(interaction_p<.05)'The cohort supports modification of one gene association by the other on the odds scale under this model.' else 'This cohort does not provide clear evidence of modification of one gene association by the other on the odds scale.'),T('model'),'\n\n',F(f3,'Figure 4 Conditional gene associations from the lineage adjusted interaction model'),r"(

## Discussion

The study asks about the distribution and correlates of resistance, with lineage representing population structure. The generated data permit those association questions even though they do not represent actual clinical epidemiology. The principal findings are the lineage pattern, joint-carriage phenotype distribution and conditional gene associations. Performance comparisons are secondary supporting work in the archive.

The analysis is deliberately limited to one fixed population. Lineage counts are imposed, phenotype-generating genes are known, and there is no clinical metadata or susceptibility assay. The reconstructed sampling blocks were originally defined for prediction experiments and do not correspond to patient cohorts. Their equal-size structure prevents claims about naturally circulating lineage frequencies. Association magnitude, interaction significance and gene labels cannot be transferred to an actual pathogen or antimicrobial. More complex models or a different seed were not searched to produce stronger results.

## Conclusion

This synthetic isolate study illustrates an applied analysis of resistance distributions and genotype-phenotype associations with population-structure adjustment. It does not establish a clinical marker or a real resistance burden. Its aim, descriptive tables, adjusted results and interpretation are epidemiological, while the original algorithm benchmarks remain supplementary methodological analyses.

## Supplementary diagnostics

The diagnostics table documents the reconstruction and fitted association checks. All records were retained, and the original ridge, Random Forest, gradient-boosting and oracle outputs were left unchanged.

)",T('diagnostics'),r"(

## Reproducibility

Run `Rscript --vanilla epidemiology/analysis.R --report` from the root with the recorded R packages and Quarto. The command evaluates only the existing generator definition, reconstructs seed 40001, checks outcome concordance, fits the association model and renders the manuscript. It does not rerun the repeated machine-learning experiments. `epidemiology/cohort_provenance.json` records the source hash and seed; the analysis cohort and all new tables and figures are retained under `epidemiology`.

The original Nextflow prediction workflow remains available through `main.nf`, with its execution protocol in `RUN_WORKFLOW.txt`. Its original methods, sensitivity scenarios, performance results and citations are preserved under `archive/pre-epidemiology-refocus`. The new association interpretation assumes no NICD affiliation or endorsement.
)")
write_study('Resistance distributions and gene associations across simulated bacterial lineages','Entirely synthetic isolate association study with preserved prediction benchmarks',body,'AMR_Lineage_Report')
