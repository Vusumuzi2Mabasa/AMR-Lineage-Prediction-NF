from pathlib import Path
import csv, json, shutil
root=Path(__file__).resolve().parents[1]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def table(headers,rows):return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows])
s=read(root/'results/analysis/summary.csv')
get=lambda scenario,domain,model:next(r for r in s if r['scenario']==scenario and r['domain']==domain and r['model']==model)
rows=[]
for scenario in ['stable_mechanisms','lineage_confounding','mechanism_shift','null']:
 for model in ['ridge','random_forest','gradient_boosting','generating_oracle']:
  a=get(scenario,'within',model);b=get(scenario,'novel',model)
  rows.append([scenario,model,f"{float(a['auroc']):.3f}",f"{float(b['auroc']):.3f}",f"{float(b['brier']):.3f}"])
tab=table(['Scenario','Model','Represented-lineage AUROC','Novel-lineage AUROC','Novel-lineage Brier'],rows)
text=r'''# Genomic resistance prediction under lineage and mechanism shift

**Vusumuzi Mabasa**

**Entirely simulated research. No patient records, measured susceptibility phenotypes or institutional data are used.**

## Abstract

We evaluated resistance prediction when test isolates belong to represented or previously unseen bacterial lineages. Thirty independently seeded populations per scenario generated correlated neutral variants, clonal gene carriage with gain/loss and probabilistic resistance phenotypes. Ridge logistic regression, Random Forest and gradient boosting were fitted on identical training features; frozen models were evaluated on two independent test cohorts. A generating-model oracle supplied an upper information benchmark. Stable mechanisms, lineage confounding, mechanism shift and a phenotype-null control were evaluated. Results describe the specified generator, not clinical prediction accuracy.

## Introduction

Genomic prediction can learn resistance mechanisms or correlations between resistance and ancestry. These sources of information need not transport equally to newly encountered lineages. This study separates represented-lineage generalisation from unseen-lineage transport and changes in the phenotype-generating mechanism. It complements sequence-processing projects; it does not convert resistance-gene presence directly into clinical susceptibility.

## Methods

Each replicate defines 16 lineage founders, 60 binary neutral loci and six stylised gene-carriage indicators. Neutral and gene states descend from lineage founders with independent flip probabilities 0.025 and 0.12 respectively. These are approximate clonal inheritance and gene gain/loss mechanisms, not assembled genomes or inferred evolutionary rates. The first 12 lineages supply 360 training isolates and an independent test set of 180 isolates. Four disjoint lineages supply a second test set of 180 isolates. No isolate or unseen-lineage label enters training.

For isolate i in lineage l and founder state F, the neutral feature is

$$X_{ij}=F_{lj}\oplus E_{ij},\qquad E_{ij}\sim\operatorname{Bernoulli}(0.025).$$

Gene carriage follows the same rule with probability 0.12. Baseline phenotype generation is

$$Y_i\sim\operatorname{Bernoulli}(p_i),\qquad\operatorname{logit}(p_i)=-2+2G_{i1}+1.6G_{i2}+0.8G_{i1}G_{i2}+u_l.$$

Lineage effects have standard deviation 0.2, increasing to 1.5 in the confounding scenario. Under mechanism shift, the unseen-lineage phenotype depends on genes 3 and 4 instead of genes 1 and 2, without their interaction. Under the null, every isolate has probability expit(-1.4), independent of genomic features. Gene indices denote simulated mechanisms, not named clinical determinants. Scenarios share a replicate seed; populations are independent across replicate numbers.

Ridge fits a logistic model with alpha 0 and lambda 0.1 using glmnet's loss scaling. Random Forest uses 200 trees, mtry 8 and terminal-node minimum 10. Gradient boosting uses 250 trees, depth 2, shrinkage 0.03, minimum node size 10 and bag fraction 0.8. All settings were fixed before test evaluation; no test-driven feature selection, calibration, threshold optimisation or hyperparameter tuning occurs. This is a comparison of prespecified configurations, not optimally tuned algorithm families. The oracle uses the true conditional probability, including latent lineage effects, and is not a deployable comparator.

AUROC uses the rank-sum statistic with half credit for tied predictions. Average precision integrates precision over recall increments at distinct probability thresholds, treating tied scores as a group. Brier score and log loss assess probability error:

$$B=\frac1n\sum_i(p_i-Y_i)^2,\qquad L=-\frac1n\sum_i\{Y_i\log p_i+(1-Y_i)\log(1-p_i)\}.$$

Calibration intercept and slope are descriptive logistic regressions of test outcomes on the prediction logit; they do not alter predictions. Constant oracle predictions in the null do not identify a calibration slope. The paired domain contrast is AUROC_novel minus AUROC_represented from the same fitted model. Mean AUROC uncertainty is a t Monte Carlo interval across 30 independent replicates:

$$\bar A\ \pm\ t_{0.975,R-1}s_A/\sqrt R.$$

These intervals measure simulation precision, not clinical transport uncertainty or isolate-level independence. Random holdout from represented lineages is not automatically data leakage; the comparison tests a different target population. Raw results retain average precision, prevalence, calibration, Brier score and log loss. AUC perfect-ranking and tie tests, no-overlap checks and metric-range checks are executable safeguards.

## Results

TABLE

The table separates discrimination within represented lineages from transport to new lineages. The mechanism-shift scenario deliberately removes the training relationship from the principal test mechanisms; deterioration therefore reflects a stated distribution shift, not a universal failure of machine learning. The null control assesses whether the pipeline invents predictable signal when phenotypes are independent of features. The oracle quantifies available information under the generator rather than a target every trained model must reach.

![Mean discrimination and Monte Carlo uncertainty](results/analysis/discrimination.png)

Probability accuracy can change even when discrimination appears similar. Brier scores should be interpreted alongside phenotype prevalence; they are not directly comparable across populations without accounting for baseline risk.

![Probability error across simulated populations](results/analysis/brier.png)

Calibration curves below describe the first replicate only, using fixed-width probability bins. Sparse bins are noisy and the curves do not represent repeated-simulation confidence bands. Full replicate-level calibration coefficients are in the results table.

![Descriptive probability calibration](results/analysis/calibration.png)

## Discussion

The design makes an important distinction between recognising mechanisms and exploiting ancestry-associated proxies. Lineage confounding and changes in mechanism prevalence or effect can challenge transport even with disjoint records and a clean computational split. Neither a high within-lineage AUROC nor resistance-gene carriage alone establishes usefulness for a new clinical population. The oracle, null and independent test cohorts make the benchmark interpretable.

Important limitations are generic gene indicators, a short binary genome approximation, fixed sample sizes, four novel lineages per population, no mixed infection or assay-error model and prespecified model settings. Independent test cohorts are synthetic; no measured antimicrobial susceptibility data have been analysed. Calibration regressions can be unstable for nearly constant or highly separated predictions. This project does not assess specific drug breakpoints, diagnostic utility or clinical implementation.

## Conclusion

The workflow provides a reproducible benchmark for ancestry-aware resistance prediction and distribution shift. Clinical use requires named species-drug pairs, measured phenotypes, appropriate breakpoint interpretation, sufficiently diverse lineages and independently collected validation data.

## Reproducibility

R performs all scientific analysis. Nextflow coordinates execution. Run `nextflow run main.nf --reps 30`; use `-profile smoke --outdir results-smoke` for two replicates per scenario. Dependencies are specified in `environment.yml`; delivered package versions are recorded in `results/analysis/sessionInfo.txt`. `scripts/build_documentation.py` builds this README and the matching Quarto manuscript from recorded results. `quarto render report/AMR_Lineage_Report.qmd --to docx` generates the Word report. The full Toshiba commands are in `RUN_WORKFLOW.txt`.

## References

- Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes. Briefings in Bioinformatics 25, bbae206 (2024). https://doi.org/10.1093/bib/bbae206
- glmnet documentation: https://glmnet.stanford.edu/
- ranger documentation: https://imbs-hl.github.io/ranger/
- gbm documentation: https://cran.r-project.org/package=gbm
'''.replace('TABLE',tab)
(root/'README.md').write_text(text,encoding='utf-8')
report=root/'report';report.mkdir(exist_ok=True)
qmd=text.replace('# Genomic resistance prediction under lineage and mechanism shift\n\n**Vusumuzi Mabasa**\n','').replace('](results/','](../results/')
(report/'AMR_Lineage_Report.qmd').write_text('---\ntitle: "Genomic resistance prediction under lineage and mechanism shift"\nauthor: "Vusumuzi Mabasa"\nformat:\n  docx:\n    toc: false\n---\n\n'+qmd,encoding='utf-8')
print('Built README and Quarto manuscript from recorded results')
