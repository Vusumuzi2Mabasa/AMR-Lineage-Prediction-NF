# Resistance distributions and gene associations across simulated bacterial lineages

**Vusumuzi Mabasa | 27 November 2026**

**Entirely synthetic isolate association study with preserved prediction benchmarks**

[Word report](report/AMR_Lineage_Report.docx) | [PDF report](report/AMR_Lineage_Report.pdf) | [R analysis](epidemiology/analysis.R) | [Original analyses and manuscript](archive/pre-epidemiology-refocus/README.md)

## Abstract

**Background.** The distribution of resistance across bacterial lineages can reflect both gene carriage and population structure. **Aim.** To describe generated resistance across lineages and estimate gene-phenotype associations conditional on lineage in a fixed synthetic population. **Methods.** We reconstructed the original stable-mechanism first replicate using its unchanged generator and seed. The 720 isolates comprised three sampling blocks and 16 lineages. R provided descriptive proportions, gene-carriage summaries and lineage-adjusted logistic regression with a gene interaction. The earlier machine-learning benchmarks were preserved as supplementary analyses.

**Results.** There were 228 generated resistant phenotypes among 720 isolates. Gene 1 had adjusted OR 6.21 (3.17, 12.15) when gene 2 was absent and 12.47 (5.08, 30.60) when gene 2 was present. The gene interaction likelihood-ratio p value was 0.191. **Conclusion.** Resistance and carriage varied across simulated lineages. Conditional associations describe the specified synthetic mechanism and do not identify clinical biomarkers.

## Introduction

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

**Table 1 Resistance and gene carriage across the 16 sampled synthetic lineages**

| Lineage | N | Resistant | Percent resistant (95% CI) | Gene 1 percent | Gene 2 percent |
| --- | --- | --- | --- | --- | --- |
| L1 | 45 | 9 | 20.0 (10.9, 33.8) | 11.1 | 8.9 |
| L2 | 45 | 9 | 20.0 (10.9, 33.8) | 6.7 | 13.3 |
| L3 | 45 | 18 | 40.0 (27.0, 54.5) | 15.6 | 91.1 |
| L4 | 45 | 14 | 31.1 (19.5, 45.7) | 6.7 | 11.1 |
| L5 | 45 | 6 | 13.3 (6.3, 26.2) | 13.3 | 13.3 |
| L6 | 45 | 30 | 66.7 (52.1, 78.6) | 86.7 | 80 |
| L7 | 45 | 17 | 37.8 (25.1, 52.4) | 80 | 11.1 |
| L8 | 45 | 19 | 42.2 (29.0, 56.7) | 15.6 | 82.2 |
| L9 | 45 | 21 | 46.7 (32.9, 60.9) | 22.2 | 84.4 |
| L10 | 45 | 6 | 13.3 (6.3, 26.2) | 8.9 | 11.1 |
| L11 | 45 | 10 | 22.2 (12.5, 36.3) | 15.6 | 11.1 |
| L12 | 45 | 19 | 42.2 (29.0, 56.7) | 84.4 | 11.1 |
| L13 | 45 | 20 | 44.4 (30.9, 58.8) | 13.3 | 88.9 |
| L14 | 45 | 12 | 26.7 (16.0, 41.0) | 6.7 | 17.8 |
| L15 | 45 | 12 | 26.7 (16.0, 41.0) | 11.1 | 11.1 |
| L16 | 45 | 6 | 13.3 (6.3, 26.2) | 11.1 | 8.9 |

The lineage plot shows the size and uncertainty of differences within the generated sample. Its intervals describe independent synthetic observations under the model, not a complex clinical sampling design.

![Figure 1 Resistance proportions in the 16 synthetic lineage samples](epidemiology/figures/lineage_resistance.png)

The heatmap displays how carriage differs between lineages, supplying population-structure context for the association models. Variation in the other four genes does not by itself establish a resistance mechanism.

![Figure 2 Gene carriage proportions by synthetic lineage](epidemiology/figures/gene_carriage_heatmap.png)

### Joint gene carriage and adjusted associations

Observed joint-carriage groups have different resistance proportions. These are marginal group descriptions, so lineage composition and the other gene must be considered before interpreting an individual gene association.

**Table 2 Observed generated resistance by joint gene carriage pattern**

| Gene 1 | Gene 2 | N | Resistant | Percent resistant (95% CI) |
| --- | --- | --- | --- | --- |
| 0 | 0 | 358 | 45 | 12.6 (9.5, 16.4) |
| 1 | 0 | 112 | 45 | 40.2 (31.6, 49.4) |
| 0 | 1 | 178 | 75 | 42.1 (35.1, 49.5) |
| 1 | 1 | 72 | 63 | 87.5 (77.9, 93.3) |

![Figure 3 Observed resistance by joint gene carriage pattern](epidemiology/figures/gene_profiles.png)

The interaction model supplies conditional associations for each gene. A ratio of conditional odds ratios measures modification on the odds scale. The formal interaction test evaluates whether the data distinguish the fitted interaction from an additive logit relationship; the point estimates alone do not establish a clinical biological interaction.

**Table 3 Conditional gene associations with HC3 intervals**

| Contrast | Lineage adjusted OR (95% CI) | P |
| --- | --- | --- |
| gene1 present vs absent when gene2 = 0 | 6.21 (3.17, 12.15) | <0.001 |
| gene1 present vs absent when gene2 = 1 | 12.47 (5.08, 30.60) | <0.001 |
| gene2 present vs absent when gene1 = 0 | 7.63 (4.18, 13.93) | <0.001 |
| gene2 present vs absent when gene1 = 1 | 15.33 (5.89, 39.92) | <0.001 |

The interaction likelihood-ratio p value was 0.191. This cohort does not provide clear evidence of modification of one gene association by the other on the odds scale. The full gene-term table shows the main effects at absence of the other gene and the multiplicative interaction term. Their interpretation depends on that reference coding.

**Table 4 Model coefficients for the prespecified gene terms adjusted for lineage**

| **Characteristic** | **OR** | **95% CI** | **p-value** |
| --- | --- | --- | --- |
| Gene 1 when gene 2 absent | 6.21 | 3.17, 12.1 | <0.001 |
| Gene 2 when gene 1 absent | 7.63 | 4.18, 13.9 | <0.001 |
| Gene 1 when gene 2 absent * Gene 2 when gene 1 absent | 2.01 | 0.71, 5.71 | 0.2 |

![Figure 4 Conditional gene associations from the lineage adjusted interaction model](epidemiology/figures/conditional_associations.png)

## Discussion

The study asks about the distribution and correlates of resistance, with lineage representing population structure. The generated data permit those association questions even though they do not represent actual clinical epidemiology. The principal findings are the lineage pattern, joint-carriage phenotype distribution and conditional gene associations. Performance comparisons are secondary supporting work in the archive.

The analysis is deliberately limited to one fixed population. Lineage counts are imposed, phenotype-generating genes are known, and there is no clinical metadata or susceptibility assay. The reconstructed sampling blocks were originally defined for prediction experiments and do not correspond to patient cohorts. Their equal-size structure prevents claims about naturally circulating lineage frequencies. Association magnitude, interaction significance and gene labels cannot be transferred to an actual pathogen or antimicrobial. More complex models or a different seed were not searched to produce stronger results.

## Conclusion

This synthetic isolate study illustrates an applied analysis of resistance distributions and genotype-phenotype associations with population-structure adjustment. It does not establish a clinical marker or a real resistance burden. Its aim, descriptive tables, adjusted results and interpretation are epidemiological, while the original algorithm benchmarks remain supplementary methodological analyses.

## Supplementary diagnostics

The diagnostics table documents the reconstruction and fitted association checks. All records were retained, and the original ridge, Random Forest, gradient-boosting and oracle outputs were left unchanged.

**Table S1 Reconstruction and model diagnostic checks**

| Check | Finding |
| --- | --- |
| Cohort reconstruction | Seed 40001; saved first-replicate outcomes and lineages reproduced |
| Outcome and genotype completeness | 720 complete records; no exclusions |
| Model convergence and rank | Converged; rank 19 of 19 |
| Complete or quasi separation | Not detected by linear programming |
| Interaction likelihood ratio test | p 0.191 |
| Influence | 56 records exceed Cook distance 4/N; all retained |

## Reproducibility

Run `Rscript --vanilla epidemiology/analysis.R --report` from the root with the recorded R packages and Quarto. The command evaluates only the existing generator definition, reconstructs seed 40001, checks outcome concordance, fits the association model and renders the manuscript. It does not rerun the repeated machine-learning experiments. `epidemiology/cohort_provenance.json` records the source hash and seed; the analysis cohort and all new tables and figures are retained under `epidemiology`.

The original Nextflow prediction workflow remains available through `main.nf`, with its execution protocol in `RUN_WORKFLOW.txt`. Its original methods, sensitivity scenarios, performance results and citations are preserved under `archive/pre-epidemiology-refocus`. The new association interpretation assumes no NICD affiliation or endorsement.

