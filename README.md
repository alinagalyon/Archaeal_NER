Overview:
This repository contains analysis pipelines supporting the study of nucleotide excision repair (NER) in Thermococcus kodakarensis.

We quantify DNA damage, repair dynamics, and mutagenesis across wild-type and deletion strains using:

UV survival assays (LD₅₀)
CPD repair kinetics (x₅₀)
Excision assays
Mutagenesis assays (FOA and lovastatin selection)
Growth curves


R version: R ≥ 4.2 (tested with R 4.5.1)

Required Packages
tidyverse
ggplot2
minpack.lm
broom
MASS
ggtext
gt
patchwork
corrplot
pheatmap
RColorBrewer

Key analysis workflows:
1. UV Sensitivity Assays
Fits survival curves using single- and bi-exponential decay models
Model selection based on AIC (ΔAIC > 2 threshold)
Computes LD₅₀ per biological replicate
Summarizes mean ± SEM and performs statistical comparisons vs WT (TS559)

Outputs:

Faceted survival plots (WT vs mutants)
LD₅₀ summary tables

2. CPD Repair Kinetics
Quantifies CPD signal over time following UV exposure
Fits exponential decay models to repair curves
Computes x₅₀ (time to 50% CPD removal) per replicate
Statistical comparison vs WT using one-sided tests based on a priori hypothesis of delayed repair in mutants

Outputs:

Repair kinetics plots
x₅₀ bar plots with SEM and significance annotations
Supplemental tables with model selection and fit parameters

3. Excision Assays
Quantifies excised DNA fragments (~22–26 nt)
Normalizes signal to loading controls (recovery marker)
Compares excision efficiency across strains

Outputs:

Relative excision signal plots
Replicate-level summaries

4. Mutagenesis assays:
5. FOA Resistance (Loss-of-function; pyrF)
Measures mutation frequency via FOA selection
Lovastatin Resistance (Gain-of-function; TK0914)
Detects promoter mutations increasing gene expression

Outputs:

Boxplots with biological replicates
Statistical comparisons vs WT

5. Growth Curves
Tracks growth dynamics across strains under experimental conditions
Used to assess baseline fitness and contextualize repair phenotypes

Outputs:

Growth curves (mean ± variability)
Comparative strain behavior

6. Summary Table (Table 2)
Integrates key quantitative metrics across assays:
UV sensitivity (LD₅₀)
CPD repair kinetics (x₅₀)
Mutation frequencies
Formatted for publication using gt

Statistical Approach
Model fitting: Nonlinear least squares (nlsLM)
Model selection: Akaike Information Criterion (AIC)
Replication strategy: All key parameters computed per biological replicate
Statistical tests:
Two-sided Welch t-tests (primary)
One-sided Welch t-tests (mutagenesis assays)
Multiple testing correction: Benjamini–Hochberg (when applicable)

Significance thresholds:

*   p < 0.05  
**  p < 0.01  
*** p < 0.001



Author

Alina Galyon
PhD Candidate, Biochemistry & Molecular Biology
Colorado State University
