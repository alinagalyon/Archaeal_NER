Overview:
This repository contains analysis pipelines supporting the study of nucleotide excision repair (NER) in Thermococcus kodakarensis.

We quantify DNA damage, repair dynamics, and mutagenesis across wild-type and deletion strains using:

UV survival assays (LD₅₀),
CPD repair kinetics (x₅₀),
Excision assays,
Mutagenesis assays (FOA and lovastatin selection),
Growth curves

Repository structure:
```text
.
├── Figure_2_table/          Summary table generation (Table 2)
│   ├── Figure_2_summarytable.R
│   └── Figure2_summary_table.png
│
├── UV_sensitivity/          UV survival analysis (LD50)
│   ├── uv_sens_controls/
│   └── ΔNER/
│
├── excision_assays/         Excision assay analysis
│   ├── 01_input/
│   ├── 02_scripts/
│   ├── 03_output/
│   └── excision_norm_TS559.R
│
├── growth_curves/           Growth curve analysis
│   ├── 01_input/
│   ├── 02_scripts/
│   └── 03_output/
│
├── mutagenesis_assays/      FOA & lovastatin assays
│   ├── 01_input/
│   ├── 02_scripts/
│   └── 03_output/
│
├── slot_blot_repair/        CPD repair kinetics (x50)
│   ├── 01_input/
│   ├── 02_scripts/
│   └── 03_output/
│
├── Archaeal_NER_manuscript.Rproj
└── README.md
```
All analysis directories follow a standardized structure:
01_input/ (processed data), 02_scripts/ (analysis code), and 03_output/ (figures and tables).




R version: R ≥ 4.2 (tested with R 4.5.1)

Required Packages:
tidyverse,
ggplot2,
minpack.lm,
broom,
MASS,
ggtext,
gt,
patchwork,
corrplot,
pheatmap,
RColorBrewer

Key analysis workflows:
1. UV Sensitivity Assays
Fits survival curves using single- and bi-exponential decay models
Model selection based on AIC (ΔAIC > 2 threshold)
Computes LD₅₀ per biological replicate
Summarizes mean ± SEM and performs statistical comparisons vs TS559

Outputs:

Faceted survival plots (TS559 vs mutants)
LD₅₀ summary tables

2. CPD Repair Kinetics
Quantifies CPD signal over time following UV exposure
Fits exponential decay models to repair curves
Computes x₅₀ (time to 50% CPD removal) per replicate
Statistical comparison vs TS559 using two-sided Welch tests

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
Measures spontaneous mutation via FOA selection
Lovastatin Resistance (Gain-of-function; TK0914)
Detects spontaneous promoter mutations increasing gene expression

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



Reproducibility:
All analyses are performed at the biological replicate level
Model selection is automated and reproducible (AIC-based)
Scripts are modular and correspond to individual figures

To run:
git clone <https://github.com/alinagalyon/Archaeal_NER_manuscript>

Open in RStudio and run scripts in /02_scripts

Notes:
This repository accompanies a manuscript describing archaeal NER as a simplified, evolutionarily conserved DNA repair system, integrating genetic, biochemical, and quantitative analyses.


Author

Alina Galyon
PhD Candidate, Biochemistry & Molecular Biology
Colorado State University
