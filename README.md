Overview:
This repository contains analysis pipelines supporting the study of nucleotide excision repair (NER) in Thermococcus kodakarensis.

We quantify DNA damage, repair dynamics, and mutagenesis across wild-type and deletion strains using:

UV survival assays (LD₅₀)
CPD repair kinetics (x₅₀)
Excision assays
Mutagenesis assays (FOA and lovastatin selection)
Growth curves

| Manuscript Figure | Description                                                    | Script                            | Output                                |
| ----------------- | -------------------------------------------------------------- | --------------------------------- | ------------------------------------- |
| **Figure 2a**      | UV sensitivity across strains (survival curves; LD₅₀ analysis) | `scripts/01_uv_sensitivity.R`     | `figures/Figure1_uv_survival.png`     |
| **Figure 2**      | CPD repair kinetics and x₅₀ quantification                     | `scripts/02_cpd_repair.R`         | `figures/Figure2_repair_kinetics.png` |
| **Figure 3**      | Excision assay (21–26 nt products)                             | `scripts/03_excision_assay.R`     | `figures/Figure3_excision.png`        |
| **Figure 4**      | Mutagenesis assays (FOA and lovastatin resistance)             | `scripts/04_mutagenesis_assays.R` | `figures/Figure4_mutagenesis.png`     |
| **Figure 5**      | Growth curves across strains                                   | `scripts/05_growth_curves.R`      | `figures/Figure5_growth.png`          |
| **Table 2**       | Summary of LD₅₀, x₅₀, and mutation frequency metrics           | `scripts/06_summary_table.R`      | `tables/Table2_summary.png`           |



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

Repository structure:
.
├── data/        # Processed experimental datasets
├── scripts/     # Analysis scripts (figure-specific)
├── figures/     # Output figures
├── tables/      # Summary tables
└── utils/       # Helper functions

Reproducibility
All analyses are performed at the biological replicate level
Model selection is automated and reproducible (AIC-based)
Scripts are modular and correspond to individual figures

To run:
git clone <https://github.com/alinagalyon/Archaeal_NER_manuscript>

Open in RStudio and run scripts in /02_scripts

Notes
This repository accompanies a manuscript describing archaeal NER as a simplified, evolutionarily conserved DNA repair system, integrating genetic, biochemical, and quantitative analyses.


Author

Alina Galyon
PhD Candidate, Biochemistry & Molecular Biology
Colorado State University
