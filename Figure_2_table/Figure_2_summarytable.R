# ==============================================================================
# Script Name: Figure 2 Summary table of putative Tko NER deletion strains
# Project: UV Sensitivity Publication
# Date: 2026-02-26
# Description: This script summarizes the LD50 values, the time to repair 50% of 
# CPDs after UV irradiation, the cell count/ survival when plated on 5 mM 5-FOA,
# and the cell count/ survival when plated on 3 mM lovastatin.
# ==============================================================================


library(dplyr)
library(stringr)
library(readr)
library(kableExtra)
library(knitr)

# convert p-value to stars (match your plotting scripts)
p_to_stars <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ ""
  )
}

# make a 2-line LaTeX cell: top = value ± SEM, bottom = tiny stars
fmt_val_sem_stars <- function(val, sem, stars, digits = 1) {
  if (is.na(val)) return("\\makecell{NA}")
  top <- sprintf(paste0("%.", digits, "f $\\pm$ %.", digits, "f"), val, sem)
  if (is.null(stars) || stars == "") {
    paste0("\\makecell{", top, "}")
  } else {
    paste0("\\makecell{", top, " \\\\ \\scriptsize{", stars, "}}")
  }
}