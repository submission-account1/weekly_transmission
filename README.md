# Thesis submission repository

This repository contains the code and manuscript source for the MSc Modelling for Global Health dissertation:

**Impact of Time-Dependent Contact/Transmission Rates and New Variants on the Spread of COVID-19 and Other Respiratory Pathogens**

## Contents

- `report_code/`: R code, input data, generated results, and generated plots used to reproduce the dissertation analyses.
- `manuscript/latex_report/`: LaTeX manuscript source, figures, supplementary source files, and the compiled PDF (`main.pdf`).
- `session_info.txt`: R version and package versions used for the analysis.

## Reproducing the analyses

From the repository root, run:

```sh
Rscript report_code/run_all.R
```

This refreshes the main analysis results, plots, report figures, and output checks. The report-code workflow is described in more detail in `report_code/README.md`.

## Building the manuscript

From the repository root, run:

```sh
cd manuscript/latex_report
latexmk -pdf main.tex
```

The compiled dissertation PDF is included as `manuscript/latex_report/main.pdf`.

## Data

The analysis uses publicly available NHS COVID-19 app transmission data from Kendall et al. The local analysis input file is included at `report_code/data/science_adm8103_data_s2.csv`.

## Software

The analyses were run in R 4.5.1 using base R, ggplot2 4.0.0, and scales 1.4.0. See `session_info.txt` for details.
