# Decision curve analysis of treatment-decision algorithms for childhood pulmonary tuberculosis

Code and output tables for: Schumacher SG. *Clinical utility of treatment-decision algorithms for childhood
pulmonary tuberculosis: a decision curve analysis of published accuracy estimates* (preprint, 2026).

The analysis uses only published aggregate data: pooled sensitivity and specificity of ten algorithms and
scores from Gunasekera KS et al., *Lancet Child Adolesc Health* 2023 (doi:10.1016/S2352-4642(23)00004-4).
No individual participant data are used or included.

## Contents

| Path | What it is |
|---|---|
| `DCA_for_TDAs.R` | Original decision curve function (`dca_plot`) and the ten accuracy estimates |
| `analysis/01_dca_paper_analysis.R` | Reproduces every number and figure in the paper; stops with `CHECK FAILED` if a check does not hold |
| `analysis/output/` | Tables (CSV) and figures written by that script; `figure1_…` to `figure3_…` and `figureS1_…` are the paper's figures 1–3 and appendix figure S1 |
| `dca_shiny/app.R` | Interactive app, live at https://schumacher.shinyapps.io/dca_shiny/ |

## Run

```r
# R 4.5; packages ggplot2 and patchwork
setwd("analysis")
source("01_dca_paper_analysis.R")
```

The script checks that the ten accuracy values equal the published ones, that an independent
implementation of net benefit equals the original function, and that each algorithm's useful range
of thresholds equals 1 − NPV to PPV. Two exploratory analyses that are not part of the paper (a simulation from
the published 95% CIs and external estimates for the WHO scores) are not part of the paper; they are kept
in the script and run only if `RUN_POSTHOC <- TRUE`.

## Licence

Code: MIT licence (see `LICENSE`). The views expressed are the author's and do not necessarily represent
those of the World Health Organization.
