# Pollinator Biodiversity and Species Distribution Modeling

This study estimates the probability of recording at least one bumblebee visit during a ten-minute flower count. It compares ecological and spatial models on unseen survey blocks. The Shiny dashboard shows observed detections, held-out predictions and the seasonal response.

![Out-of-fold model errors after geographic buffering](reports/figures/spatial-model-benchmark.png)

## Data and attribution

The study uses the [UK Pollinator Monitoring Scheme Flower-Insect Timed Count dataset, 2017–2022](https://doi.org/10.5285/699f2172-88c1-44b7-a8f5-a22296a9e2cb), published in 2025 by the Environmental Information Data Centre under the Open Government Licence. The [source manifest](data/source-manifest.json) identifies the pinned ZIP. The analysis uses the 1 km survey table and the Great Britain rows reported in the British National Grid. After date and survey-context checks, 2,431 counts remain across 79 survey squares and 23 blocks. Bumblebees were recorded in 705 counts.

The study acknowledges UK PoMS volunteers and the partnership of UKCEH and JNCC, funded with support from Defra, the Scottish and Welsh governments, Northern Ireland DAERA and NERC. NERC support included UK-SCAPE grant NE/R016429/1 and NC-UK grant NE/Y006208/1. See the [data supplier's full acknowledgment](https://catalogue.ceh.ac.uk/documents/699f2172-88c1-44b7-a8f5-a22296a9e2cb).

## Method and result

All counts have the same ten-minute duration. Models use day of year, flower structure, sunshine, wind and the agricultural habitat indicator. The spatial GAM adds a smooth function of projected survey coordinates. Five folds hold out complete 100 km blocks. Training surveys within 20 km of a held-out survey location are excluded for that fold. AUC compares predictions within each fold and averages by test support. Brier and log loss pool prediction errors over the held-out observations.

The spatial GAM reduces Brier score from 0.2072 for fold-specific prevalence to 0.1975. The nonspatial GLM and GAM obtain 0.2005 and 0.2003. This comparison measures prediction of recorded visits under the survey protocol. It offers no correction for imperfect detection or differences in observer skill, flowers visited or site accessibility.

- [Observed survey blocks](reports/figures/observed-detection.png) show aggregated detection and count support.
- [Out-of-fold map](reports/figures/spatial-holdout-detection.png) shows predictions from the nonspatial GAM at survey blocks.
- [Conditional seasonal curve](reports/figures/conditional-season.png) fixes survey context and shows a model-based pointwise interval.
- [Calibration](reports/figures/spatial-calibration.png) compares predicted probabilities and observed frequencies.
- [Residual distributions](reports/figures/residual-season.png) describe remaining seasonal structure.

## Reproduce

~~~powershell
Rscript -e 'install.packages(c("mgcv","sf","ggplot2","shiny","jsonlite","digest"), repos="https://cloud.r-project.org")'
Rscript --vanilla study.R
Rscript --vanilla qa.R
Rscript -e 'shiny::runApp(".")'
~~~

There are no predictions for unsurveyed areas. The results apply to this survey and selected flowering patches. [Metrics](reports/metrics.json) · [Dashboard capture](reports/figures/dashboard.png)

<!-- RELEASE-GALLERY -->

## Architecture and technologies

R verifies UK PoMS survey records, separates spatial blocks, fits the detection model and publishes ggplot2 diagnostics and an R Shiny map.

## Visualizations

![Conditional season](reports/figures/conditional-season.png)

![Observed detection](reports/figures/observed-detection.png)

![Residual season](reports/figures/residual-season.png)

![Spatial calibration](reports/figures/spatial-calibration.png)

![Spatial holdout detection](reports/figures/spatial-holdout-detection.png)

![Spatial model benchmark](reports/figures/spatial-model-benchmark.png)

[Executed notebook](notebooks/analysis.ipynb) · [Evaluation metrics](reports/metrics.json) · [Local QA](reports/QA.md)

## Application demo

```text
Rscript -e "shiny::runApp('.')"
```

![Dashboard in Microsoft Edge](reports/figures/dashboard.png)

## Future improvements

Compare within-season and year-forward calibration under survey-effort variation.
