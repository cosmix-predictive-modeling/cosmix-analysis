# COSMIX

This repository contains the scripts used for the analyses of the paper *"Predicting pesticide effects on freshwater ecosystems using machine learning and micro- and mesocosm data"* (Gherardi et al.).

This project uses [renv](https://rstudio.github.io/renv/) to manage R dependencies and make the analyses fully reproducible: all models presented in the paper can be re-run in a consistent environment.

Once the environment is synced with the lockfile, `renv::status()` should report **No issues found**.

## Project structure

- **`R/cosmix`** — the COSMIX module, built on the [box](https://klmr.me/box/) framework. It defines the models, the evaluation metrics, and the data preparation and transformation procedures. The module is loaded automatically when an R session starts in this project (see `.Rprofile`), so it is immediately available.
- **`R/analyses/`** — scripts to fit and evaluate all models presented in the paper, including the baselines, and to reproduce the exploratory data analysis (EDA) reported in the Supporting Material. Each script loads its model from `exports/` if available, and only trains from scratch otherwise.
- **`R/setup.R`** — script to install additional dependencies that renv does not install directly.
- **`exports/`** — serialized versions of the fitted models (see *Serialized models* below).
- **`manuscript/`** — paper materials: figures in `manuscript/figures/`, case-study predictions and tables in `manuscript/exports/`.

## Serialized models

The repository ships with serialized versions of all fitted models, stored in `exports/`:

| File | Model |
|------|-------|
| `catboost.rds` | CatBoost |
| `rf.rds` | Random forest |
| `knn.rds` | k-nearest neighbours (Gower distance) |
| `nnet.pt` | Neural network (torch) |
| `lasso.rds` | LASSO (multinomial glmnet) |
| `ensemble.rds` | Stacked ensemble of the five models above |

The analysis scripts in `R/analyses/` check for these files and skip retraining when they exist: if the export is present, the model is simply loaded with `readRDS()` (or torch's loader, for `nnet.pt`); otherwise the full training pipeline is run and the result is saved to the export file. This means you do not need to retrain the models to reproduce the paper's results — retraining is skipped automatically, which is convenient because some of the fits (in particular CatBoost, the random forest and the neural network) are computationally expensive. To force a fresh fit of a model, delete the corresponding file in `exports/` and re-run its script.
