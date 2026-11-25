# COSMIX

This repository contains the scripts used for the analyses of the paper *"Predicting pesticide effects on freshwater ecosystems using machine learning and micro- and mesocosm data"* (Gherardi et al.).

This project uses [renv](https://rstudio.github.io/renv/) to manage R dependencies and make the analyses fully reproducible: all models presented in the paper can be re-run in a consistent environment.

Once the environment is synced with the lockfile, `renv::status()` should report **No issues found**.

## Project structure

- **`R/cosmix`** — the COSMIX module, built on the [box](https://klmr.me/box/) framework. It defines the models, the evaluation metrics, and the data preparation and transformation procedures. The module is loaded automatically when an R session starts in this project (see `.Rprofile`), so it is immediately available.
- **`R/analyses/`** — scripts to fit and evaluate all models presented in the paper, including the baselines, and to reproduce the exploratory data analysis (EDA) reported in the Supporting Material.
- **`R/setup.R`** — script to install additional dependencies that renv does not install directly.
- **`exports/`** — serialized versions of the fitted models. For the neural network, a short refit with the final hyperparameters saved in the corresponding `.rds` file is required (there is no need to repeat the hyperparameter selection).
