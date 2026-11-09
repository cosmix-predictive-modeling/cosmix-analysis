install.packages("remotes")

remotes::install_url('https://github.com/catboost/catboost/releases/download/v1.2.10/catboost-R-windows-x86_64-1.2.10.tgz', INSTALL_opts = c("--no-multiarch", "--no-test-load"))

remotes::install_github("cosmix-predictive-modeling/cosmix-data")


