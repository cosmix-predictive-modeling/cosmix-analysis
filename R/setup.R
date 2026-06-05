install.packages("box")
install.packages("here")
install.packages("dplyr")
install.packages("ggplot2")

remotes::install_url('https://github.com/catboost/catboost/releases/download/v1.2.10/catboost-R-windows-x86_64-1.2.10.tgz', INSTALL_opts = c("--no-multiarch", "--no-test-load"))

install.packages("remotes")
remotes::install_github("cosmix-predictive-modeling/cosmix-data")


