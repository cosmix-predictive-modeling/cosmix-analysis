fml <- effect_class ~ 
  endpoint + 
  pesticide_type + 
  hu_log + 
  pesticide_tmoa + 
  pesticide_molecule_group +
  pesticide + 
  dt50 + 
  henry +
  koc +
  log_kow +
  applications + 
  duration_perpest +
  sediment_type +
  exposure_type

# NB: Approx 1hr 30m! 
# (1 | reference_id) is added automatically by train()

# mod <- readRDS("exports/bglmm_basic.rds")
mod <- cosmix $ models $ bglmm $ train(
  formula = fml,
  data    = cosmix $ data_train,
  chains  = 4,
  iter    = 1000,
  warmup = 500,
  seed    = 7341
)

cosmix $ models $ bglmm $ accuracy(model = mod, newdata = cosmix $ data_train, newy = cosmix $ data_train $ effect_class)

data_test <- cosmix $ data_test
data_train <- cosmix $ data_train
data_test $ pesticide <- 
  ifelse( data_test $ pesticide %in% data_train $ pesticide,
          data_test $ pesticide,
         NA)

data_test $ pesticide_molecule_group <- 
  ifelse( data_test $ pesticide_molecule_group %in% data_train $ pesticide_molecule_group,
          data_test $ pesticide_molecule_group,
         NA)

cosmix $ models $ bglmm $ accuracy(model = mod, newdata = data_test,  newy = data_test  $ effect_class)
cosmix $ models $ bglmm $ confusion_matrix(model = mod, newdata = data_test, newy = data_test $ effect_class)
cosmix $ models $ bglmm $ confusion_matrix(model = mod, newdata = data_test, newy = data_test $ effect_class, binarize = TRUE)

saveRDS(mod, file = "exports/bglmm_extended.rds")
