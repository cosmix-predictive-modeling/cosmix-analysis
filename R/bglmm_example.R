box::use(./cosmix)

fml <- effect_class ~
  1 +
  effect_type +
  pesticide +
  pesticide_type +
  molecule_group +
  tmoa +
  concentration_ug_L +
  hu +
  hu_log +
  exposition_type +
  dt50 +
  hc50 +
  henry +
  koc +
  temperature +
  endpoint +
  effect_type +
  endpoint * effect_type * tmoa * hu_log +
  exposition_type * hu_log

# NB: Approx 1hr 30m! 
# (1 | reference_id) is added automatically by train()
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


data_test $ molecule_group <- 
  ifelse( data_test $ molecule_group  %in% data_train $ molecule_group ,
          data_test $ molecule_group ,
          NA)

cosmix $ models $ bglmm $ accuracy(model = mod, newdata = data_test,  newy = data_test  $ effect_class)
cosmix $ models $ bglmm $ confusion_matrix(model = mod, newdata = data_test, newy = data_test $ effect_class)
