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

# (1 | reference_id) is added automatically by train()
mod <- cosmix $ models $ bglmm $ train(
  formula = fml,
  data    = cosmix $ data_train,
  chains  = 4,
  iter    = 200,
  warmup = 100,
  seed    = 7341
)

cosmix $ models $ bglmm $ accuracy(model = mod, newdata = cosmix $ data_train, newy = cosmix $ data_train $ effect_class)

cosmix $ data_test $ pesticide <- 
  ifelse(cosmix $ data_test $ pesticide %in% cosmix $ data_train $ pesticide,
         cosmix $ data_test $ pesticide,
         NA)
cosmix $ models $ bglmm $ accuracy(model = mod, newdata = cosmix $ data_test,  newy = cosmix $ data_test  $ effect_class)
cosmix $ models $ bglmm $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class)
