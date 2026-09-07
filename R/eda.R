cosmix$data_train |>
  summary()


train_pesticides <- cosmix$data_train$pesticide |> unique()
test_pesticides <- cosmix$data_test$pesticide |> unique()


train_pesticide_tmoas <- cosmix$data_train$pesticide_tmoa |> unique()
test_pesticide_tmoas <- cosmix$data_test$pesticide_tmoa |> unique()


train_endpoints <- cosmix$data_train$endpoint |> unique()
test_endpoints <- cosmix$data_test$endpoint |> unique()



mean(test_pesticides %in% train_pesticides)
mean(test_pesticide_tmoas %in% train_pesticide_tmoas)
mean(test_endpoints %in% train_endpoints)
