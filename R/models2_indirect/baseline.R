# Baseline accuracy
y_test <- cosmix$data_test_indirect$effect_class != "0"
mean(!y_test)

# Baseline cross-entropy
p0 <- 1 - mean(cosmix$data_train_indirect$effect_class == 0)
mean(-y_test * log(p0) - (1 - y_test) * log(1 - p0))

