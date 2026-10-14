## 3 class metrics
mean(cosmix$data_train$effect_class == "0")  # Acc3 train
mean(cosmix$data_test$effect_class == "0")  # Acc3 test

## 2 class metrics
df <- cosmix$data_test
y <- df$effect_class
et <- df$effect_type

mean(y == "0")  # Accuracy

mean(y[cosmix$test_seen_idx] == "0")  # Acc seen
length(cosmix$test_seen_idx)

mean(y[cosmix$test_unseen_idx] == "0")  # Acc unseen
length(cosmix$test_unseen_idx)

mean((y == "0")[(et == "direct")])
sum(et == "direct")

mean((y == "0")[(et == "indirect")])
sum(et == "indirect")

mean((y != "0"))
sum(y != "0")

p0 <- mean(cosmix$data_train$effect_class == "0")
mean(- log(p0) * (y == "0") - log(1-p0) * (y != "0"))

# Do the same as above, but restricted to direct effects and indirect effects separately
# (cross entropy computed only within each subset, not diluted by the other rows)
p0_direct <- mean((cosmix$data_train$effect_class == "0")[cosmix$data_train$effect_type == "direct"])
mean((-log(p0_direct) * (y == "0") - log(1-p0_direct) * (y != "0"))[et == "direct"])

p0_indirect <- mean((cosmix$data_train$effect_class == "0")[cosmix$data_train$effect_type == "indirect"])
mean((-log(p0_indirect) * (y == "0") - log(1-p0_indirect) * (y != "0"))[et == "indirect"])
