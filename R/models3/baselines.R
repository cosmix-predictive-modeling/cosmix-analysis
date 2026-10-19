## 3 class metrics
mean(cosmix$data_train$effect_class == "0")  # Acc3 train
mean(cosmix$data_test$effect_class == "0")  # Acc3 test

## 2 class metrics
# Binary problem: class "2" (effect) vs. classes "0"/"1" (merged).
# The majority baseline predicts "not 2" (train P(class 2) < 0.5).
df <- cosmix$data_test
y <- df$effect_class
et <- df$effect_type

mean(y != "2")  # Accuracy

mean(y[cosmix$test_seen_idx] != "2")  # Acc seen
length(cosmix$test_seen_idx)

mean(y[cosmix$test_unseen_idx] != "2")  # Acc unseen
length(cosmix$test_unseen_idx)

mean((y != "2")[(et == "direct")])
sum(et == "direct")

mean((y != "2")[(et == "indirect")])
sum(et == "indirect")

mean((y == "2"))
sum(y == "2")

p2 <- mean(cosmix$data_train$effect_class == "2")
mean(- log(p2) * (y == "2") - log(1-p2) * (y != "2")) / log(2)

# Do the same as above, but restricted to direct effects and indirect effects separately
# (cross entropy computed only within each subset, not diluted by the other rows)
p2_direct <- mean((cosmix$data_train$effect_class == "2")[cosmix$data_train$effect_type == "direct"])
mean((-log(p2_direct) * (y == "2") - log(1-p2_direct) * (y != "2"))[et == "direct"])

p2_indirect <- mean((cosmix$data_train$effect_class == "2")[cosmix$data_train$effect_type == "indirect"])
mean((-log(p2_indirect) * (y == "2") - log(1-p2_indirect) * (y != "2"))[et == "indirect"])
