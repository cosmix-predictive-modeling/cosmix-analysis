library(dplyr)

dd <- cosmix$data_train |>
  mutate(foldid = foldid)

lapply(unique(foldid), function(fold) {
  d_fold <- dd |> filter(foldid == fold)
  d_comp <- dd |> filter(foldid != fold)
  
  comp_pests <- unique(d_comp$pesticide_cas)
  fold_pests <- unique(d_fold$pesticide_cas)

  npests <- length(fold_pests)
  npests_seen <- sum(fold_pests %in% comp_pests)
  npests_unseen <- npests - npests_seen
  
  nrows <- nrow(d_fold)
  nrows_seen <- sum(d_fold$pesticide_cas %in% comp_pests)
  nrows_unseen <- nrows - nrows_seen
  
  data.frame(
    fold = fold,
    nrows = nrows,
    nrows_seen = nrows_seen,
    frac_rows_seen = nrows_seen / nrows,
    npests = npests,
    npests_seen = npests_seen,
    frac_pests_seen = npests_seen / npests 
    )
}) |>
  bind_rows()

dd |>
  group_by(foldid, pesticide) |>
  count(sort = TRUE) |>
  View()
