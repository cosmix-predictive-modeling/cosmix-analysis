### 2.3.8. Ensemble model averaging

Because the five probabilistic classifiers described above (multinomial
LASSO, Gower-distance kNN, CatBoost, neural network and random forest)
attained comparable cross-validated performance, we combined them into a
single predictive model by averaging their estimated class probabilities
—a weighted *linear opinion pool* (French, 1985). For a new observation,
each base model contributes its class-probability vector $\hat{p}_i \in
[0,1]^3$, and the ensemble prediction is the convex combination
$\hat{p} = \sum_i w_i \hat{p}_i$ with weights $w_i \geq 0$, $\sum_i w_i =
1$. The predicted class is the component with the largest combined
probability, and $P(\text{class } 2)$ of the combined distribution feeds
the binarized metrics in exactly the same way as for the individual
models. The ensemble is thus a self-contained classifier that requires
no additional training data beyond the base models themselves.

The weights were fixed from information available on the training folds
only; the test set played no role in the choice of members, weights or
combination rule. For each base model we computed a cross-validation
accuracy score as the mean validation accuracy of its selected
configuration penalized by its across-fold standard deviation, the same
selection criterion used to tune the base models themselves. Weights
were then obtained by a softmax transformation of these scores,
$w_i \propto \exp(s_i / \tau)$, with the temperature $\tau$ set a priori
to the pooled within-model across-fold standard deviation of validation
accuracy, i.e. the natural noise scale of the score differences; this
yields weights that moderately favour more accurate and more stable
models without collapsing onto a single classifier. For the k-nearest
neighbour model only the fold-averaged validation accuracy had been
retained, so its across-fold standard deviation was approximated by the
pooled standard deviation of the other members. The resulting weights
were: random forest 0.26, neural network 0.22, LASSO 0.20, CatBoost
0.19 and kNN 0.12. A stacked or learned combiner was deliberately
rejected: per-observation out-of-fold predictions had not been retained
for most base models, so fitting the combination rule would have
required refitting the base learners or, worse, tuning on the test set,
both of which we avoided.

This weighting scheme trades off two considerations. A uniform average,
the standard choice when base models perform similarly, is robust but
ignores the observed differences in validation accuracy; pure selection
of the best single model discards the variance reduction that averaging
independently trained, methodologically diverse learners typically
provides. The softmax weighting with a temperature equal to the
cross-validation noise scale interpolates between these extremes and is
fully determined by information already computed during model
selection, introducing no additional tuning beyond the fixed,
a priori temperature rule described above.
