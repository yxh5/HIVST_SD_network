# completed: list of completed dyad datasets; edges: realised links
# index_covariates: one row per cluster_id across all completed datasets

# Logistic GEE with index-clustered standard errors
adjustment <- c("orientation", "marital", "education", "income")
stopifnot(all(c("cluster_id", adjustment) %in% names(index_covariates)),
          !anyDuplicated(index_covariates$cluster_id))
covariates <- index_covariates[adjustment]
covariates[] <- lapply(covariates, factor)
model <- distributed ~ trial + relationship3 + nomination_n_centered +
  age_centered + index_disclosure_f + contact_t12 + sex_frequency_t12 +
  condomless_t12 + orientation + marital + education + income

fit_gee <- function(data) {
  rows <- match(data$cluster_id, index_covariates$cluster_id)
  data[adjustment] <- covariates[rows, ]

  fit <- glm(model, data, family = quasibinomial("logit"), na.action = na.fail)
  design <- model.matrix(fit)
  probability <- fitted(fit)
  residual <- model.response(model.frame(fit)) - probability
  inverse_bread <- solve(crossprod(design, design * probability * (1 - probability)))
  scores <- rowsum(design * residual, data$cluster_num, reorder = FALSE)
  list(beta = coef(fit), variance = inverse_bread %*% crossprod(scores) %*% inverse_bread)
}

fits <- lapply(completed, fit_gee)
coefficients <- do.call(rbind, lapply(fits, `[[`, "beta"))
m <- length(fits)
beta <- colMeans(coefficients)
variance <- Reduce(`+`, lapply(fits, `[[`, "variance")) / m +
  (1 + 1 / m) * cov(coefficients)

# Permute alter labels within trial
attributes <- c("province", "orientation", "condom", "role", "hiv", "age")
trial_order <- c("trial_1_rct", "trial_2_shi", "trial_3_phase1")
n_permutations <- 10000L

test_concordance <- function(attribute, seed) {
  is_age <- attribute == "age"
  index <- edges[[paste0("index_", attribute)]]
  alter <- edges[[paste0("alter_", attribute)]]
  if (is_age) {
    valid <- is.finite(index) & is.finite(alter) &
      index >= 15 & index <= 80 & alter >= 15 & alter <= 80
    statistic <- function(x, y) sum(abs(x - y))
  } else {
    missing_codes <- c("", "Missing", "missing", "NA", "N/A")
    index <- trimws(index)
    alter <- trimws(alter)
    valid <- !is.na(index) & !is.na(alter) &
      !index %in% missing_codes & !alter %in% missing_codes
    statistic <- function(x, y) sum(x == y)
  }
  blocks <- split(which(valid), factor(edges$trial[valid], levels = trial_order))
  n <- sum(valid)
  observed <- sum(vapply(blocks, function(rows) {
    statistic(index[rows], alter[rows])
  }, numeric(1))) / n

  set.seed(seed)
  permute_block <- function(rows) {
    statistic(index[rows], alter[rows][sample.int(length(rows))])
  }
  if (is_age) {
    null <- replicate(n_permutations, sum(vapply(blocks, permute_block, numeric(1)))) / n
  } else {
    draws <- vapply(blocks, function(rows) {
      replicate(n_permutations, permute_block(rows))
    }, numeric(n_permutations))
    null <- rowSums(draws) / n
  }

  expected <- mean(null)
  p <- (1 + sum(abs(null - expected) >= abs(observed - expected))) /
    (n_permutations + 1)
  data.frame(
    attribute, n, observed, null_mean = expected,
    null_low = unname(quantile(null, 0.025)),
    null_high = unname(quantile(null, 0.975)),
    effect_ratio = if (is_age) expected / observed else observed / expected,
    p
  )
}

layer2_concordance <- do.call(rbind, Map(test_concordance, attributes, 7700L + seq_along(attributes)))
layer2_concordance$fdr_p <- p.adjust(layer2_concordance$p, "BH")
