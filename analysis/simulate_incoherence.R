# Simulation used for Figure 2 of the PsyR tutorial paper.
# This R implementation mirrors analysis/run_simulation.py, which generated
# the archived CSV and figure files in this project.

set.seed(20261014)

alpha <- .05
n_replications <- 10000L
n_group <- 30L
groups <- 3L
sessions <- 3L
scales <- seq(0, 1.5, by = .25)

between <- list(
  "Specific - Similar" = c(1, -1, 0),
  "Practice - Control" = c(.5, .5, -1)
)
within <- list(
  "Pre - Post" = c(1, -1, 0),
  "Post - Follow-up" = c(0, 1, -1)
)

common <- c(225, 215, 210)
target <- rbind(
  c(225, 150, 160),
  c(225, 185, 190),
  c(225, 215, 210)
)
sigma <- matrix(.55 * 100^2, 3, 3)
diag(sigma) <- 100^2

rmvnorm_base <- function(n, mean, sigma) {
  z <- matrix(rnorm(n * length(mean)), nrow = n)
  sweep(z %*% chol(sigma), 2, mean, "+")
}

analyse_replication <- function(y) {
  # y is group x participant x session.
  group_means <- apply(y, c(1, 3), mean)
  interaction <- group_means - rowMeans(group_means) -
    matrix(colMeans(group_means), 3, 3, byrow = TRUE) + mean(group_means)
  ss_interaction <- n_group * sum(interaction^2)

  residual <- sweep(y, c(1, 3), group_means, "-")
  subject_means <- apply(residual, c(1, 2), mean)
  residual <- sweep(residual, c(1, 2), subject_means, "-")
  ss_error <- sum(residual^2)
  f_value <- (ss_interaction / 4) / (ss_error / 174)

  t_values <- numeric(4)
  index <- 0L
  for (b in between) {
    for (w in within) {
      index <- index + 1L
      transformed <- apply(y, c(1, 2), function(value) sum(value * w))
      means <- rowMeans(transformed)
      estimate <- sum(b * means)
      mse <- sum((transformed - means)^2) / 87
      se <- sqrt(mse * sum(b^2 / n_group))
      t_values[index] <- estimate / se
    }
  }
  c(F = f_value, t_values)
}

holm_count <- function(p_values, alpha = .05) {
  ordered <- sort(p_values)
  rejected <- logical(length(ordered))
  for (index in seq_along(ordered)) {
    rejected[index] <- ordered[index] <= alpha / (length(ordered) - index + 1)
    if (!rejected[index]) break
  }
  sum(rejected)
}

results <- list()
row_index <- 0L
for (effect_scale in scales) {
  means <- matrix(common, 3, 3, byrow = TRUE) +
    effect_scale * (target - matrix(common, 3, 3, byrow = TRUE))
  statistics <- matrix(NA_real_, n_replications, 5)
  for (replication in seq_len(n_replications)) {
    y <- array(NA_real_, dim = c(groups, n_group, sessions))
    for (group in seq_len(groups)) {
      y[group, , ] <- rmvnorm_base(n_group, means[group, ], sigma)
    }
    statistics[replication, ] <- analyse_replication(y)
  }

  f_reject <- statistics[, 1] > qf(1 - alpha, 4, 174)
  p_values <- 2 * pt(-abs(statistics[, -1, drop = FALSE]), df = 87)
  counts <- list(
    Bonferroni = rowSums(p_values <= alpha / 4),
    Holm = apply(p_values, 1, holm_count),
    Sidak = rowSums(p_values <= 1 - (1 - alpha)^(1 / 4)),
    `Protected unadjusted` = rowSums(p_values <= alpha) * f_reject
  )

  for (method in names(counts)) {
    row_index <- row_index + 1L
    number_rejected <- counts[[method]]
    results[[row_index]] <- data.frame(
      scale = effect_scale,
      method = method,
      omnibus_rejection_probability = mean(f_reject),
      mismatch_probability = mean(f_reject & number_rejected == 0),
      any_followup_probability = mean(number_rejected > 0),
      mean_number_rejected = mean(number_rejected),
      n_replications = n_replications
    )
  }
}

results <- do.call(rbind, results)
write.csv(results, "data/simulation_results_R.csv", row.names = FALSE)
