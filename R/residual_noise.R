# Functional residual variances are stored as a list of coefficient vectors in
# per_coefficient mode, or the legacy numeric vector of modality scalars.
.mvf_functional_variances <- function(sd_f, n_wac) {
  if (is.null(sd_f) || length(sd_f) != length(n_wac) ||
      !(is.numeric(sd_f) || is.list(sd_f))) {
    stop("sigma2$sd_f must have one positive residual variance entry per functional modality")
  }
  lapply(seq_along(n_wac), function(k) {
    v <- sd_f[[k]]
    if (!is.numeric(v) || !length(v) %in% c(1L, n_wac[[k]]) ||
        any(!is.finite(v)) || any(v <= 0)) {
      stop("Each sigma2$sd_f entry must be positive and finite, with length 1 or the number of wavelet coefficients")
    }
    rep_len(as.numeric(v), n_wac[[k]])
  })
}

.mvf_gaussian_loglik <- function(residual_ss, n, variance) {
  -0.5 * sum(n * log(2 * pi * variance) + residual_ss / variance)
}

# Expected squared residuals include uncertainty in the SNP assignment and in
# the coefficients. A residual evaluated only at the mean underestimates noise.
.mvf_expected_rss <- function(y, x, mean_by_effect, second_by_effect) {
  y <- as.matrix(y)
  if (!length(mean_by_effect)) return(colSums(y^2))
  mean_by_effect <- lapply(mean_by_effect, as.matrix)
  second_by_effect <- lapply(second_by_effect, as.matrix)
  rss <- colSums((y - x %*% Reduce("+", mean_by_effect))^2)
  d <- colSums(x^2)
  for (l in seq_along(mean_by_effect)) {
    rss <- rss + colSums(d * second_by_effect[[l]]) -
      colSums((x %*% mean_by_effect[[l]])^2)
  }
  rss
}

.mvf_noise_convergence <- function(obj, old_alpha, old_sigma2, cal_obj,
                                   Y, X, ind_analysis, nullweight) {
  # KL is cached when each coordinate posterior is computed. Re-evaluating its
  # Bayes-factor identity after changing the noise or other effects is invalid.
  if (cal_obj && all(is.finite(obj$KL))) {
    obj <- update_ELBO(obj, get_objective(obj, Y, X, ind_analysis,
                                         nullweight = nullweight))
  }
  alpha <- unlist(obj$alpha, use.names = FALSE)
  old_alpha <- unlist(old_alpha, use.names = FALSE)
  variance <- unlist(obj$sigma2, use.names = FALSE)
  old_variance <- unlist(old_sigma2, use.names = FALSE)
  check <- Inf
  if (length(alpha) == length(old_alpha) && all(is.finite(old_alpha)) &&
      !isTRUE(obj$greedy_backfit_update)) {
    check <- max(abs(alpha - old_alpha),
                 abs(variance - old_variance) / old_variance)
    if (cal_obj && length(obj$ELBO) > 1L) {
      check <- max(check, abs(diff(tail(obj$ELBO, 2L))))
    }
  }
  obj$check <- check
  obj
}
