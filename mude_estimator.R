#' MUDE and multivariate effect size estimator via meta-analysis
#'
#' Meta-regression across studies that estimates, per outcome category, the asymptotic (n -> infinity) value of
#' either the mass univariate distribution of effects (type = "mude") or the multivariate effect size (type = "mv").
#'
#' Requires: metafor, bayesmeta.
#'
#' Quick start (two-sample and one-sample studies; var_obs = observed var(d) across tests):
#' \dontrun{
#' fit <- estimate_mude(y = var_obs, ksq = ksq, n = n, category = category, dataset = dataset,
#'                      type = "mude", method = "frequentist")
#' fit$res # est / lwr / upr (+ prob_negligible, p_equiv, phi2_*) per category
#' }

library(metafor)
library(bayesmeta)

# ------------- effect size sampling variances -------------------------

d_se <- function(d, n1, n2 = NULL) {
  if (is.null(n2)) { # one-sample
    se <- sqrt(1 / n1 + (d^2 / (2 * n1)))
  } else { # two-sample
    se <- sqrt((n1 + n2) / (n1 * n2) + (d^2 / (2 * (n1 + n2))))
  }
  return(se)
}

r_sq_se <- function(r_sq, n) {
  r <- sqrt(r_sq)
  se_r <- sqrt((1 - r^2) / (n - 2));
  se <- se_r^2
  return(se)
}

s2_se <- function(s, m, n1, n2 = NULL) { #d_se <- function(d, n1, n2 = NULL) {
  if (is.null(n2)) { # one-sample
    k <- 1
  } else { # two-sample
    k <- 2
    n1 <- n1 + n2
  }
  se <- 2/(m-1) * s^4 + 6 / (m*n1) * (1 + 1/(4*n1)) * (s^2 - k^2/n1)^2
  return(se)
}

# Sampling variance of an observed d-scale quantity; ksq = 1 (one-sample) or 4 (two-sample, equal groups).
d_sampling_var <- function(d, n, ksq) {
  ifelse(ksq == 1, d_se(d, n)^2, d_se(d, n / 2, n / 2)^2)
}

# ------------- near-null summaries -------------------------

# Posterior P(theta < thresh) given a truncated uniform prior and appx normal N(mu, se^2) posterior (albeit truncated)
prob_negligible_fn <- function(mu, se, thresh) {
  (pnorm(thresh, mu, se) - pnorm(0, mu, se))/(1-pnorm(0, mu, se))
}

# Equivalence test p-value for H0: |theta| >= thresh (small = evidence of equivalence). Scalar inputs only.
p_equiv_fn <- function(mu, se, thresh) {
  pnorm(mu, thresh, se)
}

# ------------- main entry point -------------------------

#' @param y observed outcome per study: var(d) across tests (type = "mude") or the multivariate effect (type = "mv")
#' @param v sampling variance of y; if NULL, computed from y, n, ksq with d_sampling_var()
#' @param ksq 1 for one-sample, 4 for two-sample studies
#' @param n sample size per study
#' @param category outcome category per study (fixed intercepts are estimated per category)
#' @param dataset optional dataset per study; frequentist study random intercepts are nested in dataset,
#'   with datasets distinguished within category. If omitted, study random intercepts are used.
#' @param labels optional study names (passed to bmr())
#' @param type "mude": fit y - ksq/n (phi^2 fixed to 1), intercepts only.
#'   "mv": fit y with a shared slope on ksq/n (phi^2 estimated).
#' @param method "frequentist" (rma.mv; fixed category effects and random dataset/study intercepts) or
#'   "bayesian" (bayesmeta::bmr; fixed category effects and a single tau; dataset is ignored)
#' @param x_pred optional n/ksq values at which to return predicted fit lines
#' @param negligible_tau2_thresh threshold for prob_negligible / p_equiv
#' @param n_draws number of posterior draws for bayesian mv prediction bands
#' @return list(res = data frame with one row per category, predicted_y = list of fit/lwr/upr matrices
#'   over x_pred, fit = underlying model object)
estimate_mude <- function(y, v = NULL, ksq, n, category, dataset = NULL, labels = NULL,
                          type = c("mude", "mv"),
                          method = c("frequentist", "bayesian"),
                          x_pred = NULL, negligible_tau2_thresh = 0.0001, n_draws = 500, verbose = TRUE) {
  
  type <- match.arg(type)
  method <- match.arg(method)
  with_slope <- type == "mv"
  if (method == "bayesian" && !is.null(dataset)) {
      warning("method = 'bayesian': dataset/study random effects are ignored. bmr() has no random effects. ",
        "Use method = 'frequentist' for fixed category effects with random intercepts nested by dataset and study.",
            call. = FALSE)
  }
  if (is.null(v)) v <- d_sampling_var(y, n, ksq)
  category <- as.factor(category)
  
  dat <- data.frame(y = y, v = v, ksq = ksq, n = n, category = category, ksqdivn = ksq / n)
  dat$y_fit <- if (with_slope) dat$y else dat$y - dat$ksqdivn
  nested <- !is.null(dataset)
  if (nested) dat$dataset_nested <- interaction(category, dataset, drop = TRUE)
  dat$study <- factor(seq_len(nrow(dat)))
  
  keep <- !is.na(dat$y_fit) & !is.na(dat$v) & !is.na(dat$ksqdivn) & !is.na(dat$n)
  cats <- as.character(unique(category)) # keep order of appearance
  
  if (method == "frequentist") {
    fit <- estimate_params_freq(dat[keep, ], with_slope, nested)
    out <- extract_params_freq(fit, dat[keep, ], cats, with_slope, x_pred, negligible_tau2_thresh)
  } else {
    dat_keep <- droplevels(dat[keep, ])
    X <- model.matrix(~ 0 + category, data = dat_keep)
    colnames(X) <- levels(dat_keep$category)
    if (with_slope) X <- cbind(X, "ksqdivn" = dat_keep$ksqdivn) # slope shared across categories
    if (verbose) print(paste0("  Fitting bmr() [", type, "]..."))
    t0 <- Sys.time()
    fit <- fit_params_bayes(y = dat_keep$y_fit, sigma = sqrt(dat_keep$v), X = X,
                   labels = if (is.null(labels)) NULL else labels[keep])
    if (verbose) print(paste0("    ...done in ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec"))
    if (with_slope && sum(colnames(fit$summary) == "ksqdivn") != 1) {
      warning("method = 'bayesian': expected one slope shared across categories, but the fit does not have exactly one.", call. = FALSE)
    }
    out <- extract_params_bayes(fit, X, cats, with_slope, x_pred, negligible_tau2_thresh, n_draws, verbose)
  }
  
  list(res = do.call(rbind, out$res), predicted_y = out$predicted_y, fit = fit)
}

# ------------- frequentist (rma.mv) -------------------------

estimate_params_freq <- function(dat, with_slope, nested) {
  if (with_slope && nested) {
    rma.mv(yi = y_fit, V = v, mods = ~ 0 + category + ksqdivn, random = ~ 1 | dataset_nested/study, data = dat, method = "REML")
  } else if (with_slope) {
    rma.mv(yi = y_fit, V = v, mods = ~ 0 + category + ksqdivn, random = ~ 1 | study, data = dat, method = "REML")
  } else if (nested) {
    rma.mv(yi = y_fit, V = v, mods = ~ 0 + category, random = ~ 1 | dataset_nested/study, data = dat, method = "REML")
  } else {
    rma.mv(yi = y_fit, V = v, mods = ~ 0 + category, random = ~ 1 | study, data = dat, method = "REML")
  }
}

# Extract fixed category coefficients; the optional slope is shared across categories.
extract_params_freq <- function(fit, dat, cats, with_slope, x_pred, thresh) {
  category_cols <- colnames(model.matrix(~ 0 + category, data = droplevels(dat)))
  fit_cols <- rownames(fit$beta)
  slope_col <- if (with_slope) fit_cols[length(fit_cols)] else NULL
  slope <- if (with_slope) unname(fit$beta[slope_col, 1]) else 1
  slope_se <- if (with_slope) sqrt(fit$vb[slope_col, slope_col]) else 0
  
  res <- setNames(vector("list", length(cats)), cats)
  predicted_y <- setNames(vector("list", length(cats)), cats)
  
  for (cat in cats) {
    cat_level_idx <- match(cat, levels(droplevels(dat$category)))
    cat_col <- if (is.na(cat_level_idx)) NA_character_ else category_cols[cat_level_idx]
    fit_col <- if (is.na(cat_col)) NA_character_ else resolve_col(cat_col, fit_cols)
    if (is.na(fit_col)) {
      est <- NA
      se <- NA
    } else {
      est <- unname(fit$beta[fit_col, 1])
      se <- sqrt(fit$vb[fit_col, fit_col])
    }
    
    res[[cat]] <- data.frame(
      est = est,
      lwr = est - 1.96 * se,
      upr = est + 1.96 * se,
      prob_negligible = prob_negligible_fn(est, se, thresh),
      p_equiv = p_equiv_fn(est, se, thresh),
      phi2_est = slope,
      phi2_lwr = slope - 1.96 * slope_se,
      phi2_upr = slope + 1.96 * slope_se,
      row.names = paste0(cat, "_intercept")
    )
    
    if (!is.null(x_pred) && !is.na(fit_col)) {
      preds <- est + slope / x_pred
      X_pred <- matrix(0, nrow = length(x_pred), ncol = length(fit_cols), dimnames = list(NULL, fit_cols))
      X_pred[, fit_col] <- 1
      if (with_slope) X_pred[, slope_col] <- 1 / x_pred
      preds_se <- sqrt(rowSums((X_pred %*% fit$vb) * X_pred))
      predicted_y[[cat]] <- cbind(fit = preds, lwr = preds - 1.96 * preds_se, upr = preds + 1.96 * preds_se)
    }
  }
  list(res = res, predicted_y = predicted_y)
}

# ------------- bayesian (bayesmeta::bmr) -------------------------

# The uniform tau prior can be improper for some datasets (divergent integral); retry with a shrinkage prior.
fit_params_bayes <- function(y, sigma, X, labels = NULL) {
  run <- function(prior) {
    args <- list(y = y, sigma = sigma, X = X, tau.prior = prior)
    if (!is.null(labels)) args$labels <- labels
    do.call(bmr, args)
  }
  tryCatch(
    run("uniform"),
    error = function(e) {
      msg <- conditionMessage(e)
      if (grepl("divergent", msg, ignore.case = TRUE)) {
        warning(paste0("bmr() with a uniform tau prior failed due to a divergent posterior integral; retrying with a shrinkage tau prior. Original error: ", msg))
        return(run("shrinkage"))
      }
      stop(msg)
    }
  )
}

# bmr() renames names with spaces internally, so match exactly first and then on make.names().
resolve_col <- function(name, choices) {
  if (name %in% choices) return(name)
  hit <- choices[make.names(choices) == make.names(name)]
  if (length(hit) == 1) return(hit)
  return(NA_character_)
}

# Category intercepts are fixed effects (one-hot columns of X), read from the posterior summary.
extract_params_bayes <- function(fit, X, cats, with_slope, x_pred, thresh, n_draws, verbose) {
  post_summary <- fit$summary
  est_row <- "mean"
  lwr_row <- "95% lower"
  upr_row <- "95% upper"
  
  slope_est <- if (with_slope) post_summary[est_row, "ksqdivn"] else 1
  slope_lwr <- if (with_slope) post_summary[lwr_row, "ksqdivn"] else 1
  slope_upr <- if (with_slope) post_summary[upr_row, "ksqdivn"] else 1
  
  # Joint draws are needed with a slope: predictions combine correlated category and slope posteriors.
  # rposterior() is slow (numerical inversion; also draws tau by default).
  draws <- NULL
  if (with_slope && !is.null(x_pred)) {
    if (verbose) print(paste0("  Drawing ", n_draws, " posterior samples via rposterior()..."))
    t0 <- Sys.time()
    draws <- fit$rposterior(n_draws)
    if (verbose) print(paste0("    ...done in ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec"))
  }
  
  res <- setNames(vector("list", length(cats)), cats)
  predicted_y <- setNames(vector("list", length(cats)), cats)
  
  for (cat in cats) {
    # Leave res[[cat]] NULL (dropped by rbind) for categories with no usable data in this fit.
    cat_col <- resolve_col(cat, colnames(post_summary))
    cat_col_x <- if (is.na(cat_col)) NA_character_ else resolve_col(cat_col, colnames(X))
    if (is.na(cat_col_x)) cat_col_x <- resolve_col(cat, colnames(X))
    draws_col <- if (is.null(draws)) NA_character_ else resolve_col(cat, colnames(draws))
    if (is.na(cat_col) || is.na(cat_col_x) || (!is.null(draws) && is.na(draws_col))) {
      warning(paste0("Category '", cat, "' has no usable data for this fit -- excluding from results."))
      next
    }
    cat_idx <- match(cat_col_x, colnames(X))
    
    res[[cat]] <- data.frame(
      est = post_summary[est_row, cat_col],
      lwr = post_summary[lwr_row, cat_col],
      upr = post_summary[upr_row, cat_col],
      prob_negligible = fit$pposterior(beta = thresh, which.beta = cat_idx) -
        fit$pposterior(beta = -thresh, which.beta = cat_idx),
      p_equiv = NA_real_, # frequentist-only quantity
      phi2_est = slope_est,
      phi2_lwr = slope_lwr,
      phi2_upr = slope_upr,
      row.names = paste0(cat, "_intercept")
    )
    
    if (!is.null(x_pred)) {
      if (with_slope) {
        pred_draws <- outer(draws[, draws_col], rep(1, length(x_pred))) + outer(draws[, "ksqdivn"], 1 / x_pred)
        predicted_y[[cat]] <- cbind(
          fit = colMeans(pred_draws),
          lwr = apply(pred_draws, 2, quantile, probs = 0.025),
          upr = apply(pred_draws, 2, quantile, probs = 0.975)
        )
      } else {
        q <- fit$qposterior(beta.p = c(0.025, 0.5, 0.975), which.beta = cat_idx)
        predicted_y[[cat]] <- cbind(fit = q[2] + 1 / x_pred, lwr = q[1] + 1 / x_pred, upr = q[3] + 1 / x_pred)
      }
    }
  }
  list(res = res, predicted_y = predicted_y)
}
