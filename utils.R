##==============================================================================
## Small helper functions shared by the example scripts
##==============================================================================

## Turn an n x p matrix into a long-format data.frame with site, year and
## covariate columns, ready to be used in glmmTMB formulas.
## Vectorisation follows R's column-major order: site varies fastest, so the
## site/year indices match as.vector(Y) and the order of E.
long_format <- function(Y, E = NULL) {
  n <- nrow(Y); p <- ncol(Y)
  df <- data.frame(
    y    = as.vector(Y),
    site = factor(rep(seq_len(n), times = p)),
    year = factor(rep(seq_len(p), each = n))
  )
  if (!is.null(E)) df$E <- as.vector(E)
  df
}

## Reshape a vector of length n * p (column-major) back into an n x p matrix.
mat_from_vec <- function(v, n, p) matrix(v, nrow = n, ncol = p)

## Replace the missing entries of Y_na by the predictions (observed entries
## left untouched).
impute <- function(Y_na, pred) ifelse(is.na(Y_na), pred, Y_na)

##==============================================================================
## Evaluation criteria (computed on the removed counts)
##==============================================================================

## Probability of a zero count for the glmmTMB models (plug-in):
## P(Y = 0) = pi0 + (1 - pi0) * f(0 | mu), pi0 = probability of a structural zero
prob0_glmmTMB <- function(fit, newdata, n, p) {
  mu  <- predict(fit, newdata = newdata, type = "conditional")
  pi0 <- predict(fit, newdata = newdata, type = "zprob")
  f0  <- if (family(fit)$family == "poisson") exp(-mu) else {
    theta <- sigma(fit)                        # nbinom2: Var = mu + mu^2 / theta
    (theta / (theta + mu))^theta
  }
  mat_from_vec(pi0 + (1 - pi0) * f0, n, p)
}

## Criteria of one method:
##   RMSE on the log and square-root scales, RRMSE;
##   prediction of zeros: a zero is predicted when P(Y = 0) > 0.5 for the
##   methods providing this probability, and when the rounded imputation is
##   zero otherwise (sensitivity, balanced accuracy, AUC);
##   annual sums: median over years of the relative error of the sum over
##   sites of the completed data.
criteria <- function(Y, mask, imp, prob0 = NULL) {
  y <- Y[mask]; yhat <- imp[mask]
  zero_hat <- if (!is.null(prob0)) prob0[mask] > 0.5 else round(yhat) == 0
  sens <- sum(y == 0 & zero_hat) / sum(y == 0)
  spec <- sum(y != 0 & !zero_hat) / sum(y != 0)
  auc  <- if (!is.null(prob0) && requireNamespace("pROC", quietly = TRUE))
    as.numeric(pROC::auc(pROC::roc(as.integer(y == 0), prob0[mask], quiet = TRUE))) else NA
  annual <- (colSums(imp) - colSums(Y)) / colSums(Y)
  c(RMSE_log          = sqrt(mean((log1p(yhat) - log1p(y))^2)),
    RMSE_sqrt         = sqrt(mean((sqrt(pmax(yhat, 0)) - sqrt(y))^2)),
    RRMSE             = sqrt(sum((y - yhat)^2) / sum(y^2)),
    sensitivity       = sens,
    balanced_accuracy = (sens + spec) / 2,
    AUC               = auc,
    annual_sum_rel_error = median(annual))
}

## Table of the criteria for a list of imputations (methods that failed are
## reported with missing criteria)
evaluate <- function(Y, mask, imputations, times, prob0 = list(), success = NULL) {
  if (is.null(success)) success <- sapply(imputations, function(m) !is.null(m) && all(is.finite(m)))
  tab <- t(sapply(names(imputations), function(m) {
    if (!success[[m]]) return(rep(NA_real_, 7))
    criteria(Y, mask, imputations[[m]], prob0[[m]])
  }))
  colnames(tab) <- c("RMSE_log", "RMSE_sqrt", "RRMSE", "sensitivity",
                     "balanced_accuracy", "AUC", "annual_sum_rel_error")
  data.frame(method = names(imputations), success = unname(success),
             time_s = round(unname(unlist(times[names(imputations)])), 1),
             round(tab, 3), row.names = NULL)
}