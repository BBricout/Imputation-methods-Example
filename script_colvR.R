##==============================================================================
## Example: Poisson log-normal PCA models (PLN-PCA, ZI-PLN-PCA) via colvR,
## applied to the Mute Swan counts with 50% missing values (MAR site-time
## mechanism).
##
## For each method: selection of the rank q by BIC, one model fit, then one
## imputed matrix (missing entries replaced by the model's prediction,
## observed entries left untouched). The imputations are then evaluated
## against the removed counts, and the prediction intervals of ZI-PLN-PCA
## are computed.
##
## colvR is not on CRAN; install it from https://github.com/[...] before
## running this script.
##==============================================================================

library(colvR)

source("utils.R")
load("data/Y_na.Rdata")  # -> Y_na (counts with missing values), mask
load("data/E.Rdata")     # -> E (precipitation, standardised)
load("data/Y.Rdata")     # -> Y (complete counts, used for the evaluation only)
n <- nrow(Y_na); p <- ncol(Y_na)

## ---- Design matrix (intercept + site effects + year effects + covariate) --
sites <- diag(1, n, n)[, -1, drop = FALSE]
years <- diag(1, p, p)[, -1, drop = FALSE]
X <- cbind(rep(1, n * p), covmat(n, p, sites, years, matrix(E, ncol = 1)))

q_grid <- seq_len(p)   # ranks tested by BIC
times  <- list()

## ---- Poisson log-normal PCA (PLN-PCA) ---------------------------------------
times[["PLN-PCA"]] <- system.time({
  bic_pln     <- select_model_bic(Y = Y_na, X = X, fun = Miss.PLNPCA, latents = q_grid)
  q_pln       <- q_grid[which.max(bic_pln)]
  fit_pln_pca <- Miss.PLNPCA(Y_na, X, q = q_pln)
})[["elapsed"]]
imp_pln_pca   <- impute(Y_na, fit_pln_pca$pred$A)
prob0_pln_pca <- exp(-fit_pln_pca$pred$A)                     # P(Y = 0)

## ---- Zero-Inflated Poisson log-normal PCA (ZI-PLN-PCA) ----------------------
times[["ZI-PLN-PCA"]] <- system.time({
  bic_zip        <- select_model_bic(Y = Y_na, X = X, fun = Miss.ZIPLNPCA, latents = q_grid)
  q_zip          <- q_grid[which.max(bic_zip)]
  fit_zi_pln_pca <- Miss.ZIPLNPCA(Y_na, X, q = q_zip)
})[["elapsed"]]
imp_zi_pln_pca   <- fit_zi_pln_pca$imputed
xi               <- fit_zi_pln_pca$eStep$xi                   # P(presence)
prob0_zi_pln_pca <- (1 - xi) + xi * exp(-fit_zi_pln_pca$pred$A)

## ---- Output -----------------------------------------------------------------
imputations <- list(
  `PLN-PCA`    = imp_pln_pca,
  `ZI-PLN-PCA` = imp_zi_pln_pca
)
prob0 <- list(
  `PLN-PCA`    = prob0_pln_pca,
  `ZI-PLN-PCA` = prob0_zi_pln_pca
)
print(c(q_pln = q_pln, q_zip = q_zip))

## ---- Evaluation ------------------------------------------------------------------------
## Computation time (s, including the selection of q), RMSE on the log and
## square-root scales, RRMSE, prediction of zeros (from P(Y = 0)), relative
## error on the annual sums
print(evaluate(Y, mask, imputations, times, prob0))

## ---- Prediction intervals of ZI-PLN-PCA (conditional, Monte Carlo) --------------
## Algorithm 2 of the article (Appendix A.2). This step is long.
PI_zi_pln_pca <- Predictions(Y = Y_na, X = X, fit = fit_zi_pln_pca, MC = 1000)