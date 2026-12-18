##==============================================================================
## Example: Poisson log-normal PCA models (PLN-PCA, ZI-PLN-PCA) via colvR,
## applied to the Mute Swan counts with 50% missing values (MAR site-time
## mechanism).
##
## For each method: selection of the rank q by BIC, one model fit, then one
## imputed matrix (missing entries replaced by the model's prediction,
## observed entries left untouched).
##
## colvR is not on CRAN; install it from https://github.com/[...] before
## running this script.
##==============================================================================

library(colvR)

source("utils.R")
load("data/Y_na.Rdata")  # -> Y_na (counts with missing values), mask
load("data/E.Rdata")     # -> E (precipitation, standardised)
n <- nrow(Y_na); p <- ncol(Y_na)

## ---- Design matrix (intercept + site effects + year effects + covariate) --
sites <- diag(1, n, n)[, -1, drop = FALSE]
years <- diag(1, p, p)[, -1, drop = FALSE]
X <- cbind(rep(1, n * p), covmat(n, p, sites, years, matrix(E, ncol = 1)))

## ---- Selection of the rank q by BIC, over q = 1, ..., p --------------------
q_grid <- seq_len(p)

bic_pln <- select_model_bic(Y = Y_na, X = X, fun = Miss.PLNPCA,   latents = q_grid)
bic_zip <- select_model_bic(Y = Y_na, X = X, fun = Miss.ZIPLNPCA, latents = q_grid)
q_pln <- q_grid[which.max(bic_pln)]
q_zip <- q_grid[which.max(bic_zip)]

## ---- Poisson log-normal PCA (PLN-PCA) ---------------------------------------
fit_pln_pca <- Miss.PLNPCA(Y_na, X, q = q_pln)
imp_pln_pca <- impute(Y_na, fit_pln_pca$pred$A)

## ---- Zero-Inflated Poisson log-normal PCA (ZI-PLN-PCA) ----------------------
fit_zi_pln_pca <- Miss.ZIPLNPCA(Y_na, X, q = q_zip)
imp_zi_pln_pca <- fit_zi_pln_pca$imputed

## ---- Output -----------------------------------------------------------------
imputations <- list(
  `PLN-PCA`    = imp_pln_pca,
  `ZI-PLN-PCA` = imp_zi_pln_pca
)

print(c(q_pln = q_pln, q_zip = q_zip))
print(lapply(imputations, function(m) round(m[1:5, 1:5], 2)))