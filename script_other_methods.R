##==============================================================================
## Example: TRIM, LORI, Correspondence Analysis, MICE and missForest, applied
## to the Mute Swan counts with 50% missing values (MAR site-time mechanism).
##
## For each method: one fit, then one imputed matrix (missing entries replaced
## by the method's prediction, observed entries left untouched).
##
## Tuning: a tuning parameter is selected only when the package provides a
## selection procedure, i.e. the LORI penalties (cross-validation, cv.lori).
## The other methods are run with the default settings of their packages.
##==============================================================================

library(rtrim)
library(lori)
library(missMDA)
library(mice)
library(missForest)

source("utils.R")
load("data/Y_na.Rdata")  # -> Y_na (counts with missing values), mask
load("data/E.Rdata")     # -> E (precipitation, standardised)
n <- nrow(Y_na); p <- ncol(Y_na)

## ---- TRIM --------------------------------------------------------------------
## Site and year effects, without covariate. TRIM drops the sites whose observed
## counts are all zero; their missing counts are imputed by zero.
df_trim <- data.frame(
  site  = rep(seq_len(n), times = p),
  year  = rep(seq_len(p), each = n),
  count = as.vector(Y_na)
)

fit_trim <- function(model, serialcor, overdisp) {
  fit  <- trim(count ~ site + year, data = df_trim, model = model,
               serialcor = serialcor, overdisp = overdisp)
  kept <- as.integer(rownames(as.matrix(fit$imputed)))
  imp  <- matrix(0, n, p)
  imp[kept, ] <- as.matrix(fit$imputed)
  impute(Y_na, imp)
}

imp_trim       <- fit_trim(model = 2, serialcor = FALSE, overdisp = FALSE)  # linear trend
imp_trim_sc    <- fit_trim(model = 2, serialcor = TRUE,  overdisp = TRUE)
imp_trim_te    <- fit_trim(model = 3, serialcor = FALSE, overdisp = FALSE)  # time effects
imp_trim_te_sc <- fit_trim(model = 3, serialcor = TRUE,  overdisp = TRUE)   # usual setting for waterbird indices

## ---- LORI ----------------------------------------------------------------------
## Covariate: precipitation (no intercept, included in LORI).
## Penalties selected by cross-validation.
X_lori <- matrix(E, ncol = 1)

cv_lori  <- cv.lori(Y_na, cov = X_lori)
fit_lori <- lori(Y_na, cov = X_lori, lambda1 = cv_lori$lambda1, lambda2 = cv_lori$lambda2)
imp_lori <- fit_lori$imputed

## ---- Correspondence Analysis (missMDA), default number of dimensions (ncp = 2) ----
imp_ca <- as.matrix(imputeCA(Y_na))

## ---- MICE (predictive mean matching) ---------------------------------------------------
dat  <- as.data.frame(Y_na)
pred <- make.predictorMatrix(dat)
diag(pred) <- 0
fit_mice <- mice(dat, m = 5, maxit = 10, method = "pmm", predictorMatrix = pred,
                 seed = 1, printFlag = FALSE)
imp_mice <- as.matrix(complete(fit_mice, action = 1))

## ---- missForest ---------------------------------------------------------------------------
set.seed(1)
fit_forest <- missForest(Y_na)
imp_forest <- as.matrix(fit_forest$ximp)

## ---- Output ---------------------------------------------------------------------------------
imputations <- list(
  `Poisson-TRIM`       = imp_trim,
  `Poisson-TRIM-SC`    = imp_trim_sc,
  `Poisson-TRIM-TE`    = imp_trim_te,
  `Poisson-TRIM-TE-SC` = imp_trim_te_sc,
  `LORI`               = imp_lori,
  `CA`                 = imp_ca,
  `MICE`               = imp_mice,
  `missForest`         = imp_forest
)

## Success criterion: a complete matrix of imputations
print(sapply(imputations, function(m) all(is.finite(m))))
print(lapply(imputations, function(m) round(m[1:5, 1:5], 2)))