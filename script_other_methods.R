##==============================================================================
## Example: TRIM, LORI, Correspondence Analysis, MICE and missForest, applied
## to the Mute Swan counts with 50% missing values (MAR site-time mechanism).
##
## For each method: one fit, then one imputed matrix (missing entries replaced
## by the method's prediction, observed entries left untouched). The
## imputations are then evaluated against the removed counts.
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
load("data/Y.Rdata")     # -> Y (complete counts, used for the evaluation only)
n <- nrow(Y_na); p <- ncol(Y_na)

times <- list()
timed <- function(name, expr) {           # runs expr and records its time
  t <- system.time(out <- expr)[["elapsed"]]
  times[[name]] <<- t
  out
}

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

imp_trim       <- timed("Poisson-TRIM",       fit_trim(model = 2, serialcor = FALSE, overdisp = FALSE))  # linear trend
imp_trim_sc    <- timed("Poisson-TRIM-SC",    fit_trim(model = 2, serialcor = TRUE,  overdisp = TRUE))
imp_trim_te    <- timed("Poisson-TRIM-TE",    fit_trim(model = 3, serialcor = FALSE, overdisp = FALSE))  # time effects
imp_trim_te_sc <- timed("Poisson-TRIM-TE-SC", fit_trim(model = 3, serialcor = TRUE,  overdisp = TRUE))   # usual setting for waterbird indices

## ---- LORI ----------------------------------------------------------------------
## Covariate: precipitation (no intercept, included in LORI).
## Penalties selected by cross-validation (included in the computation time).
X_lori <- matrix(E, ncol = 1)

imp_lori <- timed("LORI", {
  cv_lori  <- cv.lori(Y_na, cov = X_lori)
  fit_lori <- lori(Y_na, cov = X_lori, lambda1 = cv_lori$lambda1, lambda2 = cv_lori$lambda2)
  fit_lori$imputed
})

## ---- Correspondence Analysis (missMDA), default number of dimensions (ncp = 2) ----
imp_ca <- timed("CA", as.matrix(imputeCA(Y_na)))

## ---- MICE (predictive mean matching) ---------------------------------------------------
imp_mice <- timed("MICE", {
  dat  <- as.data.frame(Y_na)
  names(dat) <- paste0("y", names(dat))   # syntactic names (years) for mice
  pred <- make.predictorMatrix(dat)
  diag(pred) <- 0
  fit_mice <- mice(dat, m = 5, maxit = 10, method = "pmm", predictorMatrix = pred,
                   seed = 1, printFlag = FALSE)
  unname(as.matrix(complete(fit_mice, action = 1)))
})

## ---- missForest ---------------------------------------------------------------------------
set.seed(1)
imp_forest <- timed("missForest", as.matrix(missForest(Y_na)$ximp))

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

## ---- Evaluation ------------------------------------------------------------------------
## Computation time (s), RMSE on the log and square-root scales, RRMSE,
## prediction of zeros (rounded imputation equal to zero), relative error on
## the annual sums. Success: a complete matrix of imputations.
print(evaluate(Y, mask, imputations, times))