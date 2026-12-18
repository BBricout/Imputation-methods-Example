##==============================================================================
## Example: the GLMMs of the study (glmmTMB), applied to the Mute Swan counts
## with 50% missing values (MAR site-time mechanism).
##
## For each model: one fit, the success criterion of the study, and one
## imputed matrix (missing entries replaced by the plug-in prediction, observed
## entries left untouched).
##
## Success criterion: the full variance-covariance matrix of the estimators,
## vcov(fit, full = TRUE), contains no missing or undefined value.
##==============================================================================

library(glmmTMB)

source("utils.R")
load("data/Y_na.Rdata")  # -> Y_na (counts with missing values), mask
load("data/E.Rdata")     # -> E (precipitation, standardised)
n <- nrow(Y_na); p <- ncol(Y_na)

df <- long_format(Y_na, E)   # rows with a missing count are ignored when fitting

## ---- Models --------------------------------------------------------------------
## FE: fixed site effect; RE: random site effect; MI: random site effect in the
## count component and fixed site effect in the presence component.
## -AR1: AR(1) process within sites in the count component;
## -AR1z: AR(1) process within sites in both components.
cond_FE     <- y ~ site + year + E
cond_RE     <- y ~ year + E + (1 | site)
cond_FE_AR1 <- y ~ site + year + E + ar1(year + 0 | site)
cond_RE_AR1 <- y ~ year + E + (1 | site) + ar1(year + 0 | site)
zi_FE       <- ~ site + year + E
zi_RE       <- ~ year + E + (1 | site)
zi_FE_AR1   <- ~ site + year + E + ar1(year + 0 | site)
zi_RE_AR1   <- ~ year + E + (1 | site) + ar1(year + 0 | site)

m <- function(family, cond, zi = ~ 0) list(family = family, cond = cond, zi = zi)

models <- list(
  `Poisson-FE`     = m(poisson(), cond_FE),
  `Poisson-RE`     = m(poisson(), cond_RE),
  `NB-FE`          = m(nbinom2(), cond_FE),
  `NB-RE`          = m(nbinom2(), cond_RE),
  `Poisson-FE-AR1` = m(poisson(), cond_FE_AR1),
  `Poisson-RE-AR1` = m(poisson(), cond_RE_AR1),
  `NB-FE-AR1`      = m(nbinom2(), cond_FE_AR1),
  `NB-RE-AR1`      = m(nbinom2(), cond_RE_AR1),
  `ZIP-FE`         = m(poisson(), cond_FE,     zi_FE),
  `ZIP-MI`         = m(poisson(), cond_RE,     zi_FE),
  `ZIP-RE`         = m(poisson(), cond_RE,     zi_RE),
  `ZINB-FE`        = m(nbinom2(), cond_FE,     zi_FE),
  `ZINB-MI`        = m(nbinom2(), cond_RE,     zi_FE),
  `ZINB-RE`        = m(nbinom2(), cond_RE,     zi_RE),
  `ZIP-FE-AR1`     = m(poisson(), cond_FE_AR1, zi_FE),
  `ZIP-MI-AR1`     = m(poisson(), cond_RE_AR1, zi_FE),
  `ZIP-RE-AR1`     = m(poisson(), cond_RE_AR1, zi_RE),
  `ZINB-FE-AR1`    = m(nbinom2(), cond_FE_AR1, zi_FE),
  `ZINB-MI-AR1`    = m(nbinom2(), cond_RE_AR1, zi_FE),
  `ZINB-RE-AR1`    = m(nbinom2(), cond_RE_AR1, zi_RE),
  `ZIP-FE-AR1z`    = m(poisson(), cond_FE_AR1, zi_FE_AR1),
  `ZIP-MI-AR1z`    = m(poisson(), cond_RE_AR1, zi_FE_AR1),
  `ZIP-RE-AR1z`    = m(poisson(), cond_RE_AR1, zi_RE_AR1),
  `ZINB-FE-AR1z`   = m(nbinom2(), cond_FE_AR1, zi_FE_AR1),
  `ZINB-MI-AR1z`   = m(nbinom2(), cond_RE_AR1, zi_FE_AR1),
  `ZINB-RE-AR1z`   = m(nbinom2(), cond_RE_AR1, zi_RE_AR1)
)

## ---- Fit, success criterion and imputation ------------------------------------------
fit_one <- function(name) {
  message("Fitting ", name)
  s   <- models[[name]]
  fit <- tryCatch(glmmTMB(s$cond, ziformula = s$zi, family = s$family, data = df),
                  error = function(e) NULL)
  if (is.null(fit)) return(list(success = FALSE, imputed = NULL))
  
  V <- tryCatch(as.matrix(vcov(fit, full = TRUE)), error = function(e) NULL)
  success <- !is.null(V) && all(is.finite(V))
  
  ## Plug-in prediction: E(Y) given the estimated parameters and the
  ## predicted random effects
  pred <- predict(fit, newdata = df, type = "response")
  list(success = success, imputed = impute(Y_na, mat_from_vec(pred, n, p)))
}

results <- lapply(setNames(names(models), names(models)), fit_one)

## ---- Output ----------------------------------------------------------------------------
success     <- sapply(results, `[[`, "success")
imputations <- lapply(results, `[[`, "imputed")

print(success)
print(lapply(imputations[success], function(m) round(m[1:5, 1:5], 2)))