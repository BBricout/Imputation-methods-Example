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