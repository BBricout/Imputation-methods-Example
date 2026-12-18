##==============================================================================
## create_missing_data.R
## Removes 50% of the counts under the MAR site-time mechanism of the study
##
## Each observed cell (i, j) is removed independently with probability
##   logit P(M_ij = 1) = alpha + beta_T * t_j + beta_L * l_i,
## where t_j is the year and l_i the longitude of site i (both standardised),
## beta_T = -0.5 (surveys become more complete over time) and beta_L = -0.2
## (eastern sites are more often surveyed). alpha is solved numerically so
## that the mean removal probability over the observed cells equals the
## target rate.
##
## The seed is the one of the study, so that the missing-data pattern is
## replicate 1 of the MAR site-time mechanism at 50% in the article.
##
## Input : data/Y.Rdata, data/long.Rdata
## Output: data/Y_na.Rdata -> Y_na (counts with missing values), mask (TRUE = removed)
##==============================================================================

load("data/Y.Rdata")      # -> Y    (n x p counts)
load("data/long.Rdata")   # -> long (standardised longitude of the sites)

n <- nrow(Y); p <- ncol(Y)
year     <- as.vector(scale(seq_len(p)))   # standardised year
obs_mask <- !is.na(Y)

## ---- Parameters of the mechanism ---------------------------------------------------
rate      <- 0.50
beta_time <- -0.5
beta_lon  <- -0.2

## Seed of the study: 123 + pattern id * 1e5 + rate id * 1e4 + replicate,
## with MAR site-time = pattern 4 and 50% = rate 3 (rates 5, 30, 50, 70%)
seed <- 123 + 4 * 100000 + 3 * 10000 + 1
set.seed(seed)

## ---- Removal probabilities -------------------------------------------------------------
Tmat   <- matrix(rep(year, each = n), n, p)    # year of each cell
LONmat <- matrix(rep(long, times = p), n, p)   # longitude of each cell
offset <- beta_time * Tmat + beta_lon * LONmat

alpha <- uniroot(function(a) mean(plogis(a + offset)[obs_mask]) - rate,
                 c(-30, 30))$root
P <- plogis(alpha + offset)

## ---- Missing-data pattern ------------------------------------------------------------------
U    <- matrix(runif(n * p), n, p)
mask <- (U < P) & obs_mask                     # TRUE = count removed

Y_na <- Y
Y_na[mask] <- NA

## Every site and every year must keep at least one observed count
stopifnot(all(rowSums(!is.na(Y_na)) > 0), all(colSums(!is.na(Y_na)) > 0))

message(sprintf("%d of %d counts removed (%.1f%%)",
                sum(mask), sum(obs_mask), 100 * mean(mask[obs_mask])))

save(Y_na, mask, file = "data/Y_na.Rdata")