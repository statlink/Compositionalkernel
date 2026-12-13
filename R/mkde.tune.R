mkde.tune <- function(x, low = 0.1, up = 3, ncores = 1) {
  ## x contains the multivariate data
  ## low and up are the limits of the search for h (standardized scale)
  x <- as.matrix(x)
  if ( any( !is.finite(x) ) )
    stop("x contains NA, NaN or infinite values (e.g. log-ratios of zero components)")
  s <- Rfast::colVars(x, std = TRUE)
  m <- Rfast::colmeans(x)
  z <- t( ( t(x) - m ) / s )        ## standardize only once
  .mkde.cv(z, s, low, up, ncores)
}

## internal: maximum likelihood leave-one-out cross-validation on standardized data z
.mkde.cv <- function(z, s, low = 0.1, up = 3, ncores = 1) {
  n <- dim(z)[1]  ;  p <- dim(z)[2]
  con <- log(n - 1) + sum( log(s) ) + 0.5 * p * log(2 * pi)
  ncores <- as.integer(ncores)
  ## each point leaves out itself and all its exact duplicates
  tune <- function(h)  mean( log( .mkde_cpp(z, h, ncores, TRUE) ) ) - p * log(h) - con
  bar <- optimize(tune, c(low, up), maximum = TRUE)
  list( hopt = bar$maximum, maximum = bar$objective )
}
