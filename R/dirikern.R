## Dirichlet kernel density estimation on the simplex
## (Aitchison & Lauder, 1985; Ouimet & Tolosana-Delgado, 2022)
##
## f_hat(s) = (1/n) sum_i Dir( x_i ; alpha = s / h + 1 )
##
## x  : n x D matrix of compositions (rows sum to 1, zeros allowed)
## s  : m x D matrix of evaluation points (rows sum to 1); defaults to x
## h  : bandwidth (> 0)
## The kernel sums are computed in C++, one evaluation point at a time.

.diricheck <- function(x, what = "x") {
  if ( any( !is.finite(x) ) )  stop( what, " contains NA, NaN or infinite values" )
  if ( any(x < 0) )  stop( what, " contains negative values" )
  if ( any( abs( Rfast::rowsums(x) - 1 ) > 1e-6 ) )
    stop( "the rows of ", what, " must sum to 1" )
}

dirikern <- function(x, h, s = x, ncores = 1) {
  x <- as.matrix(x)  ;  s <- as.matrix(s)
  .diricheck(x, "x")  ;  .diricheck(s, "s")
  if ( !is.numeric(h) || length(h) != 1 || h <= 0 )  stop("h must be a single positive number")
  exp( .dirikern_cpp(x, s, h, as.integer(ncores), FALSE) ) / dim(x)[1]
}

## bandwidth by maximum likelihood (leave-one-out) cross-validation
dirikern.lcv <- function(x, h = NULL, graph = FALSE, ncores = 1) {
  x <- as.matrix(x)
  .diricheck(x, "x")
  n <- dim(x)[1]
  ncores <- as.integer(ncores)
  cvf <- function(h)  sum( .dirikern_cpp(x, x, h, ncores, TRUE) - log(n - 1) )
  if ( is.null(h) ) {
    mod <- optimize( function(lh) cvf( exp(lh) ), c(log(1e-4), log(2)),
                     maximum = TRUE )
    return( list(h = exp(mod$maximum), lcv = mod$objective) )
  }
  lcv <- sapply(h, cvf)
  if (graph)  plot(h, lcv, type = "b", pch = 16, xlab = "Bandwidth h",
                   ylab = "Leave-one-out log-likelihood")
  list( h = h[ which.max(lcv) ], lcv = lcv )
}
