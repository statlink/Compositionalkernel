mkde <- function(x, h = "silverman", ncores = 1) {
  x <- as.matrix(x)
  if ( any( !is.finite(x) ) )
    stop("x contains NA, NaN or infinite values (e.g. log-ratios of zero components)")
  n <- dim(x)[1]  ;  p <- dim(x)[2]
  s <- Rfast::colVars(x, std = TRUE)
  m <- Rfast::colmeans(x)
  z <- t( ( t(x) - m ) / s )        ## standardized data
  if ( is.character(h) ) {
    if ( h == "silverman" ) {
      iqr <- apply(z, 2, stats::quantile, probs = c(0.25, 0.75), names = FALSE)  ## 2 x p
      iqr <- iqr[2, ] - iqr[1, ]
      ## robust spread, sd = 1 after standardizing; a variable with IQR = 0 uses sd = 1
      a <- mean( ifelse(iqr > 0, pmin(1, iqr / 1.34), 1) )
      h <- a * ( 4/(p + 2) )^( 1/(p + 4) ) * n^( -1/(p + 4) )
    } else if ( h == "scott" ) {
      h <- n^( -1/(p + 4) )
    } else if ( h == "cv" ) {
      h <- .mkde.cv(z, s, ncores = ncores)$hopt
    } else stop("h must be a number, 'silverman', 'scott' or 'cv'")
  }
  if ( !is.numeric(h) || length(h) != 1 || h <= 0 )
    stop("h must be a single positive number, 'silverman', 'scott' or 'cv'")
  f <- .mkde_cpp(z, h, as.integer(ncores) )   ## leave-one-out kernel sums
  f / ( (n - 1) * h^p * prod(s) * (2 * pi)^(0.5 * p) )
}
