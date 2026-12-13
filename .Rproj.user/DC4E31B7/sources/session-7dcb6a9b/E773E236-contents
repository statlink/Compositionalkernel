mkde <- function(x, h = "silverman") {
  n <- dim(x)[1]  ;  p <- dim(x)[2]
  s <- Rfast::colVars(x, std = TRUE)
  m <- Rfast::colmeans(x)
  z <- t( ( t(x) - m ) / s )        ## standardized data
  if ( is.character(h) ) {
    if ( h == "silverman" ) {
      iqr <- Rfast2::colQuantile(z, probs = c(0.25, 0.75))
      iqr <- iqr[2, ] - iqr[1, ]
      a <- mean( pmin(1, iqr / 1.34) )   ## robust spread, sd = 1 after standardizing
      h <- a * ( 4/(p + 2) )^( 1/(p + 4) ) * n^( -1/(p + 4) )
    } else if ( h == "scott" ) {
      h <- n^( -1/(p + 4) )
    } else stop("h must be a number, 'silverman' or 'scott'")
  }
  d <- Rfast::Dist(z, square = TRUE) / (2 * h^2)
  ( Rfast::colsums( exp(-d) ) - 1 ) / ( (n - 1) * h^p * prod(s) * (2 * pi)^(0.5 * p) )
}
