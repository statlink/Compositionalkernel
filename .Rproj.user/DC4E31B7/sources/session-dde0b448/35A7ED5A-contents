## Nadaraya-Watson regression with compositional predictors using the
## Jensen-Shannon divergence kernel, w_i(s) = exp( -gamma * JS(x_i, s) ).
## Zeros are allowed. The computations are carried out in C++ one point at a
## time, so no n x n or m x n divergence matrix is formed.

js.compreg <- function(xnew, y, x, gamma = c(1, 5, 10, 20, 50, 100), ncores = 1) {
  x <- as.matrix(x)
  if ( is.null( dim(xnew) ) )  xnew <- matrix(xnew, nrow = 1)
  xnew <- as.matrix(xnew)
  if ( !is.numeric(gamma) || any(gamma <= 0) )  stop("gamma must contain positive values")
  ym <- as.matrix(y)
  D <- dim(ym)[2]  ;  lg <- length(gamma)
  ## the C++ returns an m x (D * lg) matrix, the D columns of each gamma in a
  ## block: columns (i - 1) * D + 1:D belong to gamma[i]
  pred <- .jsnw_cpp(x, ym, xnew, gamma, as.integer(ncores), FALSE)

  if ( D == 1 ) {  ## univariate response: one column for each value of gamma
    est <- pred
    colnames(est) <- paste("gamma=", gamma, sep = "")
  } else {  ## multivariate response: one matrix for each value of gamma
    est <- list()
    for ( i in 1:lg ) {
      est[[ i ]] <- pred[, (i - 1) * D + 1:D, drop = FALSE]
      colnames(est[[ i ]]) <- colnames(ym)
    }
    names(est) <- paste("gamma=", gamma, sep = "")
  }
  est
}
