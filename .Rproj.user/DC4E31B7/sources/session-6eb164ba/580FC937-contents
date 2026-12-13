cv.js.compreg <- function(y, x, gamma = NULL, nfolds = 10, folds = NULL,
                          graph = FALSE, ncores = 1) {
  runtime <- proc.time()
  y <- as.matrix(y)   ;   x <- as.matrix(x)
  n <- dim(y)[1]   ;   D <- dim(y)[2]

  if ( is.null(gamma) ) {  ## data-driven grid, large values
    ind <- if ( n > 2000 )  round( seq(1, n, length = 2000) )  else  1:n
    gamma <- 2^(0:16) / median( .jspairs_cpp( x[ind, , drop = FALSE] ) )
  }
  lg <- length(gamma)

  if ( is.null(folds) )  folds <- Compositionalkernel::makefolds(1:n, nfolds = nfolds, stratified = FALSE)
  nfolds <- length(folds)

  msp <- matrix( nrow = nfolds, ncol = lg )
  for ( i in 1:nfolds ) {
    nu <- folds[[ i ]]
    ytrain <- y[-nu, , drop = FALSE]
    ytest <- y[nu, , drop = FALSE]
    xtest <- x[nu, , drop = FALSE]
    xtrain <- x[-nu, , drop = FALSE]
    est <- Compositionalkernel::js.compreg(xtest, ytrain, xtrain, gamma, ncores = ncores)
    if ( D > 1 ) {
      for ( j in 1:lg )  msp[i, j] <- mean( Rfast::rowsums( (ytest - est[[ j ]])^2 ) )
    } else  msp[i, ] <- Rfast::colmeans( (as.vector(ytest) - est)^2 )
  }

  mspe <- Rfast::colmeans(msp)
  names(mspe) <- paste("gamma=", gamma, sep = "")
  runtime <- proc.time() - runtime

  if ( graph ) {
    plot(gamma, mspe, log = "x", xlab = expression(gamma), ylab = "MSPE",
         cex.lab = 1.2, cex.axis = 1.2)
    abline(v = gamma, col = "lightgrey", lty = 2)
    abline(h = seq(min(mspe), max(mspe), length = 10), col = "lightgrey", lty = 2)
    points(gamma, mspe, pch = 19, col = 1)
    lines(gamma, mspe, lwd = 2, col = 1)
  }
  list( mspe = mspe, performance = min(mspe), opt.gamma = gamma[ which.min(mspe) ],
        runtime = runtime )
}
