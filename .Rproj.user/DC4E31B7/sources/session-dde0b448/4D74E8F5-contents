cv.kern.compreg <- function(y, x, trans = "alfa", a = seq(0.1, by = 0.1), h = seq(0.1, 1, length = 10),
                            type = "gauss", nfolds = 10, folds = NULL, graph = FALSE, ncores = 1) {

  runtime <- proc.time()
  y <- .dupl(y)  ;  x <- .dupl(x)  ## protect the caller's data

  if ( is.matrix(y) )  {
    n <- dim(y)[1]
    D <- dim(y)[2]
  } else  {
    n <- length(y)
    D <- 1
  }
  x <- as.matrix(x)

  ina <- 1:n
  if ( is.null(folds) )  folds <- Compositionalkernel::makefolds(ina, nfolds = nfolds, stratified = FALSE)
  nfolds <- length(folds)

  if ( trans == "alfa" ) {
     fun <- CompositionalPDA::alfa
  } else if ( trans == "ait" ) {
     fun <- CompositionalPDA::ait
  } else if ( trans == "bc" ) {
     fun <- CompositionalPDA::bc
  } else if ( trans == "chi" ) {
     fun <- CompositionalPDA::chi
  }

  la <- length(a)
  mspe <- matrix( nrow = la, ncol = length(h) )
  colnames(mspe) <- paste("h=", h, sep = "")
  rownames(mspe) <- paste("alfa=", a, sep = "")

  for ( i in 1:length(a) ) {
    z <- fun(x, a[i])
    mspe[i, ] <- kernreg::kernreg.tune(y = y, x = z, h = h, type = type, folds = folds, ncores = ncores)$mspe
  }

  opt <- which(mspe == min(mspe), arr.ind = TRUE)
  opt.alfa <- a[ opt[1, 1] ]
  opt.h <- h[ opt[1, 2] ]

  runtime <- proc.time() - runtime
  if ( graph ) {
    plot(h, mspe[1, ], xlab = "Bandwidth parameter (h)", ylab = "MSPE", cex.lab = 1.2, cex.axis = 1.2,
	     ylim = c(min(mspe), max(mspe)) )
    abline(v = h, col = "lightgrey", lty = 2)
    abline(h = seq(min(mspe), max(mspe), length = 10), col = "lightgrey", lty = 2)
    for ( i in 1:la ) {
      points(h, mspe[i, ], pch = 19, col = i)
      lines(h, mspe[i, ], lwd = 2, col = i)
    }
  }

  list(mspe = mspe, performance = min(mspe), opt.alfa = opt.alfa, opt.h = opt.h, runtime = runtime)
}


## internal: force a real copy of numeric data before passing it to C++ code
## that may modify its arguments in place (e.g. kernreg), so that the caller's
## objects (e.g. columns of a data frame such as iris) are never altered
.dupl <- function(a) {
  if ( is.data.frame(a) ) {
    a[] <- lapply(a, function(v) if ( is.numeric(v) ) v + 0 else v)
    a
  } else if ( is.numeric(a) ) {
    a + 0
  } else a
}
