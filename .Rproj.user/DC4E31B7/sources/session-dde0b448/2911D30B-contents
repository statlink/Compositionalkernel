## Response is compositional data
cv.akern.reg <- function(y, x, a = seq(0.1, 1, by = 0.1), h = seq(0.1, 1, length = 10), type = "gauss",
                          ncores = 1, nfolds = 10, folds = NULL) {

  y <- .dupl(y)  ;  x <- .dupl(x)  ## protect the caller's data
  Compositional::akernreg.tune(y, x, a, h, type, ncores, nfolds, folds)

}



