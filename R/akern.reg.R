akern.reg <- function(xnew, y, x, a = seq(0.1, 1, by = 0.1), h = seq(0.1, 1, length = 10),
                      type = "gauss", ncores = 1 ) {

  xnew <- .dupl(xnew)  ;  y <- .dupl(y)  ;  x <- .dupl(x)  ## protect the caller's data
  Compositional::akern.reg(xnew, y, x, a, h, type, ncores)

}


