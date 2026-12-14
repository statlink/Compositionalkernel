comp.kern <- function(x, type = "alr", h = "silverman", ncores = 1) {
  if ( type == "alr" ) {  ## additive log-ratio transformation
    y <- log( x[, -1]/ x[, 1] )
  } else  y <- CompositionalPDA::alfa(x, 0)
  Compositionalkernel::mkde(y, h = h, ncores = ncores)
}
