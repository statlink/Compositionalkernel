comp.kern <- function(x, type = "alr", h = "silverman", ncores = 1) {
  if (type == "alr") {  ## additive log-ratio transformation
    y <- Compositional::alr(x)
  } else  y <- alfa(x, 0)$aff
  Compositionalkernel::mkde(y, h = h, ncores = ncores)
}
