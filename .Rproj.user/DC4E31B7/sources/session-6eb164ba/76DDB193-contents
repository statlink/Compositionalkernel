kern.compreg <- function(xnew, y, x, trans = "alfa", a = seq(0.1, 1, by = 0.1), h = seq(0.1, 1, length = 10),
                         type = "gauss", ncores = 1) {

  xnew <- .dupl(xnew)  ;  y <- .dupl(y)  ;  x <- .dupl(x)  ## protect the caller's data
  la <- length(a)
  est <- list()

  if ( trans == "alfa" ) {
    for ( i in 1:la ) {
      z <- CompositionalPDA::alfa(x, a[i])  ## apply the alpha-transformation
      znew <- CompositionalPDA::alfa(xnew, a[i])
      est[[ i ]] <- kernreg::kern_reg(znew, y, z, h, type, ncores)
    }

  } else if ( trans == "ait" ) {
    for ( i in 1:la ) {
      z <- CompositionalPDA::ait(x, a[i])  ## apply the alpha-transformation
      znew <- CompositionalPDA::ait(xnew, a[i])
      est[[ i ]] <- kernreg::kern_reg(znew, y, z, h, type, ncores)
    }

  } else if ( trans == "bc" ) {
    for ( i in 1:la ) {
      z <- CompositionalPDA::bc(x, a[i])  ## apply the alpha-transformation
      znew <- CompositionalPDA::bc(xnew, a[i])
      est[[ i ]] <- kernreg::kern_reg(znew, y, z, h, type, ncores)
    }

  } else if ( trans == "chi" ) {
    for ( i in 1:la ) {
      z <- CompositionalPDA::chi(x, a[i])  ## apply the alpha-transformation
      znew <- CompositionalPDA::chi(xnew, a[i])
      est[[ i ]] <- kernreg::kern_reg(znew, y, z, h, type, ncores)
    }
  }

  names(est) <- paste("alfa=", a, sep = "")
  est
}

