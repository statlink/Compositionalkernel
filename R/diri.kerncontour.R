################################
#### Contour plot of the Dirichlet kernel density estimate in S^2
#### Tsagris Michail 12/2026
#### mtsagris@uoc.gr
################################
diri.kerncontour <- function(x, h = NULL, n = 50, cont.line = FALSE, ncores = 1) {
  ## x contains the compositional data (3 components, zeros allowed)
  ## h is the bandwidth; if NULL it is chosen by maximum likelihood
  ## leave-one-out cross-validation (dirikern.lcv)
  ## n is the number of points of each axis used
  ## ncores is the number of cores for the parallel computations
  x <- as.matrix(x)
  if ( dim(x)[2] != 3 )  stop("x must have 3 components")
  nam <- c("X1", "X2", "X3")
  sqrt3 <- sqrt(3)
  if ( is.null(h) )  h <- Compositionalkernel::dirikern.lcv(x, ncores = ncores)$h

  x1 <- seq(0.001, 0.999, length = n)
  x2 <- seq(0.001, sqrt3/2 - 0.001, length = n)
  mat <- matrix(nrow = n, ncol = n)

  ## all grid points; those outside the triangle are moved just inside it,
  ## so the colours reach the edges, and the outside is masked when plotting.
  ## The grid stays in the interior of the simplex: on an edge the Dirichlet
  ## kernel of observations with zeros jumps from 0 to a positive value.
  a1 <- rep(x1, times = n)  ;  a2 <- rep(x2, each = n)
  w3 <- 2 * a2 / sqrt3
  w2 <- a1 - a2 / sqrt3
  w1 <- 1 - w2 - w3
  w <- cbind(w1, w2, w3)
  w[w < 1e-4] <- 1e-4
  w <- w / Rfast::rowsums(w)

  f <- Compositionalkernel::dirikern(x, h, s = w, ncores = ncores)
  f[ !is.finite(f) ] <- NA
  mat[] <- f

 # Create triangle corners
  b1 <- c(0.5, 0, 1, 0.5)
  b2 <- c(sqrt3/2, 0, 0, sqrt3/2)
  b <- cbind(b1, b2)
# Axes
b_x1 <- seq(from = 0, to = 1, length.out = 11)
b_y1 <- rep(0, times = 11)
b_x2 <- seq(from = 0.5, to = 0, length.out = 11)
b_y2 <- seq(from = sqrt3/2, to = 0, length.out = 11)
b_x4 <- seq(from = 1, to = 0.5, length.out = 11)
b_y4 <- seq(from = 0, to = sqrt3/2, length.out = 11)

proj <- matrix(c(0, 1, 0.5, 0, 0, sqrt3/2), ncol = 2)
da <- x %*% proj
nam2 <- colnames(x)
if ( !is.null(nam2) )  nam <- nam2

##### C A U T I O N !!!
    # Continuous color legend
    # Note that it disappears EVERY BLACK LINE!!!!!!
    # So, for the ones you want, you must do col = "black"
    # For more, see here
    # https://stackoverflow.com/questions/8068366/removing-lines-within-filled-contour-legend
    oldpar <- par(no.readonly = TRUE)
    on.exit( par(oldpar) )
    par(fg = NA)
   # Filled contoure plot in base R
    filled.contour(x1, x2, mat,
                  # Number of levels
                  # the greater the more interpolate
                   nlevels = 200,
                  # Colors with base R
                  # Select color function
                   color.palette =  colorRampPalette( c( "blue",
                                                         "cyan",
                                                         "yellow",
                                                         "red") ),
                  # Adjust axes to points
                   plot.axes = {
                     # Add contour lines
                         if ( cont.line ) {
                           contour(x1, x2, mat,
                                   pt = "s",
                                  # Color of contour lines
                                  # Otherwise par(fg = NA) will
                                  # disappear them...
                                   col="black",
                                  # Number of levels
                                   nlevels = 10,
                                  # Size of contour numbers
                                   labcex = 0.8,
                                  # Width of contour lines
                                   lwd = 1.5,
                                   add = TRUE)
                         }
                     ## mask the area outside the triangle
                     polygon( c(-0.2, 0, 0.5, -0.2), c(0, 0, sqrt3/2, 1.2), col = "white", border = NA );
                     polygon( c(1.2, 1, 0.5, 1.2), c(0, 0, sqrt3/2, 1.2), col = "white", border = NA );
                     polygon( c(-0.2, 1.2, 1.2, -0.2), c(sqrt3/2, sqrt3/2, 1.2, 1.2), col = "white", border = NA );
                               ## Manual axes
                               # Axis 1
                                text(b_x1, b_y1,
                                     c("","0.1", "0.2", "0.3", "0.4", "0.5",
                                       "0.6", "0.7", "0.8", "0.9", ""),
                                     adj = c(0.5, 1.5),
                                     col = "black",
                                     cex = 1);

                               # Axis 2
                                text(b_x2, b_y2,
                                     c("","0.1", "0.2", "0.3", "0.4", "0.5",
                                       "0.6", "0.7", "0.8", "0.9", ""),
                                     adj = c(1.25, -0.15),
                                     col = "black",
                                     cex = 1);

                               # Axis 4
                                text(b_x4, b_y4,
                                     c("","0.1", "0.2", "0.3", "0.4", "0.5",
                                       "0.6", "0.7", "0.8", "0.9", ""),
                                     adj = c(-0.25, -0.15),
                                     col = "black",
                                     cex = 1);

                               # Draw triangle in two dimensions
                                points(b[, 1], b[, 2],
                                       type = "l",
                                       lwd = 2,
                                       col = "black", pch = 20);

                       # Add 3-part compositional data
                          points(da[, 1], da[, 2], col = "black", pch = 20);
                          # Show corner titles
                           text( b[1, 1], b[1, 2] + 0.07, nam[3], cex = 1, col = "black", font = 2 );
                           text( b[2:3, 1], b[2:3, 2] - 0.07, nam[1:2], cex = 1, col = "black", font = 2 );
                  },

                  # Legend tick lines
                   key.axes = {axis(4, col = "black")},
                  # Axes labs
                   xlab = "",
                   ylab = "",
                  # Plot limits
                   xlim = c(-0.1, 1.1),
                   ylim = c(-0.1, 1.1) )
# Reset Plot window
}
