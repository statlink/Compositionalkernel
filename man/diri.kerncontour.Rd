\name{diri.kerncontour}
\alias{diri.kerncontour}
\title{
Contour plot of the Dirichlet kernel density estimate in \eqn{S^2}
}

\description{
Contour plot of the Dirichlet kernel density estimate in \eqn{S^2}.
}

\usage{
diri.kerncontour(x, h = NULL, n = 50, cont.line = FALSE, ncores = 1)
}

\arguments{
\item{x}{
A matrix with the compositional data. It has to be a 3 column matrix whose rows
sum to 1. Zero values are allowed.
}
\item{h}{
The bandwidth, a single positive number. If NULL, it is chosen by maximum
likelihood leave-one-out cross-validation using \code{\link{dirikern.lcv}}.
}
\item{n}{
The number of grid points to consider in each axis, over which the density is calculated.
}
\item{cont.line}{
Do you want the contour lines to appear? If yes, set this TRUE.
}
\item{ncores}{
The number of cores to use. If greater than 1, the bandwidth selection and the
density at the grid points are computed in parallel (OpenMP).
}
}

\details{
The Dirichlet kernel density estimate (see \code{\link{dirikern}}) is calculated
directly on a grid of points of the 2-dimensional simplex, without any
transformation of the data, and the contours are plotted. The computations are
carried out in C++, one grid point at a time.

Compositions with zero values can be used and are plotted on the edges of the
triangle. The density is shown in the interior of the simplex, where observations
with zero values contribute nothing to the Dirichlet kernel estimate, as their
mass lies on the edges. Their zero values do enter the bandwidth selection.
}

\value{
A ternary diagram with the points and the kernel density contours.
}

\references{
Aitchison J. and Lauder I. J. (1985). Kernel density estimation for compositional
data. Journal of the Royal Statistical Society: Series C (Applied Statistics),
34(2): 129--137.

Ouimet F. and Tolosana-Delgado R. (2022). Asymptotic properties of Dirichlet kernel
density estimators. Journal of Multivariate Analysis, 187: 104832.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

\seealso{
\code{\link{dirikern}, \link{dirikern.lcv}, \link{comp.kerncontour}
}
}

\examples{
x <- matrix(rgamma(300, 2, 3), ncol = 3)
x <- x / rowSums(x)
diri.kerncontour(x, n = 100, cont.line = TRUE)
}
