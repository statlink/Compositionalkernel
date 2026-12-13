\name{comp.kerncontour}
\alias{comp.kerncontour}
\title{
Contour plot of the kernel density estimate in \eqn{S^2}
}

\description{
Contour plot of the kernel density estimate in \eqn{S^2}.
}

\usage{
comp.kerncontour(x, type = "alr", n = 50, cont.line = FALSE, ncores = 1)
}

\arguments{
\item{x}{
A matrix with the compositional data. It has to be a 3 column matrix.
}
\item{type}{
This is either "alr" or "ilr", corresponding to the additive and the isometric log-ratio transformation respectively.
}
\item{n}{
The number of grid points to consider, over which the density is calculated.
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
The alr or the ilr transformation are applied to the compositional data. The
transformed data are standardized and the optimal common bandwidth is chosen with
maximum likelihood leave-one-out cross-validation (see \code{\link{mkde.tune}}).
The kernel density of the transformed data is calculated for a grid of points on
the 2-dimensional simplex and the contours are plotted. The computations are carried
out in C++ one grid point at a time, so no large distance matrices are formed.
}
\value{
A ternary diagram with the points and the kernel contour lines.
}
\references{
M.P. Wand and M.C. Jones (1995). Kernel smoothing, CrC Press.

Aitchison J. (1986). The statistical analysis of compositional data. Chapman & Hall.
}

\author{
Michail Tsagris and Christos Adam.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr} and
Christos Adam \email{pada4m4@gmail.com}.
}

%\note{
%%  ~~further notes~~
%}

\seealso{
\code{\link{comp.kern}, \link{mkde}, \link{mkde.tune}
}
}

\examples{
x <- as.matrix(iris[, 1:3])
x <- x / rowSums(x)
x <- x[!duplicated(x), ]
comp.kerncontour(x, type = "alr", n = 40, cont.line=T)
}

