\name{mkde}
\alias{mkde}
\title{
Multivariate kernel density estimation
}

\description{
Multivariate kernel density estimation with a Gaussian kernel and a common
bandwidth for all (standardized) variables.
}

\usage{
mkde(x, h = "silverman", ncores = 1)
}

\arguments{
\item{x}{
A matrix with Euclidean (continuous) data.
}
\item{h}{
The bandwidth. Either a single positive number, "silverman" or "scott" for
the respective rules of thumb, or "cv" for maximum likelihood leave-one-out
cross-validation (see \code{\link{mkde.tune}}). The variables are standardized first, so a
numerical value of h is on the standardized scale and is common to all variables.
}
\item{ncores}{
The number of cores to use. If greater than 1, the density at each point is
computed in parallel (OpenMP).
}
}

\details{
The data are standardized variable-wise and a Gaussian kernel with a common
bandwidth h is used. The density of each observation is computed with the
leave-one-out estimate, excluding the observation itself. The result is
transformed back to the original scale of the data, by dividing by the product
of the standard deviations.

The computations are carried out in C++ one observation at a time, so the
\eqn{n \times n} distance matrix is never formed and the memory requirements
are of order \eqn{np}.

Silverman's rule of thumb is
\eqn{h = a (4/(p + 2))^{1/(p + 4)} n^{-1/(p + 4)}}, where \eqn{a} is the
average, over the variables, of \eqn{\min(1, IQR/1.34)} of the standardized data.
Scott's rule is \eqn{h = n^{-1/(p + 4)}}.
}

\value{
A vector with the (leave-one-out) density estimates calculated for every observation.
}

\references{
M.P. Wand and M.C. Jones (1995). Kernel smoothing, pages 91-92.

B.W. Silverman (1986). Density estimation for statistics and data analysis, pages 76-78.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

\seealso{
\code{\link{mkde.tune}, \link{comp.kern}
}
}

\examples{
x <- as.matrix(iris[, 1:4])
f <- mkde(x)
f2 <- mkde(x, h = 0.5)
f3 <- mkde(x[!duplicated(x), ], h = "cv")
}
