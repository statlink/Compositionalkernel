\name{mkde.tune}
\alias{mkde.tune}
\title{
Bandwidth selection for multivariate kernel density estimation
}

\description{
Maximum likelihood leave-one-out cross-validation for the common bandwidth of
the multivariate kernel density estimate.
}

\usage{
mkde.tune(x, low = 0.1, up = 3, ncores = 1)
}

\arguments{
\item{x}{
A matrix with Euclidean (continuous) data.
}
\item{low}{
The lower limit of the search for the bandwidth (standardized scale).
}
\item{up}{
The upper limit of the search for the bandwidth (standardized scale).
}
\item{ncores}{
The number of cores to use. If greater than 1, the density at each point is
computed in parallel (OpenMP).
}
}

\details{
The data are standardized once, variable-wise, and the bandwidth h that maximizes
the average leave-one-out log-density, as computed by \code{\link{mkde}}, is found
with \code{\link{optimize}}. The bandwidth is on the standardized scale, so it can
be passed directly to \code{\link{mkde}}.

Each observation leaves out itself and all of its exact duplicates, so that
repeated observations do not drive the bandwidth towards the lower limit.
}

\value{
A list including:
\item{hopt}{
The optimal bandwidth.
}
\item{maximum}{
The average leave-one-out log-density at the optimal bandwidth.
}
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
\code{\link{mkde}, \link{comp.kern}
}
}

\examples{
x <- as.matrix(iris[, 1:4])
x <- x[!duplicated(x), ]
h <- mkde.tune(x)$hopt
f <- mkde(x, h = h)
}
