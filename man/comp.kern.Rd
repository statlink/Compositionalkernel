\name{comp.kern}
\alias{comp.kern}
\title{
Multivariate kernel density estimation for compositional data
}

\description{
Multivariate kernel density estimation for compositional data.
}

\usage{
comp.kern(x, type = "alr", h = "silverman", ncores = 1)
}

\arguments{
\item{x}{
A matrix with Euclidean (continuous) data.
}
\item{type}{
The type of trasformation used, either the additive log-ratio ("alr"), the
isometric log-ratio ("ilr") or the pivot coordinate ("pivot") transformation.
}
\item{h}{
The bandwidth. Either a single positive number, "silverman" or "scott" for
the respective rules of thumb, or "cv" for cross-validation. See \code{\link{mkde}} for more details.
}
\item{ncores}{
The number of cores to use. If greater than 1, the computations are carried
out in parallel.
}
}

\details{
The multivariate kernel density estimate is calculated with a (not necssarily
given) bandwidth value.
}

\value{
A vector with the density estimates calculated for every vector.
}

\references{
Arsalane Chouaib Guidoum (2015). Kernel Estimator and Bandwidth Selection for
Density and its Derivatives.

The kedd R package.

M.P. Wand and M.C. Jones (1995). Kernel smoothing, pages 91-92.

B.W. Silverman (1986). Density estimation for statistics and data analysis, pages 76-78.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
%%  ~~further notes~~
%}
\seealso{
\code{\link{mkde}, \link{comp.kerncontour}
}
}

\examples{
x <- as.matrix(iris[, 1:3])
x <- x / rowSums(x)
f <- comp.kern(x)
}

